use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, Cursor};
use std::process::{Command, Output};

use sketchlib::hashing::{nthash_iterator::NtHashIterator, RollHash};
use sketchlib::inverted::Inverted;
use sketchlib::preprocessed::Preprocessed;
use snapbox::cmd;

pub mod common;
use common::{TestDir, TestSetup};

fn invoke(setup: &TestSetup, args: &[&str]) -> Output {
    Command::new(cmd::cargo_bin!("sketchlib"))
        .current_dir(setup.get_wd())
        .args(args)
        .output()
        .unwrap()
}

fn run(setup: &TestSetup, args: &[&str]) -> String {
    let output = invoke(setup, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn fails(setup: &TestSetup, args: &[&str], message: &str) {
    let output = invoke(setup, args);
    assert!(!output.status.success(), "{args:?} unexpectedly succeeded");
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(error.contains(message), "{args:?}: {error}");
    assert!(!error.contains("panicked"), "{error}");
}

fn write(setup: &TestSetup, name: &str, text: &str) {
    fs::write(setup.file_path(name, TestDir::Output), text).unwrap();
}

fn inputs(setup: &TestSetup) {
    write(setup, "mix.fa", ">a\nAAAAAAA\n>c\nCCCCCCC\n");
    write(setup, "a.fa", ">a\nAAAAAAA\n");
    write(setup, "c.fa", ">c\nCCCCCCC\n");
    write(setup, "refs.tsv", "mix\tmix.fa\nc\tc.fa\n");
    write(setup, "queries.tsv", "a\ta.fa\nc\tc.fa\n");
}

fn standard(setup: &TestSetup, prefix: &str, rfile: &str, ks: &str) {
    run(
        setup,
        &[
            "sketch",
            "--containment",
            "-s",
            "64",
            "-k",
            ks,
            "-f",
            rfile,
            "-o",
            prefix,
        ],
    );
}

fn inverted(setup: &TestSetup, prefix: &str, rfile: &str, k: &str) {
    run(
        setup,
        &[
            "inverted",
            "build",
            "--containment",
            "-s",
            "64",
            "-k",
            k,
            "-f",
            rfile,
            "-o",
            prefix,
        ],
    );
}

fn rows(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

fn sorted_rows(text: &str) -> Vec<Vec<String>> {
    let mut result = rows(text);
    result.sort_by(|a, b| (&a[0], &a[1]).cmp(&(&b[0], &b[1])));
    result
}

#[test]
fn known_counts_denominators_multi_k_and_index_equivalence() {
    let setup = TestSetup::setup();
    inputs(&setup);
    standard(&setup, "standard", "refs.tsv", "3,7");
    let result = run(&setup, &["distance", "standard.skd", "-f", "queries.tsv"]);
    assert_eq!(result.lines().next().unwrap(), "query\treference\tintersection_k3\treference_size_k3\tcontainment_k3\tintersection_k7\treference_size_k7\tcontainment_k7");
    let result_rows = sorted_rows(&result);
    assert_eq!(
        result_rows,
        vec![
            vec!["a", "c", "0", "1", "0", "0", "1", "0"],
            vec!["a", "mix", "1", "2", "0.5", "1", "2", "0.5"],
            vec!["c", "c", "1", "1", "1", "1", "1", "1"],
            vec!["c", "mix", "1", "2", "0.5", "1", "2", "0.5"],
        ]
    );
    assert_eq!(
        result,
        run(
            &setup,
            &[
                "distance",
                "standard.skm",
                "--k-seq",
                "3,7,4",
                "-f",
                "queries.tsv"
            ]
        )
    );
    for k in ["3", "7"] {
        let prefix = format!("inverted{k}");
        inverted(&setup, &prefix, "refs.tsv", k);
        let ski = format!("{prefix}.ski");
        assert_eq!(
            sorted_rows(&run(&setup, &["distance", &ski, "-f", "queries.tsv"])),
            sorted_rows(&run(
                &setup,
                &["distance", "standard", "-k", k, "-f", "queries.tsv"]
            ))
        );
        assert!(!setup.file_exists(&format!("{prefix}.skq")));
        let info = run(&setup, &["info", &ski]);
        assert!(info.contains("bin_bits=32\ncontainment=true"));
    }
    let info = run(&setup, &["info", "standard"]);
    assert!(info.contains("bin_bits=32\ncontainment=true"));
    assert!(run(&setup, &["info", "--sample-info", "standard"])
        .lines()
        .skip(1)
        .filter(|line| !line.is_empty())
        .all(|line| line.ends_with("\tfalse")));
    fails(
        &setup,
        &["distance", "standard", "-k", "5", "a.fa"],
        "K-mer size 5 not found",
    );
    fails(
        &setup,
        &["distance", "inverted3.ski", "-k", "7", "a.fa"],
        "K-mer size 7 not found",
    );
}

#[test]
fn packed_roundtrip_and_paired_queries_remain_independent_and_self_contained() {
    let setup = TestSetup::setup();
    inputs(&setup);
    standard(&setup, "reference", "refs.tsv", "3,7");
    let files = [
        "test_1_fwd.fastq.gz",
        "test_1_rev.fastq.gz",
        "test_2_fwd.fastq.gz",
        "test_2_rev.fastq.gz",
    ];
    for file in files {
        setup.copy_input_file_to_wd(file);
    }
    write(&setup, "reads.tsv", "reads1\ttest_1_fwd.fastq.gz\ttest_1_rev.fastq.gz\nreads2\ttest_2_fwd.fastq.gz\ttest_2_rev.fastq.gz\n");
    run(&setup, &["preprocess", "-f", "reads.tsv", "-o", "reads"]);
    let direct = run(&setup, &["distance", "reference", "-f", "reads.tsv"]);
    assert_eq!(direct, run(&setup, &["distance", "reference", "reads.skp"]));
    assert_eq!(rows(&direct).len(), 4);

    let input = File::open(setup.file_path("reads.skp", TestDir::Output)).unwrap();
    let mut reader = BufReader::new(snap::read::FrameDecoder::new(BufReader::new(input)));
    for name in ["reads1", "reads2"] {
        let sample = Preprocessed::read_next(&mut reader).unwrap().unwrap();
        assert_eq!(sample.name, name);
        assert_eq!(sample.min_qual, 20);
        let mut encoded = Vec::new();
        sample.write_to(&mut encoded).unwrap();
        let mut cursor = Cursor::new(encoded);
        let loaded = Preprocessed::read_next(&mut cursor).unwrap().unwrap();
        assert_eq!(loaded.name, name);
        assert!(Preprocessed::read_next(&mut cursor).unwrap().is_none());
        let mut original = sample.into_hashes(true);
        let mut restored = loaded.into_hashes(true);
        for k in [3, 7, 3] {
            original.set_k(k).unwrap();
            restored.set_k(k).unwrap();
            assert_eq!(
                original.by_ref().collect::<Vec<_>>(),
                restored.by_ref().collect::<Vec<_>>()
            );
        }
    }
    assert!(Preprocessed::read_next(&mut reader).unwrap().is_none());
    for file in files {
        fs::remove_file(setup.file_path(file, TestDir::Output)).unwrap();
    }
    assert_eq!(direct, run(&setup, &["distance", "reference", "reads.skp"]));
    fails(
        &setup,
        &["distance", "reference", "reads.skp", "--min-qual", "20"],
        "without --min-qual",
    );
}

#[test]
fn positional_pooling_rfile_grouping_and_preprocess_sample_boundaries() {
    let setup = TestSetup::setup();
    inputs(&setup);
    standard(&setup, "reference", "refs.tsv", "3,7");
    write(&setup, "pooled.tsv", "query\ta.fa\nquery\tc.fa\n");
    let positional = run(&setup, &["distance", "reference", "a.fa", "c.fa"]);
    assert_eq!(
        positional,
        run(&setup, &["distance", "reference", "-f", "pooled.tsv"])
    );
    run(&setup, &["preprocess", "-f", "pooled.tsv", "-o", "pooled"]);
    assert_eq!(
        positional,
        run(&setup, &["distance", "reference", "pooled.skp"])
    );
    assert_eq!(rows(&positional).len(), 2);
    for row in rows(&positional) {
        assert_eq!(row[0], "query");
        assert_eq!(row[4], "1");
        assert_eq!(row[7], "1");
    }
    run(&setup, &["preprocess", "a.fa", "c.fa", "-o", "separate"]);
    let separate = rows(&run(&setup, &["distance", "reference", "separate.skp"]));
    assert_eq!(separate.len(), 4);
    assert_eq!(separate[0][0], "a.fa");
    assert_eq!(separate[2][0], "c.fa");
}

#[test]
fn duplicates_batches_and_threads_do_not_change_counts_or_order() {
    let setup = TestSetup::setup();
    inputs(&setup);
    standard(&setup, "standard", "refs.tsv", "3,7");
    inverted(&setup, "inverted", "refs.tsv", "3");
    write(
        &setup,
        "duplicates.fa",
        &format!(">one\n{}\n>two\nAAAAAAA\n", "A".repeat(10_000)),
    );
    for reference in ["standard", "inverted.ski"] {
        write(&setup, "query.tsv", "sample\ta.fa\n");
        let expected = run(
            &setup,
            &["distance", reference, "-f", "query.tsv", "--threads", "1"],
        );
        write(&setup, "query.tsv", "sample\tduplicates.fa\n");
        for threads in ["1", "2", "4"] {
            assert_eq!(
                expected,
                run(
                    &setup,
                    &[
                        "distance",
                        reference,
                        "-f",
                        "query.tsv",
                        "--threads",
                        threads
                    ]
                )
            );
        }
    }
}

#[test]
fn old_formats_work_and_incompatible_comparisons_log_errors() {
    let setup = TestSetup::setup();
    inputs(&setup);
    standard(&setup, "containment", "refs.tsv", "3,7");
    inverted(&setup, "inverted", "refs.tsv", "3");
    run(
        &setup,
        &[
            "sketch", "-s", "64", "-k", "3,7", "-f", "refs.tsv", "-o", "ordinary",
        ],
    );
    assert!(run(&setup, &["info", "ordinary"]).contains("bin_bits=16\ncontainment=false"));
    run(&setup, &["dist", "ordinary", "-k", "3"]);
    fails(&setup, &["distance", "ordinary", "a.fa"], "ERROR");
    fails(&setup, &["dist", "containment"], "use distance instead");
    fails(
        &setup,
        &["dist", "ordinary", "containment", "-k", "3"],
        "use distance instead",
    );
    fails(
        &setup,
        &["inverted", "query", "inverted.ski", "a.fa"],
        "use distance instead",
    );
    fails(
        &setup,
        &["inverted", "precluster", "inverted.ski", "--count"],
        "use distance instead",
    );
    fails(
        &setup,
        &["merge", "ordinary", "containment", "-o", "mixed"],
        "ERROR",
    );
    fails(
        &setup,
        &[
            "sketch",
            "--containment",
            "--seq-type",
            "aa",
            "-k",
            "3",
            "a.fa",
            "-o",
            "aa",
        ],
        "DNA",
    );

    let old_ski = setup.file_string("ordinary16.ski", TestDir::Input);
    assert!(run(&setup, &["info", &old_ski]).contains("bin_bits=16\ncontainment=false"));
    run(&setup, &["inverted", "query", &old_ski, "a.fa"]);
    fails(
        &setup,
        &["distance", &old_ski, "a.fa"],
        "ordinary and legacy references are unsupported",
    );
    let legacy = setup.file_string("legacy_bitpack.skm", TestDir::Input);
    assert!(run(&setup, &["info", &legacy]).contains("bin_bits=14\ncontainment=false"));
    fails(
        &setup,
        &["distance", &legacy, "a.fa"],
        "ordinary and legacy references are unsupported",
    );
}

#[test]
fn maintenance_preserves_width_occupancy_and_strand_policy() {
    let setup = TestSetup::setup();
    inputs(&setup);
    write(&setup, "first.tsv", "mix\tmix.fa\n");
    write(&setup, "second.tsv", "c\tc.fa\n");
    for (prefix, rfile) in [
        ("first", "first.tsv"),
        ("second", "second.tsv"),
        ("whole", "refs.tsv"),
    ] {
        run(
            &setup,
            &[
                "sketch",
                "--containment",
                "--single-strand",
                "-s",
                "64",
                "-k",
                "3,7",
                "-f",
                rfile,
                "-o",
                prefix,
            ],
        );
    }
    run(&setup, &["merge", "first", "second", "-o", "merged"]);
    run(
        &setup,
        &["append", "first", "-f", "second.tsv", "-o", "appended"],
    );
    let expected = sorted_rows(&run(&setup, &["distance", "whole", "-f", "queries.tsv"]));
    for prefix in ["merged", "appended"] {
        assert_eq!(
            expected,
            sorted_rows(&run(&setup, &["distance", prefix, "-f", "queries.tsv"]))
        );
        assert!(run(&setup, &["info", prefix]).contains("bin_bits=32\ncontainment=true"));
    }
    write(&setup, "delete.txt", "mix\n");
    run(&setup, &["delete", "merged", "delete.txt", "remaining"]);
    assert_eq!(
        expected
            .into_iter()
            .filter(|row| row[1] == "c")
            .collect::<Vec<_>>(),
        sorted_rows(&run(
            &setup,
            &["distance", "remaining", "-f", "queries.tsv"]
        ))
    );
}

#[test]
fn unusable_references_are_skipped_and_empty_queries_are_retained() {
    let setup = TestSetup::setup();
    inputs(&setup);
    write(&setup, "good.fa", ">good\nAAAAAAAAAAAA\n");
    write(&setup, "empty.fa", "");
    write(
        &setup,
        "skip.tsv",
        "empty\tempty.fa\nshort\ta.fa\ngood\tgood.fa\n",
    );
    write(&setup, "labels.tsv", "empty\ta\nshort\tb\ngood\tc\n");
    write(
        &setup,
        "metadata.tsv",
        "empty\tempty sample\nshort\tshort sample\ngood\tgood sample\n",
    );
    let standard_result = invoke(
        &setup,
        &[
            "sketch",
            "--containment",
            "-s",
            "64",
            "-k",
            "3,9",
            "-f",
            "skip.tsv",
            "-o",
            "standard",
        ],
    );
    assert!(standard_result.status.success());
    let warnings = String::from_utf8_lossy(&standard_result.stderr);
    assert!(
        warnings.contains("WARN")
            && warnings.contains("Skipping empty")
            && warnings.contains("Skipping short"),
        "{warnings}"
    );
    let inverted_result = invoke(
        &setup,
        &[
            "inverted",
            "build",
            "--containment",
            "-s",
            "64",
            "-k",
            "9",
            "-f",
            "skip.tsv",
            "-o",
            "inverted",
            "--metadata",
            "metadata.tsv",
            "--phylo-clusters",
            "labels.tsv",
        ],
    );
    assert!(
        inverted_result.status.success(),
        "{}",
        String::from_utf8_lossy(&inverted_result.stderr)
    );
    assert_eq!(
        Inverted::load(&setup.file_string("inverted", TestDir::Output), None, false)
            .unwrap()
            .sample_names(),
        &["good"]
    );
    assert!(run(&setup, &["info", "standard"]).contains("n_samples=1"));
    let direct = run(&setup, &["distance", "standard", "empty.fa"]);
    for row in rows(&direct) {
        assert_eq!(&row[2..], &["0", "1", "0", "0", "1", "0"]);
    }
    run(&setup, &["preprocess", "empty.fa", "-o", "empty"]);
    assert_eq!(direct, run(&setup, &["distance", "standard", "empty.skp"]));
    run(
        &setup,
        &[
            "inverted",
            "build",
            "--containment",
            "-k",
            "9",
            "-s",
            "64",
            "empty.fa",
            "-o",
            "none",
        ],
    );
    assert!(run(&setup, &["info", "none.ski"]).contains("n_samples=0"));
    assert_eq!(
        rows(&run(&setup, &["distance", "none.ski", "a.fa"])).len(),
        0
    );
}

fn single_hash(sequence: &str) -> u64 {
    let mut records = [std::iter::once((sequence.as_bytes().to_vec(), None))];
    NtHashIterator::new(&mut records, sequence.len(), true, 0, false)
        .unwrap()
        .pop()
        .unwrap()
        .next()
        .unwrap()
}

#[test]
fn fingerprints_compare_all_32_bits() {
    // Find a reproducible collision in (bin, low 16 bits), with different low 32 bits.
    let mut seen = HashMap::new();
    let mut state = 11_u64;
    let mut collision = None;
    for _ in 0..20_000 {
        let sequence: String = (0..21)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 62) as usize] as char
            })
            .collect();
        let hash = single_hash(&sequence);
        let bin = ((hash as u128 * 64) >> 64) as usize;
        if let Some((old_hash, old_sequence)) =
            seen.insert((bin, hash as u16), (hash, sequence.clone()))
        {
            if old_hash as u32 != hash as u32 {
                collision = Some((old_sequence, sequence));
                break;
            }
        }
    }
    let (reference, query) =
        collision.expect("deterministic generator should find a 16-bit collision");
    let setup = TestSetup::setup();
    write(&setup, "ref.fa", &format!(">ref\n{reference}\n"));
    write(&setup, "query.fa", &format!(">query\n{query}\n"));
    write(&setup, "refs.tsv", "reference\tref.fa\n");
    standard(&setup, "standard", "refs.tsv", "21");
    inverted(&setup, "inverted", "refs.tsv", "21");
    for index in ["standard", "inverted.ski"] {
        assert_eq!(
            &rows(&run(&setup, &["distance", index, "query.fa"]))[0][2..],
            &["0", "1", "0"]
        );
        assert_eq!(
            &rows(&run(&setup, &["distance", index, "ref.fa"]))[0][2..],
            &["1", "1", "1"]
        );
    }
}

#[test]
fn fixture_references_match_an_independent_oracle_across_bitplane_words() {
    let setup = TestSetup::setup();
    let original = setup.file_string("short_sequence.fa", TestDir::Input);
    let snp = setup.file_string("short_sequence_SNP.fa", TestDir::Input);
    write(
        &setup,
        "refs.tsv",
        &format!("original\t{original}\nsnp\t{snp}\n"),
    );
    write(&setup, "query.tsv", &format!("query\t{original}\n"));
    run(
        &setup,
        &[
            "sketch",
            "--containment",
            "-s",
            "192",
            "-k",
            "7,11",
            "-f",
            "refs.tsv",
            "-o",
            "standard",
        ],
    );
    let result = run(&setup, &["distance", "standard", "-f", "query.tsv"]);
    let hashes = |path: &str, k: usize| {
        let mut hashes = Preprocessed::from_input(&(String::new(), vec![path.to_owned()]), 20)
            .unwrap()
            .into_hashes(true);
        hashes.set_k(k).unwrap();
        hashes.collect::<Vec<_>>()
    };
    for row in rows(&result) {
        let path = if row[1] == "original" {
            &original
        } else {
            &snp
        };
        for (column, k) in [7, 11].into_iter().enumerate() {
            let query: std::collections::HashSet<_> = hashes(&original, k).into_iter().collect();
            let mut minima = [u64::MAX; 192];
            for hash in hashes(path, k) {
                let bin = ((hash as u128 * 192) >> 64) as usize;
                minima[bin] = minima[bin].min(hash);
            }
            let size = minima.iter().filter(|&&hash| hash != u64::MAX).count();
            let intersection = minima.iter().filter(|hash| query.contains(*hash)).count();
            let offset = 2 + column * 3;
            assert_eq!(row[offset].parse::<usize>().unwrap(), intersection);
            assert_eq!(row[offset + 1].parse::<usize>().unwrap(), size);
            assert_eq!(
                row[offset + 2].parse::<f64>().unwrap(),
                intersection as f64 / size as f64
            );
        }
    }
    for k in ["7", "11"] {
        run(
            &setup,
            &[
                "inverted",
                "build",
                "--containment",
                "-s",
                "192",
                "-k",
                k,
                "-f",
                "refs.tsv",
                "-o",
                "inverted",
            ],
        );
        assert_eq!(
            sorted_rows(&run(
                &setup,
                &["distance", "standard", "-k", k, "-f", "query.tsv"]
            )),
            sorted_rows(&run(
                &setup,
                &["distance", "inverted.ski", "-f", "query.tsv"]
            ))
        );
    }
}
