use snapbox::cmd::{self, Command};

pub mod common;
use crate::common::*;

#[cfg(test)]

mod tests {
    use super::*;

    #[test]
    fn sketch_fasta() {
        let sandbox = TestSetup::setup();

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-o")
            .arg("assembly")
            .args(["-v", "-k", "31"])
            .arg(sandbox.file_string("14412_3#82.contigs_velvet.fa.gz", TestDir::Input))
            .arg(sandbox.file_string("14412_3#84.contigs_velvet.fa.gz", TestDir::Input))
            .assert()
            .success();

        assert_eq!(true, sandbox.file_exists("assembly.skm"));
        assert_eq!(true, sandbox.file_exists("assembly.skd"));

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("info")
            .arg("assembly")
            .assert()
            .stdout_eq(sandbox.snapbox_file("assembly_sketch_info.stdout", TestDir::Correct));

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("info")
            .arg("--sample-info")
            .arg("assembly")
            .arg("-v")
            .assert()
            .stdout_eq(sandbox.snapbox_file("assembly_sketch_full_info.stdout", TestDir::Correct));
    }

    #[test]
    fn sketch_fastq() {
        let sandbox = TestSetup::setup();

        // Create a fastq rfile in the tmp dir
        let rfile_name = sandbox.create_fastq_rfile("test");
        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-f")
            .arg(rfile_name)
            .arg("-o")
            .arg("reads")
            .args(["--min-count", "2", "-v", "-k", "9", "--min-qual", "2"])
            .assert()
            .success();

        assert_eq!(true, sandbox.file_exists("reads.skm"));
        assert_eq!(true, sandbox.file_exists("reads.skd"));

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("info")
            .arg("reads")
            .assert()
            .stdout_eq(sandbox.snapbox_file("read_sketch_info.stdout", TestDir::Correct));

        // FASTQ read length is estimated from minima normalized over the full u64 hash space.
        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("info")
            .arg("--sample-info")
            .arg("reads")
            .arg("-v")
            .assert()
            .stdout_eq(sandbox.snapbox_file("read_sketch_full_info.stdout", TestDir::Correct));
    }

    #[test]
    fn sketch_fastq_bad() {
        let sandbox = TestSetup::setup();

        let rfile_name_bad = sandbox.create_bad_fastq_rfile("test");

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-f")
            .arg(rfile_name_bad)
            .arg("-o")
            .arg("readsbad")
            .args(["--min-count", "2", "-v", "-k", "9", "--min-qual", "2"])
            .assert()
            .failure();
    }

    #[test]
    fn sketch_aas() {
        let sandbox = TestSetup::setup();

        sandbox.copy_input_file_to_wd("test_aa_sequence.fa");

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .args(["-o", "aastest"])
            .args(["--seq-type", "aa"])
            .args(["--min-count", "2", "-v", "--k-vals", "9", "--min-qual", "2"])
            .arg("./test_aa_sequence.fa")
            .assert()
            .success();

        // check level 2
        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .args(["-o", "aastest"])
            .args(["--seq-type", "aa"])
            .args(["--level", "level2"])
            .args(["--min-count", "2", "-v", "--k-vals", "9", "--min-qual", "2"])
            .arg("./test_aa_sequence.fa")
            .assert()
            .success();

        // check level 3
        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .args(["-o", "aastest"])
            .args(["--seq-type", "aa"])
            .args(["--level", "level3"])
            .args(["--min-count", "2", "-v", "--k-vals", "9", "--min-qual", "2"])
            .arg("./test_aa_sequence.fa")
            .assert()
            .success();
    }

    #[test]
    /// The MultiSketch (.skd/.skm) format changed as of v0.4; older databases
    /// (this fixture is v0.1.3) must still load successfully — with a
    /// `log::warn!`, not a hard error — so distances can be calculated
    /// against them in legacy mode. See `MultiSketch::is_legacy_format`.
    fn legacy_database_loads_with_warning() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();

        let sketches =
            MultiSketch::load_metadata(&sandbox.file_string("legacy_db", TestDir::Input))
                .expect("Loading a pre-v0.4 sketch file should now succeed (legacy mode)");
        assert!(
            sketches.is_legacy_format(),
            "legacy_db.skm (v0.1.3) should be detected as legacy format"
        );
        assert_eq!(sketches.number_samples_loaded(), 2);
        assert_eq!(sketches.kmer_lengths(), &[17, 21, 25]);
    }

    #[test]
    fn legacy_bitpack_metadata_loads_correctly() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();

        let sketches =
            MultiSketch::load_metadata(&sandbox.file_string("legacy_bitpack", TestDir::Input))
                .expect("Loading legacy_bitpack.skm should succeed");
        assert!(sketches.is_legacy_format());
        assert_eq!(sketches.number_samples_loaded(), 1);
        assert_eq!(sketches.kmer_lengths(), &[31]);
        assert_eq!(sketches.sketch_size, 1024);
    }

    #[test]
    fn new_database_is_not_legacy_format() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-o")
            .arg("fresh")
            .args(["-v", "-k", "21"])
            .arg(sandbox.file_string("R6.fa.gz", TestDir::Input))
            .assert()
            .success();

        let sketches = MultiSketch::load_metadata(&sandbox.file_string("fresh", TestDir::Output))
            .expect("Loading a freshly-sketched database should succeed");
        assert!(!sketches.is_legacy_format());
    }

    #[test]
    fn load_matches_load_metadata_then_read_sketch_data() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-o")
            .arg("loadtest")
            .args(["-k", "31"])
            .arg(sandbox.file_string("14412_3#82.contigs_velvet.fa.gz", TestDir::Input))
            .arg(sandbox.file_string("14412_3#84.contigs_velvet.fa.gz", TestDir::Input))
            .assert()
            .success();

        let prefix = sandbox.file_string("loadtest", TestDir::Output);

        let mut separate =
            MultiSketch::load_metadata(&prefix).expect("failed to load metadata separately");
        separate.read_sketch_data(&prefix);

        let combined = MultiSketch::load(&prefix).expect("failed to load combined");

        assert_eq!(
            separate, combined,
            "MultiSketch::load should match load_metadata + read_sketch_data"
        );

        // sketch_metadata() should expose the same names as the indexed accessors
        let names: Vec<&str> = combined
            .sketch_metadata()
            .iter()
            .map(|s| s.name())
            .collect();
        assert_eq!(names.len(), combined.number_samples_loaded());
        for (idx, name) in names.iter().enumerate() {
            assert_eq!(*name, combined.sketch_name(idx));
        }
    }

    #[test]
    /// The browser loads databases from bytes (`MultiSketch::load_bytes`, which mandrake's wasm
    /// build uses) with a decoder of its own: it must give the same database as loading the
    /// files, for a current database and for a v0.1.3 one, which predates `sketchsize64`.
    fn load_bytes_matches_load_from_files() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();

        Command::new(cmd::cargo_bin!("sketchlib"))
            .current_dir(sandbox.get_wd())
            .arg("sketch")
            .arg("-o")
            .arg("bytes_db")
            .args(["-k", "21"])
            .arg(sandbox.file_string("R6.fa.gz", TestDir::Input))
            .arg(sandbox.file_string("TIGR4.fa.gz", TestDir::Input))
            .assert()
            .success();

        for prefix in [
            sandbox.file_string("bytes_db", TestDir::Output),
            sandbox.file_string("legacy_db", TestDir::Input),
        ] {
            let from_files = MultiSketch::load(&prefix).expect("failed to load the files");
            let metadata = std::fs::read(format!("{prefix}.skm")).unwrap();
            let data = std::fs::read(format!("{prefix}.skd")).unwrap();
            let from_bytes =
                MultiSketch::load_bytes(&metadata, &data).expect("failed to load the bytes");
            assert_eq!(
                from_bytes, from_files,
                "{prefix}: load_bytes differs from load"
            );
            // Neither is compared by PartialEq; the legacy flag picks the Jaccard bin width
            assert_eq!(
                from_bytes.sketchsize64, from_files.sketchsize64,
                "{prefix}: sketchsize64"
            );
            assert_eq!(
                from_bytes.is_legacy_format(),
                from_files.is_legacy_format(),
                "{prefix}: legacy format"
            );
        }
    }

    #[test]
    /// In the browser, users pick the .skm and .skd themselves: a wrong or damaged pair must be
    /// an error, never a panic or a database with the wrong number of bins. (Loading the files
    /// natively reads whatever bins the .skd has.)
    fn load_bytes_rejects_mismatched_files() {
        use sketchlib::sketch::multisketch::MultiSketch;
        let sandbox = TestSetup::setup();
        let read = |name: &str| std::fs::read(sandbox.file_string(name, TestDir::Input)).unwrap();
        // One sample each: 1024 bins (256 words) and 2048 bins (512 words)
        let (metadata, data) = (read("sketches1.skm"), read("sketches1.skd"));
        let other_data = read("sketches2.skd");
        let error = |metadata: &[u8], data: &[u8]| match MultiSketch::load_bytes(metadata, data) {
            Ok(_) => panic!("loaded a wrong .skm/.skd pair"),
            Err(error) => error.to_string(),
        };

        assert!(MultiSketch::load_bytes(&metadata, &data).is_ok());
        // Another database's .skd
        assert_eq!(
            error(&metadata, &other_data),
            "sketch data contains 512 bins but metadata requires 256"
        );
        // Truncated uploads: a whole bin missing, and part of one
        assert_eq!(
            error(&metadata, &data[..data.len() - 8]),
            "sketch data contains 255 bins but metadata requires 256"
        );
        assert_eq!(
            error(&metadata, &data[..data.len() - 3]),
            "sketch data length is not a multiple of eight bytes"
        );
        // The two files swapped
        assert!(MultiSketch::load_bytes(&data, &metadata).is_err());
    }
}
