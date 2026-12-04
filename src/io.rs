//! Functions to read input fasta/fastq files
use crate::cli::Kmers;
use crate::sketch::multisketch::MultiSketch;

use std::fs::File;
use std::io::{stdout, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;

use anyhow::{bail, Context, Error};
use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use regex::Regex;

/// Wrapper type for the three fields in an rfile
pub type InputFastx = (String, Vec<String>);

#[cfg(not(target_arch = "wasm32"))]
type FastxRecord = (Vec<u8>, Option<Vec<u8>>);

/// Iterator for needletail records
#[cfg(not(target_arch = "wasm32"))]
pub struct NeedletailIterator {
    reader: Box<dyn needletail::FastxReader>,
}

#[cfg(not(target_arch = "wasm32"))]
impl NeedletailIterator {
    /// Construct from needletail readers
    pub fn new(reader: Box<dyn needletail::FastxReader>) -> Self {
        Self { reader }
    }
}

#[cfg(not(target_arch = "wasm32"))]
impl Iterator for NeedletailIterator {
    type Item = FastxRecord;

    fn next(&mut self) -> Option<FastxRecord> {
        let record = self.reader.next()?.expect("Invalid FASTA/Q record");
        let seq = record.seq();
        let qual = record.qual().map(|qual| qual.to_vec());
        Some((seq.to_vec(), qual))
    }
}

/// Open sequence files once, retaining the first record used for format detection.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn open_fastx_files(
    files: &[String],
) -> Result<(Vec<impl Iterator<Item = FastxRecord>>, bool), Error> {
    let mut readers = Vec::with_capacity(files.len());
    let mut reads = false;
    for file in files {
        let reader = match needletail::parse_fastx_file(file) {
            Ok(reader) => reader,
            Err(err) if err.kind == needletail::errors::ParseErrorKind::EmptyFile => continue,
            Err(err) => return Err(err).with_context(|| format!("Unable to open {file}")),
        };
        let mut records = NeedletailIterator::new(reader);
        let first = records.next();
        reads |= first.as_ref().is_some_and(|record| record.1.is_some());
        readers.push(first.into_iter().chain(records));
    }
    Ok((readers, reads))
}

/// Combine files for repeated sample names, preserving first-appearance order.
pub fn group_input_samples(input: Vec<InputFastx>) -> Vec<InputFastx> {
    let mut positions = HashMap::new();
    let mut samples: Vec<InputFastx> = Vec::new();
    for (name, mut files) in input {
        if let Some(&index) = positions.get(&name) {
            let sample: &mut InputFastx = &mut samples[index];
            sample.1.append(&mut files);
        } else {
            positions.insert(name.clone(), samples.len());
            samples.push((name, files));
        }
    }
    samples
}

/// Given a list of input files, parses them into triples of name, filename and
/// [`None`] to be used as sketch input.
pub fn read_input_fastas(seq_files: &[String]) -> Vec<InputFastx> {
    let mut input_files = Vec::new();
    // matches the file name (no extension) in a full path
    let re_path =
        Regex::new(r"^.+/(.+\.(fa|fasta|fa\.gz|fasta\.gz|fastq|fastq\.gz|fq|fq\.gz))$").unwrap();
    // matches the file name (no extension) with no path
    let re_name =
        Regex::new(r"^(.+\.(fa|fasta|fa\.gz|fasta\.gz|fastq|fastq\.gz|fq|fq\.gz))$").unwrap();
    for file in seq_files {
        let caps = re_path.captures(file).or(re_name.captures(file));
        let name = match caps {
            Some(capture) => capture[1].to_string(),
            None => file.to_string(),
        };
        input_files.push((name, vec![file.to_string()]));
    }
    input_files
}

/// Give a reordering for input files given some labels, putting the same labels next to each other
pub fn reorder_input_files(
    input_files: &Vec<(String, Vec<String>)>,
    phylo_clusters_file: &str,
) -> (Vec<usize>, Option<HashMap<String, String>>) {
    // Set of names, so only these are read from the cluster order
    log::info!("Reordering samples using labels in {phylo_clusters_file}");
    let input_names: HashSet<String> = input_files.iter().map(|fastx| fastx.0.clone()).collect();

    let f = File::open(phylo_clusters_file).unwrap_or_else(|_| {
        panic!(
            "Unable to
        open phylogenetic cluster file {phylo_clusters_file}"
        )
    });
    let f = BufReader::new(f);
    let mut cluster_order: HashMap<String, usize> = HashMap::new(); // Stores [cluster, cluster order index]
    let mut map_names_labels: HashMap<String, String> = HashMap::new(); // Stores [sample name, cluster]
    let mut label_order: Vec<(String, usize)> = Vec::with_capacity(input_files.len()); // Stores [sample name, index-to-be]
    let mut order_idx = 0;
    // Read through labels, assign each name to a cluster in increasing order
    for line in f.lines() {
        let line = line.expect("Unable to read line in phylo_clusters");
        let fields: Vec<&str> = line.split_terminator('\t').collect();
        if input_names.contains(fields[0]) {
            if let Some(idx) = cluster_order.get(fields[1]) {
                label_order.push((fields[0].to_string(), *idx));
            } else {
                cluster_order.insert(fields[1].to_string(), order_idx);
                label_order.push((fields[0].to_string(), order_idx));
                order_idx += 1;
            }
        }
        map_names_labels.insert(fields[0].to_string(), fields[1].to_string());
    }
    log::info!(
        "{} samples with {} unique labels",
        label_order.len(),
        cluster_order.len()
    );
    // Order the found labels by cluster they are associated with
    label_order.sort_unstable_by_key(|k| k.1);

    // Create a lookup table for name -> new index
    let mut reordered_dict = HashMap::with_capacity(label_order.len());
    for (new_idx, (reordered_name, _)) in label_order.iter().enumerate() {
        reordered_dict.insert(reordered_name, new_idx);
    }

    if reordered_dict.is_empty() {
        log::warn!("Could not find any sample names in {phylo_clusters_file}");
        ((0..input_files.len()).collect(), None)
    } else {
        // Use lookup table to create a list of new index for each input sample
        // This deals with missing labels
        let mut sample_order = Vec::with_capacity(input_files.len());
        let mut new_idx = reordered_dict.len() - 1;
        for sample_name in input_files {
            let sample_idx = if let Some(order) = reordered_dict.get(&sample_name.0) {
                *order
            } else {
                new_idx += 1;
                new_idx
            };
            sample_order.push(sample_idx);
        }
        log::info!(
            "Found {} of {} input samples with given labels",
            input_files
                .iter()
                .filter(|name| reordered_dict.contains_key(&name.0))
                .count(),
            input_files.len()
        );
        (sample_order, Some(map_names_labels))
    }
}

/// Validate output separators and replace empty metadata with `NA`.
/// Returns whether a value was missing.
pub(crate) fn normalise_metadata(value: &mut String) -> Result<bool, Error> {
    if value.contains(['\t', ',', ';']) {
        bail!("Metadata must not contain tabs, commas, or semicolons");
    }
    if value.trim().is_empty() {
        *value = "NA".to_owned();
        Ok(true)
    } else {
        Ok(false)
    }
}

/// Parse optional headerless `sample_name<TAB>metadata` input.
/// Missing or empty values become `NA`, with one aggregate warning per source.
pub fn parse_metadata_info<'a>(
    metadata_file: Option<&str>,
    sample_names: impl IntoIterator<Item = &'a str>,
) -> Result<Option<HashMap<String, String>>, Error> {
    let Some(metadata_file) = metadata_file else {
        return Ok(None);
    };
    let f = BufReader::new(
        File::open(metadata_file)
            .with_context(|| format!("Unable to open metadata file {metadata_file}"))?,
    );
    let mut values = HashMap::new();
    let (mut missing, mut nameless) = (0, 0);
    for line in f.lines() {
        let line = line.context("Unable to read metadata")?;
        if line.trim().is_empty() {
            continue;
        }
        // Keep the entire value so extra tabs are validated, not silently discarded.
        let (name, value) = line.split_once('\t').unwrap_or((&line, ""));
        if name.trim().is_empty() {
            nameless += 1;
            continue;
        }
        if values.contains_key(name) {
            bail!("Duplicate sample name in metadata: {name}");
        }
        let mut value = value.to_owned();
        missing += usize::from(
            normalise_metadata(&mut value)
                .with_context(|| format!("Invalid metadata for sample {name}"))?,
        );
        values.insert(name.to_owned(), value);
    }
    for name in sample_names {
        values.entry(name.to_owned()).or_insert_with(|| {
            missing += 1;
            "NA".to_owned()
        });
    }
    if missing > 0 || nameless > 0 {
        log::warn!(
            "Metadata: {missing} missing values set to NA; {nameless} records without sample names ignored"
        );
    }
    log::info!("Got metadata for {} samples", values.len());
    Ok(Some(values))
}

/// Validate and sort k-mer lists provided via the CLI
pub fn parse_kmers(k: &Kmers) -> Vec<usize> {
    if k.k_vals.is_some() && k.k_seq.is_some() {
        panic!("Only one of --k-vals or --k-seq should be specified");
    }

    let mut kmers = if let Some(k) = &k.k_vals {
        k.clone().to_vec()
    } else if let Some(k) = &k.k_seq {
        (k[0]..=k[1]).step_by(k[2]).collect()
    } else {
        panic!("Must specify --k-vals or --k-seq");
    };

    kmers.sort_unstable();
    if !kmers.iter().all(|&k| k >= 3) {
        panic!("K-mers must be >=3");
    }

    kmers
}

/// Set a buffered stream to write to.
///
/// Either a file (if [`Some`]) or stdout otherwise (if [`None`]).
pub fn set_ostream(oprefix: &Option<String>) -> BufWriter<Box<dyn Write + Send>> {
    let out_writer = match oprefix {
        Some(prefix) => {
            let path = Path::new(prefix);
            Box::new(File::create(path).unwrap()) as Box<dyn Write + Send>
        }
        None => Box::new(stdout()) as Box<dyn Write + Send>,
    };
    BufWriter::new(out_writer)
}

/// Obtain a list of input files and names from command line input.
///
/// If `file_list` is provided, read each line as `name\tseq1\tseq2`, where
/// `seq2` is optional, and if present the reverse fastqs. Otherwise, treat
/// as fasta.
///
/// If `seq_files` are provided use [`read_input_fastas`].
pub fn get_input_list(
    file_list: &Option<String>,
    seq_files: &Option<Vec<String>>,
) -> Vec<InputFastx> {
    if file_list.is_none() && seq_files.is_none() {
        panic!("No input files provided");
    }
    // Read input
    match file_list {
        Some(files) => {
            let mut input_files: Vec<InputFastx> = Vec::new();
            let f = File::open(files).unwrap_or_else(|_| {
                panic!(
                    "
            Unable to open file_list {files}"
                )
            });
            let f = BufReader::new(f);
            for line in f.lines() {
                let line = line.expect("Unable to read line in file_list");
                let fields: Vec<&str> = line.split_whitespace().collect();
                // 1 entry:           one fastX with name = file
                // 2 entries:         name, fastX
                // 3 or more entries: name, fastX1, fastX2, ...
                let parsed_input = match fields.len() {
                    0 => panic!("Unable to parse line in file_list"),
                    1 => ((fields[0].to_string()), vec![fields[0].to_string()]),
                    2 => ((fields[0].to_string()), vec![fields[1].to_string()]),
                    _ => {
                        let mut tmpvec = Vec::with_capacity(fields.len() - 1);
                        for file in fields.iter().skip(1) {
                            tmpvec.push(file.to_string());
                        }
                        ((fields[0].to_string()), tmpvec)
                    }
                };
                input_files.push(parsed_input);
            }
            input_files
        }
        None => read_input_fastas(seq_files.as_ref().unwrap()),
    }
}

/// Read the sample names provided in a `--subset`` file
pub fn read_subset_names(subset_file: &str) -> Vec<String> {
    let f = File::open(subset_file).unwrap_or_else(|_| panic!("Unable to open {subset_file}"));
    let f = BufReader::new(f);
    let mut subset_names = Vec::new();
    for line in f.lines() {
        subset_names.push(line.unwrap());
    }
    log::info!("Read {} names to subset", subset_names.len());
    subset_names
}

/// Read completeness values from a file and create a vector for each genome in the provided sketches.
/// Completeness values must be in [0.0, 1.0] — not percentages. Genomes not in the file default to 1.0.
pub fn read_completeness_file(
    completeness_file: &str,
    sketches: &MultiSketch,
) -> Result<Vec<f64>, crate::Error> {
    let mut completeness_vec = vec![1.0_f64; sketches.number_samples_loaded()];
    let not_in_sketch = Mutex::new(Vec::new());
    let out_of_range = Mutex::new(Vec::new());

    let f = File::open(completeness_file)
        .with_context(|| format!("Failed to open completeness file: {completeness_file}"))?;
    let f = BufReader::new(f);

    let lines: Vec<String> = f.lines().collect::<Result<Vec<_>, _>>().with_context(|| {
        format!("Failed to read lines from completeness file: {completeness_file}")
    })?;

    let updates: Vec<(usize, f64)> = lines
        .par_iter()
        .filter_map(|line| {
            let (genome_id, completeness_str) = line.split_once('\t')?;
            let Ok(completeness) = completeness_str.trim().parse::<f64>() else {
                log::warn!(
                    "Could not parse completeness value for '{genome_id}': '{completeness_str}' — skipping"
                );
                return None;
            };
            if !(0.0..=1.0).contains(&completeness) {
                out_of_range
                    .lock()
                    .unwrap()
                    .push(format!("{genome_id}: {completeness}"));
                return None;
            }
            if let Some(index) = sketches.get_sample_index(genome_id) {
                Some((index, completeness))
            } else {
                not_in_sketch.lock().unwrap().push(genome_id.to_string());
                None
            }
        })
        .collect();

    // Out-of-range values are most likely percentages (0–100) instead of fractions (0–1.0)
    let invalid = out_of_range.into_inner().unwrap();
    if !invalid.is_empty() {
        anyhow::bail!(
            "Completeness values must be in [0.0, 1.0], not percentages. \
             Found {} out-of-range value(s) in {completeness_file}:\n  {}",
            invalid.len(),
            invalid.join("\n  ")
        );
    }

    let mut matched = vec![false; sketches.number_samples_loaded()];
    for (index, completeness) in updates {
        completeness_vec[index] = completeness;
        matched[index] = true;
    }

    let not_found = not_in_sketch.into_inner().unwrap();
    if !not_found.is_empty() {
        log::warn!(
            "{} genome(s) in completeness file not found in sketch database (ignored): {}",
            not_found.len(),
            not_found.join(", ")
        );
    }

    // Report sketch genomes not found in completeness file
    let missing: Vec<String> = matched
        .iter()
        .enumerate()
        .filter(|(_, &m)| !m)
        .map(|(i, _)| sketches.sketch_name(i).to_string())
        .collect();
    if !missing.is_empty() {
        log::warn!(
            "{} genome(s) not found in completeness file, using default 1.0: {}",
            missing.len(),
            missing.join(", ")
        );
    }

    Ok(completeness_vec)
}

#[cfg(test)]
use pretty_assertions::assert_eq;
#[cfg(test)]
use tempfile::NamedTempFile;

#[test]
fn test_reorder_input_files() {
    // Create a temporary file for phylogenetic cluster labels
    let mut temp_file = NamedTempFile::new().expect("Failed to create temp file");
    writeln!(
        temp_file,
        "sample1\tspecies A\nsample2\tspeciesB\nsample3\tspecies A\nsample4\tspeciesC\nsample6\tspeciesD"
    )
    .expect("Failed to write to temp file");

    let input_files = vec![
        ("sample1".to_string(), vec!["assembly1.fa".to_string()]),
        ("sample2".to_string(), vec!["assembly2.fa".to_string()]),
        ("sample3".to_string(), vec!["assembly3.fa".to_string()]),
        ("sample4".to_string(), vec!["assembly4.fa".to_string()]),
        ("sample5".to_string(), vec!["assembly5.fa".to_string()]),
    ];

    let phylo_clusters_file = temp_file.path().to_str().unwrap();
    let reordered_indices = reorder_input_files(&input_files, phylo_clusters_file);

    assert_eq!(reordered_indices.0.len(), input_files.len());
    assert_eq!(reordered_indices.0, vec![0, 2, 1, 3, 4]) // 1(A), 3(A), 2(B), 4(C), 5(NA) (sample6 not included)
}
