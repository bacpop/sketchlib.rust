//! Fast distance calculations between biological sequences (DNA, AA).
//! Distances are based on bindash approximations of the Jaccard
//! distance, with the [PopPUNK method](https://poppunk.bacpop.org/index.html) to calculate core and accessory distances. nthash/aahash
//! are used for hash functions to create the sketches.
//!
//! ## Important biological considerations
//!
//! - Core/accessory distances are only tested within-species (>95% ANI). Using input
//!   above these distances is unsupported and may lead to poor estimation of distances
//!   without clear warning.
//! - Short k-mer lengths are likely to match at random, see [PopPUNK's docs](https://poppunk-docs.bacpop.org/sketching.html#choosing-the-right-k-mer-lengths)
//!   for information on how to select good lengths.
//! - ANI distance resolution is highly affected by sketch size at higher mismatch
//!   levels, so note that if you see lots of samples at around 80% they may be much lower than
//!   this. We recommend checking the Jaccard values in this case, if they are close to 0
//!   you should increase the sketch size.
//!
//! ## Files/databases
//!
//! Sketch databases have two files: `.skm` which is the metadata (samples names, base counts etc)
//! and `.skd` which is the actual sketch data. These must have the same prefix.
//!
//! *NB: Sketch format was updated in v0.4.0 (breaking). Previous databases are 'legacy' and you can still calculate distances within them, but not as queries between legacy and new format databases. We recommend resketching if possible. Older releases are also available to continue to work with these files in full.*
//!
//! Inverted indexes are `.ski` files, and should be specified using their full name (not just the prefix).
//! These optionally include and `.skq` file which is needed if used for preclustering.
//!
//! ## Usage
//! With all options we typically recommend using `-v` to see all progress during the run.
//!
//! ### Sketching
//!
//! Using input fasta/fastq files, create a sketch database. Run `sketchlib sketch -h` to see the help.
//!
//! - List .fasta files on the command line, or use `-f` to provide a file(s). Inputs can be gzipped or not, this is automatically detected.
//!   From file, these are one line per sample listing:
//!     - One column (fasta input): file name, which is also used as the sample name
//!     - Two columns (fasta input): sample name and file name
//!     - Three columns (fastq input): sample name and two read files
//! - To set the k-mer size in the sketch database you can either give a list of sizes with `--k-vals`
//!   or a sequence `--k-seq` with start,stop,step. e.g. `--k-seq 17,29,4` would sketch at k=17, 21, 25 and 29.
//! - Some k-mer ranges we have found to work for various genomes:
//!   | Domain/pathogen    | Typical genome size | Core distance π | min-k | max-k |
//!   |--------------------|---------------------|-----------------|-------|-------|
//!   | Beta-coronaviruses | 20kb                | 0.1             | 6     | 15    |
//!   | Bacteria           | 2-5Mb               | ~0.01-0.04      | 13    | 29    |
//!   | Fungi              | 16Mb                | ~0.01           | 15    | 31    |
//!   | Plasmodium         | 23Mb                | 0.0005          | 17    | 31    |
//! - Set the sketch size with `-s`. Typically 1000 is enough for species level resolution, 10000 for within-species/strain
//!   resolution and 100000-1000000 for SNP level resolution.
//! - To sketch amino acid sequences use `--seq-type aa --concat-fasta` if you have the typical case
//!   of each fasta file being a multifasta with many aa sequences. Each one will then be its own sample.
//!
//! ### Distances
//!
//! To compute internal all-vs-all core and accessory distances use:
//! ```bash
//! sketchlib dist db_name
//! ```
//! Note the database names can be the prefix, or the full path to the .skm file. The output
//! is in pairwise 'long' format, which lists the upper triangle of the distance matrix row-by-row.
//!
//! To calculate distances between two different sample sets, each in their own sketch database, use:
//! ```bash
//! sketchlib dist db1 db2
//! ```
//! For example, if you want to query distances of a new sample against an existing database,
//! first sketch the new sample with e.g. `sketchlib sketch -o db2 new_sample.fasta`, then
//! run the above command.
//!
//! Modifiers:
//! - Use `-k` to calculate Jaccard distance at the given k. Otherwise the default is to
//!   calculate across multiple k and output core and accessory distances.
//! - Use `--ani` with `-k` to transform the Jaccard distance into average nucleotide identity.
//! - Use `--subset` to provide a list of sample names to include in the distance calculations,
//!   only these sample will be loaded from the `.skd` file.
//! - Use `-o` to write the distances to a file. The default it to write to stdout, so you can also
//!   use `>` to redirect to a file (progress messages are written to stderr).
//! - Use `--knn` to only keep this many nearest neighbour distances. For very large databases
//!   it may be useful to keep only ~50 distances. This makes the memory use manageable. This sparse output
//!   can be used with e.g. [mandrake](https://github.com/bacpop/mandrake).
//!
//! ### Inverted indexes
//!
//! Inverted indexes can be used for:
//!
//! - Compressed storage of large numbers of sketches.
//! - Fast querying of new samples against large numbers of sketches.
//! - Preclustering to speed up distance operations.
//!
//! #### Building
//!
//! Similar to a normal sketch:
//! ```bash
//! sketchlib inverted build -o inverted -v -k 21 -s 10 -f rfile.txt
//! ```
//! Provide sample labels (for example species, or clusters) with `--phylo-clusters`,
//! tab separated sample and label. These do not need to totally overlap with the samples in
//! the database. Samples will be reordered so that clustered samples are next to each
//! other in the index, reducing size and increasing efficiency.
//!
//! #### Querying
//!
//! Query samples can be provided as a list or with `-f`:
//! ```bash
//! sketchlib inverted query -v -f qfile.txt --query-type match-count inverted.ski
//! ```
//! Queries will be sketched anew each time, we do not yet support saving these sketches.
//!
//! Attach metadata to references with `inverted build --metadata reference_metadata.tsv`,
//! and to queries with `inverted query --metadata query_metadata.tsv`. Both files are
//! headerless, with `sample_name<TAB>metadata` records. Missing or empty values become
//! `NA`; blank lines are ignored and records without sample names are skipped, with
//! one aggregate warning per source. Metadata cannot contain tabs, commas, or semicolons.
//!
//! Names are printed as `name;metadata` when metadata is available. Match lists remain
//! comma-separated, for example `query;description<TAB>refA;description,refB;description`.
//! In `match-count`, reference metadata appears in the header and query metadata in
//! the first field of each row. Use `--suppress-metadata` to output names alone.
//!
//! Three query types are supported:
//! - `match-count` (default). Gives the count of bins matching between samples and queries.
//! - `all-bins`. Give samples which have identical sketches to the query.
//! - `any-bins`. Gives samples which have at least one bin matching with the query.
//!
//! To convert from counts to a Jaccard index, you can use the count (intersection, c) from
//! the first mode using the sketch size (s) by J = c / (2s - c).
//!
//! All bins will (rapidly) use AND operations to find very close neighbours, any bins
//! will use OR operations to rule out very distant neighbours.
//!
//! #### Preclustering
//! This is an accelerated nearest neighbour query reducing the total number of comparisons, that requires:
//! - An inverted index file and corresponding `.skq`, both generated by default
//!   by `inverted build`. The inverted index should use a small sketch size (e.g. ~10).
//! - A standard sketch database with `.skd` and `.skm`.
//!
//! So with `inverted.ski`, `inverted.skq`, `standard.skd` and `standard.skm` one can run:
//! ```bash
//! sketchlib inverted precluster -v --knn 10 inverted.ski --skd standard --ani
//! ```
//!
//! ### Containment
//!
//! Build DNA references with `sketch --containment` or `inverted build --containment`.
//! These retain 32-bit fingerprints and occupied bins without densification; `info`
//! reports `bin_bits` and `containment`. Ordinary and legacy files retain their
//! existing interpretation, but cannot be used by containment `distance`.
//!
//! ```bash
//! sketchlib sketch --containment -f references.tsv -k 15,21,31 -o references
//! sketchlib preprocess -f queries.tsv --min-qual 20 -o queries
//! sketchlib distance references.skm queries.skp --threads 4 -o containment.tsv
//! sketchlib distance references.skd -f queries.tsv --k-vals 15,21
//! ```
//!
//! Rfile samples (including paired FASTQ files) and samples in a `.skp` remain
//! separate; repeated names combine their files. Only positional sequence files
//! supplied to `distance` are pooled. Positional files supplied to `preprocess`
//! remain separate samples. Packed samples are read sequentially, holding one
//! sample's packed bases/offsets in memory and consuming hashes as generated.
//!
//! Output is a headered TSV with a row for each query/reference pair and three
//! columns per k: intersection, occupied-reference-bin size, and their ratio.
//! Default k values come from the reference; `--k-vals`/`--k-seq` select a subset.
//! Hashing inherits the reference strand policy. Each bin matches at most once;
//! query multiplicity does not change the result. The ratio is the raw containment
//! index, without a sequence-identity transform or fingerprint-collision correction.
//!
//! FASTQ quality filtering uses Phred+33 and occurs before `.skp` is written;
//! querying `.skp` cannot override `--min-qual`. Query minimum-count filtering is
//! deferred, while reference sketching retains `--min-count`. Reference samples
//! lacking eligible k-mers at any requested k are warned and skipped; empty queries
//! retain zero-match rows. A zero reference denominator reports containment zero.
//!
//! `dist`, `inverted query`, and `inverted precluster` reject containment references.
//! No containment mode supports legacy bin bits. Standard database maintenance
//! preserves mode and occupancy; incompatible merges fail. Containment inverted
//! builds omit the unused `.skq` companion. See the README for complete examples.
//!
//! ### Other operations
//!
//! - `merge` joins two existing sketch databases.
//! - `append` sketches new input samples, and adds them to an existing database.
//! - `delete` removes samples from a sketch database.
//!

#![warn(missing_docs)]
#![allow(clippy::too_many_arguments)]

#[cfg(not(target_arch = "wasm32"))]
use std::io::Write;
#[cfg(not(target_arch = "wasm32"))]
use std::time::Instant;

#[macro_use]
extern crate arrayref;
extern crate num_cpus;
use anyhow::{bail, Error};

pub mod cli;
#[cfg(not(target_arch = "wasm32"))]
use crate::cli::*;
#[cfg(target_arch = "wasm32")]
use crate::cli::{InvertedQueryType, DEFAULT_MINCOUNT, DEFAULT_MINQUAL};

#[cfg(not(target_arch = "wasm32"))]
use crate::hashing::HashType;

#[cfg(not(target_arch = "wasm32"))]
use hashbrown::{HashMap, HashSet};

#[cfg(not(target_arch = "wasm32"))]
pub mod containment;
pub mod preprocessed;

pub mod sketch;
#[cfg(not(target_arch = "wasm32"))]
use crate::sketch::multisketch::MultiSketch;
#[cfg(not(target_arch = "wasm32"))]
use crate::sketch::sketch_datafile::SketchArrayReader;
#[cfg(not(target_arch = "wasm32"))]
use crate::sketch::{num_bins, sketch_files};

pub mod inverted;
use crate::inverted::Inverted;

pub mod distances;
#[cfg(not(target_arch = "wasm32"))]
use crate::distances::*;

pub mod io;

#[cfg(not(target_arch = "wasm32"))]
use crate::io::{
    get_input_list, parse_kmers, parse_metadata_info, read_completeness_file, read_subset_names,
    reorder_input_files, set_ostream,
};

pub mod hashing;

pub mod utils;
use crate::utils::get_progress_bar;
#[cfg(not(target_arch = "wasm32"))]
use crate::utils::strip_sketch_extension;
pub use utils::save_sketch_data;

#[cfg(target_arch = "wasm32")]
pub mod fastx_wasm;

#[cfg(not(target_arch = "wasm32"))]
use std::fs::{File, OpenOptions};
#[cfg(not(target_arch = "wasm32"))]
use std::io::copy;

#[cfg(not(target_arch = "wasm32"))]
use std::io::BufRead;
#[cfg(not(target_arch = "wasm32"))]
use std::path::Path;

/// Default k-mer size for (genome) sketching
pub const DEFAULT_KMER: usize = 21;

#[cfg(target_arch = "wasm32")]
use wasm_bindgen::prelude::*;
#[cfg(target_arch = "wasm32")]
extern crate console_error_panic_hook;

#[doc(hidden)]
#[cfg(not(target_arch = "wasm32"))]
pub fn main() -> Result<(), Error> {
    let args = cli_args();
    if args.quiet {
        simple_logger::init_with_level(log::Level::Error).unwrap();
    } else if args.verbose {
        simple_logger::init_with_level(log::Level::Info).unwrap();
        // simple_logger::init_with_level(log::Level::Trace).unwrap();
    } else {
        simple_logger::init_with_level(log::Level::Warn).unwrap();
    }

    let mut print_success = true;
    let start = Instant::now();
    let result = match &args.command {
        Commands::Sketch {
            containment,
            seq_files,
            file_list,
            concat_fasta,
            output,
            kmers,
            sketch_size,
            seq_type,
            level,
            single_strand,
            min_count,
            min_qual,
            threads,
        } => {
            if *containment && *seq_type != HashType::DNA {
                log::error!("Containment supports DNA references only");
                bail!("Unsupported containment sequence type");
            }
            anyhow::ensure!(*sketch_size > 0, "Sketch size must be positive");
            if *concat_fasta && matches!(*seq_type, HashType::DNA) {
                panic!("--concat-fasta currently only supported with --seq-type aa");
            }

            set_threads_with_writer(*threads);

            // Read input
            log::info!("Getting input files");
            let input_files = io::group_input_samples(get_input_list(file_list, seq_files));
            log::info!("Parsed {} samples in input list", input_files.len());
            let kmers = parse_kmers(kmers);
            // Build, merge
            let rc = !*single_strand;
            // Set aa level
            let seq_type = if let HashType::AA(_) = seq_type {
                HashType::AA(level.clone())
            } else {
                seq_type.clone()
            };

            let (_, sketch_bins, _) = num_bins(*sketch_size);
            log::info!(
                "Running sketching: k:{kmers:?}; sketch_size:{sketch_bins}; seq:{seq_type:?}; threads:{threads}"
            );
            let mut sketches = sketch_files(
                output,
                &input_files,
                *concat_fasta,
                &kmers,
                sketch_bins,
                &seq_type,
                rc,
                *min_count,
                *min_qual,
                args.quiet,
                *containment,
            );
            let sketch_vec =
                MultiSketch::new(&mut sketches, sketch_bins, &kmers, seq_type, *containment);
            sketch_vec
                .save_metadata(output)
                .expect("Error saving metadata");
            Ok(())
        }
        Commands::Preprocess {
            seq_files,
            file_list,
            output,
            min_qual,
        } => {
            let samples = io::group_input_samples(get_input_list(file_list, seq_files));
            preprocessed::Preprocessed::save_samples(output, &samples, *min_qual)
        }
        Commands::Distance {
            ref_db,
            seq_files,
            file_list,
            output,
            k_vals,
            k_seq,
            min_qual,
            threads,
        } => {
            check_and_set_threads(*threads);
            let requested = if k_vals.is_some() || k_seq.is_some() {
                Some(parse_kmers(&Kmers {
                    k_vals: k_vals.clone(),
                    k_seq: k_seq.clone(),
                }))
            } else {
                None
            };
            containment::distance(ref_db, seq_files, file_list, requested, *min_qual, output)
        }
        Commands::Dist {
            ref_db,
            query_db,
            output,
            knn,
            subset,
            kmer,
            ani,
            threads,
            ref_completeness_file,
            query_completeness_file,
            completeness_cutoff,
        } => {
            if knn.is_none() {
                // Dense path streams output via an internal writer thread running
                // concurrently with compute (mirrors Sketch/Append/Inverted Build/Query).
                set_threads_with_writer(*threads);
            } else {
                // Sparse/kNN path: unchanged, single-shot write, no writer thread.
                check_and_set_threads(*threads);
            }

            let mut output_file = set_ostream(output);

            let ref_db_name = utils::strip_sketch_extension(ref_db);

            let mut references = MultiSketch::load_metadata(ref_db_name)
                .unwrap_or_else(|_| panic!("Could not read sketch metadata from {ref_db}.skm"));

            references.reject_containment()?;
            log::info!("Loading sketch data from {ref_db_name}.skd");
            if let Some(subset_file) = subset {
                let subset_names = read_subset_names(subset_file);
                references.read_sketch_data_block(ref_db_name, &subset_names);
            } else {
                references.read_sketch_data(ref_db_name);
            }
            log::info!("Read reference sketches:\n{references:?}");
            let n = references.number_samples_loaded();
            let ref_completeness_vec: Option<Vec<f64>> =
                if let Some(file_path) = ref_completeness_file {
                    Some(read_completeness_file(file_path, &references)?)
                } else {
                    None
                };

            let dist_type = set_k(&references, *kmer, *ani).unwrap_or_else(|e| {
                panic!("Error setting k size: {e}");
            });

            // Read queries if supplied. Note no subsetting here
            let queries = if let Some(query_db_name) = query_db {
                log::info!("Loading query sketches from {query_db_name}.skm/.skd");
                let queries = MultiSketch::load(query_db_name)
                    .unwrap_or_else(|_| panic!("Could not read sketch data from {query_db_name}"));
                queries.reject_containment()?;
                log::info!("Read query sketches:\n{queries:?}");
                if references.is_legacy_format() != queries.is_legacy_format() {
                    bail!(
                        "Cannot compare reference and query databases with different sketch generations (reference is_legacy={}, query is_legacy={}): legacy (pre-v0.4) and new-format databases use incompatible bin-packing schemes and cannot be directly compared. Please re-sketch both databases with the current version.",
                        references.is_legacy_format(),
                        queries.is_legacy_format()
                    );
                }
                Some(queries)
            } else {
                None
            };

            match queries {
                None => {
                    // Ref v ref functions
                    match knn {
                        None => {
                            // Self mode (dense)
                            log::info!("Calculating all ref vs ref distances");
                            log::info!("Streaming out in long matrix form");
                            self_dists_all_stream(
                                &mut output_file,
                                &references,
                                n,
                                dist_type,
                                args.quiet,
                                ref_completeness_vec.as_ref(),
                                *completeness_cutoff,
                                *threads,
                            )?;
                        }
                        Some(mut nn) => {
                            // Self mode (sparse): a genome cannot be its own neighbour
                            if nn >= n {
                                log::warn!("knn={nn} is higher than number of samples={n}");
                                nn = n - 1;
                            }
                            log::info!("Calculating sparse ref vs ref distances with {nn} nearest neighbours");
                            let distances = self_dists_knn(
                                &references,
                                n,
                                nn,
                                dist_type,
                                args.quiet,
                                ref_completeness_vec.as_ref(),
                                *completeness_cutoff,
                            );

                            log::info!("Writing out in sparse matrix form");
                            write!(output_file, "{distances}")
                                .expect("Error writing output distances");
                        }
                    }
                }
                Some(query_db) => {
                    let query_completeness_vec: Option<Vec<f64>> =
                        if let Some(file_path) = query_completeness_file {
                            Some(read_completeness_file(file_path, &query_db)?)
                        } else {
                            None
                        };
                    let n_query = query_db.number_samples_loaded();
                    match knn {
                        Some(mut nn) => {
                            // Cross-query mode: query genomes never overlap ref genomes, so knn=n is valid
                            if nn > n {
                                log::warn!(
                                    "knn={nn} is higher than number of reference samples={n}"
                                );
                                nn = n;
                            }
                            // Cross-query mode (sparse kNN)
                            log::info!("Calculating sparse ref vs query distances with {nn} nearest neighbours");
                            let distances = cross_dists_knn(
                                &references,
                                &query_db,
                                n,
                                n_query,
                                nn,
                                dist_type,
                                args.quiet,
                                ref_completeness_vec.as_ref(),
                                query_completeness_vec.as_ref(),
                                *completeness_cutoff,
                            );
                            log::info!("Writing out in sparse matrix form");
                            write!(output_file, "{distances}")
                                .expect("Error writing output distances");
                        }
                        None => {
                            // Cross-query mode (dense, all pairs)
                            log::info!("Calculating all ref vs query distances");
                            log::info!("Streaming out in long matrix form");
                            cross_dists_all_stream(
                                &mut output_file,
                                &references,
                                &query_db,
                                n,
                                n_query,
                                dist_type,
                                args.quiet,
                                ref_completeness_vec.as_ref(),
                                query_completeness_vec.as_ref(),
                                *completeness_cutoff,
                                *threads,
                            )?;
                        }
                    }
                }
            }
            Ok(())
        }
        Commands::Merge { db1, db2, output } => {
            let ref_db_name1 = utils::strip_sketch_extension(db1);
            let ref_db_name2 = utils::strip_sketch_extension(db2);

            log::info!("Reading input metadata");
            let mut sketches1: MultiSketch = MultiSketch::load_metadata(ref_db_name1)
                .unwrap_or_else(|_| {
                    panic!("Could not read sketch metadata from {ref_db_name1}.skm")
                });

            let sketches2: MultiSketch =
                MultiSketch::load_metadata(ref_db_name2).unwrap_or_else(|_| {
                    panic!("Could not read sketch metadata from {ref_db_name2}.skm")
                });
            // check compatibility
            if !sketches1.is_compatible_with(&sketches2) {
                log::error!("Databases have incompatible modes, widths, k values, or sketch sizes");
                bail!("Databases are not compatible for merging");
            }
            if sketches1.is_legacy_format() {
                log::warn!("Merging legacy-format (pre-v0.4) sketch databases; distances calculated against the result will use legacy mode. Resketching advised.");
            }

            log::info!("Merging metadata to {output}.skm");
            let merged_sketch = sketches1.merge_sketches(&sketches2);
            // merge metadata
            merged_sketch
                .save_metadata(output)
                .unwrap_or_else(|_| panic!("Couldn't save metadata to {output}"));

            // merge actual sketch data
            log::info!("Merging and saving sketch data to {output}.skd");
            utils::save_sketch_data(ref_db_name1, ref_db_name2, output)
        }
        Commands::Inverted { command } => match command {
            InvertedCommands::Build {
                containment,
                seq_files,
                file_list,
                output,
                no_write_skq,
                phylo_clusters,
                metadata,
                single_strand,
                min_count,
                min_qual,
                threads,
                sketch_size,
                kmer_length,
            } => {
                anyhow::ensure!(*sketch_size > 0, "Sketch size must be positive");
                anyhow::ensure!(*kmer_length >= 3, "K-mers must be >=3");
                set_threads_with_writer(*threads);

                // Get input files
                log::info!("Getting input files");
                let input_files: Vec<(String, Vec<String>)> =
                    io::group_input_samples(get_input_list(file_list, seq_files));
                log::info!("Parsed {} samples in input list", input_files.len());

                let mut differentsamples: HashSet<String> = HashSet::new();

                for i in input_files.iter() {
                    differentsamples.insert(i.0.clone());
                }

                // Reordering by phylogenetic cluster, or default
                let (file_order, map_names_labels) =
                    if let Some(phylo_clusters_file) = phylo_clusters {
                        reorder_input_files(&input_files, phylo_clusters_file)
                    } else {
                        // Check first if there are repeated samples

                        let tmpnamesset = input_files
                            .iter()
                            .map(|x| x.0.clone())
                            .collect::<HashSet<String>>();
                        if tmpnamesset.len() == input_files.len() {
                            ((0..input_files.len()).collect(), None)
                        } else {
                            let mut tmpoutvec: Vec<usize> = vec![0; input_files.len()];
                            let mut tmpmap: HashMap<String, usize> = HashMap::new();

                            for (i, name) in tmpnamesset.iter().enumerate() {
                                tmpmap.insert(name.clone(), i);
                            }
                            for i in 0..tmpoutvec.len() {
                                tmpoutvec[i] = tmpmap[&input_files[i].0];
                            }

                            (tmpoutvec, None)
                        }
                    };

                // If phylogenetic cluster labels were provided, create the list of them
                let phylo_cluster_labels = if let Some(themaplabels) = map_names_labels {
                    let mut tmpvec: Vec<String> = vec!["".to_string(); differentsamples.len()];
                    file_order
                        .iter()
                        .zip(&input_files)
                        .for_each(|(idx, (name, _))| {
                            // log::info!("{:?} {:?}", name, idx);
                            tmpvec[*idx] = themaplabels.get(name).unwrap_or(&"".to_owned()).clone();
                        });
                    Some(tmpvec)
                } else {
                    None
                };

                // Align metadata with the same sample order as the index.
                let sample_metadata = parse_metadata_info(
                    metadata.as_deref(),
                    input_files.iter().map(|(name, _)| name.as_str()),
                )?;
                let metadata_vec = sample_metadata.map(|sample_metadata| {
                    let mut tmpvec: Vec<String> = vec!["".to_string(); differentsamples.len()];
                    file_order
                        .iter()
                        .zip(&input_files)
                        .for_each(|(idx, (name, _))| {
                            tmpvec[*idx] = sample_metadata[name].clone();
                        });
                    tmpvec
                });

                let skq_file = if *no_write_skq {
                    None
                } else {
                    Some(format!("{output}.skq"))
                };

                let rc = !*single_strand;
                let seq_type = &HashType::DNA;
                let inverted = Inverted::new(
                    &input_files,
                    skq_file,
                    &file_order,
                    *kmer_length,
                    *sketch_size, // unconstrained, equals the number of bins here, doesn't need to be a multiple of 64
                    seq_type,
                    rc,
                    *min_count,
                    *min_qual,
                    args.quiet,
                    &metadata_vec,
                    &phylo_cluster_labels,
                    *containment,
                );
                inverted.save(output)?;
                log::info!("Index info:\n{inverted:?}");
                Ok(())
            }
            InvertedCommands::Query {
                ski,
                seq_files,
                file_list,
                output,
                query_type,
                metadata,
                suppress_metadata,
                min_count,
                min_qual,
                threads,
            } => {
                let mut output_file = set_ostream(output);

                // Get input files
                log::info!("Getting input queries");
                let input_files: Vec<(String, Vec<String>)> = get_input_list(file_list, seq_files);
                log::info!("Parsed {} samples in input query list", input_files.len());
                let query_metadata = parse_metadata_info(
                    metadata.as_deref(),
                    input_files.iter().map(|(name, _)| name.as_str()),
                )?;
                let inverted_index = Inverted::load(
                    strip_sketch_extension(ski),
                    query_metadata,
                    *suppress_metadata,
                )?;
                log::info!("Read inverted index:\n{inverted_index:?}");

                inverted_index.reject_containment()?;

                log::info!("Sketching input queries");
                set_threads_with_writer(*threads); // Writer thread
                let (queries, query_names) =
                    inverted_index.sketch_queries(&input_files, *min_count, *min_qual, args.quiet);

                log::info!("Running queries in mode: {query_type}");
                inverted_index.query_stream(
                    &mut output_file,
                    &queries,
                    &query_names,
                    query_type,
                    *threads,
                    args.quiet,
                )
            }
            InvertedCommands::Precluster {
                ski,
                skd,
                count,
                output,
                mut knn,
                ani,
                threads,
                ref_completeness_file,
                completeness_cutoff,
                retain_unmatched,
            } => {
                check_and_set_threads(*threads);

                // Load the inverted index
                let input_prefix = strip_sketch_extension(ski);
                let inverted_index = Inverted::load(input_prefix, None, false)?;
                inverted_index.reject_containment()?;

                // Two mutually exclusive modes
                if *count {
                    let prefilter_pairs = inverted_index.count_prefilter_pairs(args.quiet);
                    let n_samples = inverted_index.n_samples() as u64;
                    let maximum_pairs = n_samples * n_samples.saturating_sub(1) / 2;
                    println!(
                        "Identified {} prefilter pairs from a max of {} ({:.1}%)",
                        prefilter_pairs,
                        maximum_pairs,
                        100.0 * prefilter_pairs as f64 / maximum_pairs as f64,
                    );
                } else if let Some(ref_db_input) = skd {
                    let mut output_file = set_ostream(output);

                    // Open the .skq
                    let skq_filename = &format!("{input_prefix}.skq");
                    log::info!("Loading queries from {skq_filename}");
                    let (mmap, bin_stride, kmer_stride, sample_stride) =
                        (false, 1, 1, inverted_index.sketch_size());
                    let mut skq_reader = SketchArrayReader::open(
                        skq_filename,
                        mmap,
                        bin_stride,
                        kmer_stride,
                        sample_stride,
                    );
                    let skq_bins =
                        skq_reader.read_all_from_skq(sample_stride * inverted_index.sketch_size());

                    // Load the .skd/.skm
                    let ref_db_name = utils::strip_sketch_extension(ref_db_input);
                    log::info!("Loading reference sketches from {ref_db_name}.skm/.skd");
                    let references = MultiSketch::load(ref_db_name).unwrap_or_else(|_| {
                        panic!("Could not read sketch data from {ref_db_name}")
                    });
                    references.reject_containment()?;
                    log::info!("Read reference sketches:\n{references:?}");
                    let n = references.number_samples_loaded();
                    if knn >= n {
                        log::warn!("knn={knn} is higher than number of samples={n}");
                        knn = n - 1;
                    }

                    // Check that k-mer exists in the .skd, and find its index
                    let kmer = inverted_index.kmer();
                    // This panics if k not found. Maybe more graceful error if this happens
                    let dist_type = set_k(&references, Some(kmer), *ani).unwrap_or_else(|e| {
                        panic!("K-mer size {kmer} used for .ski not found in .skd: {e}");
                    });

                    let ref_completeness_vec: Option<Vec<f64>> =
                        if let Some(file_path) = ref_completeness_file {
                            Some(read_completeness_file(file_path, &references)?)
                        } else {
                            None
                        };
                    // Run the distances with both indexes
                    log::info!(
                        "Calculating sparse ref vs ref distances with {knn} nearest neighbours"
                    );
                    log::info!(
                        "Preclustering with k={} and s={}",
                        kmer,
                        inverted_index.sketch_size()
                    );
                    if let Some(ref mode) = retain_unmatched {
                        log::info!("Retain unmatched mode: {mode}");
                    }
                    let distances = self_dists_knn_precluster(
                        &references,
                        &inverted_index,
                        &skq_bins,
                        skq_reader.sample_stride,
                        n,
                        knn,
                        dist_type,
                        args.quiet,
                        ref_completeness_vec.as_ref(),
                        *completeness_cutoff,
                        retain_unmatched,
                    );

                    // Write the results
                    log::info!("Writing out in sparse matrix form");
                    write!(output_file, "{distances}").expect("Error writing output distances");
                }

                Ok(())
            }
        },

        Commands::Append {
            db,
            seq_files,
            file_list,
            output,
            single_strand,
            min_count,
            min_qual,
            concat_fasta,
            threads,
            level,
        } => {
            set_threads_with_writer(*threads);
            //get input files
            log::info!("Getting input files");
            let input_files = io::group_input_samples(get_input_list(file_list, seq_files));
            log::info!("Parsed {} samples in input list", input_files.len());

            //check if any of the new files are already existant in the db
            let db = utils::strip_sketch_extension(db);
            let db_metadata = MultiSketch::load_metadata(db)?;
            let containment = db_metadata.is_containment();

            if !db_metadata.append_compatibility(&input_files) {
                panic!("Databases are not compatible for merging.")
            }
            log::info!("Passed concat check");

            // read out sketching information needed to sketch the new files
            let kmers = db_metadata.kmer_lengths();
            let rc = if containment {
                db_metadata.strand_policy()?
            } else {
                !*single_strand
            };
            let sketch_size = db_metadata.sketch_size;
            let seq_type = db_metadata.get_hash_type();
            if *concat_fasta && matches!(*seq_type, HashType::DNA) {
                panic!("--concat-fasta currently only supported with --seq-type aa");
            }

            log::info!(
                "Running sketching: k:{:?}; sketch_size:{}; seq:{:?}; threads:{}",
                kmers,
                sketch_size * u64::BITS as u64,
                seq_type,
                threads,
            );

            let seq_type = if let HashType::AA(_) = seq_type {
                HashType::AA(level.clone())
            } else {
                seq_type.clone()
            };
            // sketch genomes and save them to concat output file
            let mut db2_sketches = sketch_files(
                output,
                &input_files,
                *concat_fasta,
                kmers,
                sketch_size,
                &seq_type,
                rc,
                *min_count,
                *min_qual,
                args.quiet,
                containment,
            );
            let mut db2_metadata =
                MultiSketch::new(&mut db2_sketches, sketch_size, kmers, seq_type, containment);

            // save skd data from db1 and from freshly sketched input files
            log::info!("Merging and saving sketch data to {output}.skd");

            let mut output_file = OpenOptions::new()
                .create(true)
                .append(true)
                .open(format!("{output}.skd"))?;
            // stream sketch data directly to concat output file
            let mut db_sketch = File::open(format!("{db}.skd"))?;
            copy(&mut db_sketch, &mut output_file)?;

            // merge and update skm from db1 and the new just sketched sketch
            let concat_metadata = db2_metadata.merge_sketches(&db_metadata);
            concat_metadata
                .save_metadata(output)
                .unwrap_or_else(|_| panic!("Could not save metadata to {output}"));
            Ok(())
        }

        Commands::Delete {
            db,
            samples,
            output_file,
        } => {
            let ref_db = utils::strip_sketch_extension(db);

            log::info!("Reading input genomes");
            let path = Path::new(samples);
            let file = File::open(path)?;
            let reader = std::io::BufReader::new(file);

            // Read in genomes to
            let ids: Vec<String> = reader.lines().map_while(Result::ok).collect();

            log::info!("Reading input metadata");
            let mut sketches: MultiSketch = MultiSketch::load_metadata(ref_db)
                .unwrap_or_else(|_| panic!("Could not read sketch metadata from {ref_db}.skm"));

            // Remove samples from the .skd file first: this reads positions from
            // the original (pre-filter) name_map/sketch count, which
            // remove_metadata below would otherwise mutate out from under it.
            log::info!("Remove genomes and writing output");
            sketches.remove_genomes(ref_db, output_file, &ids)?;

            // write new .skm
            sketches.remove_metadata(output_file, &ids)?;

            log::info!("Finished writing filtered sketch data to {output_file}");

            Ok(())
        }

        Commands::Info {
            skm_file,
            sample_info,
        } => {
            if skm_file.ends_with(".ski") {
                let ski_file = &skm_file[0..skm_file.len() - 4];
                let index = Inverted::load(ski_file, None, false).unwrap_or_else(|err| {
                    println!("Read error: {err}");
                    panic!("Could not read inverted index from {ski_file}.ski")
                });
                if *sample_info {
                    log::info!("Printing sample info");
                    println!("{index}");
                } else {
                    log::info!("Printing inverted index info");
                    println!("{index:?}");
                }
            } else {
                let ref_db_name = if skm_file.ends_with(".skm") || skm_file.ends_with(".skd") {
                    &skm_file[0..skm_file.len() - 4]
                } else {
                    skm_file.as_str()
                };
                let sketches = MultiSketch::load_metadata(ref_db_name).unwrap_or_else(|_| {
                    panic!("Could not read sketch metadata from {ref_db_name}.skm")
                });
                if *sample_info {
                    log::info!("Printing sample info");
                    println!("{sketches}");
                } else {
                    log::info!("Printing database info");
                    println!("{sketches:?}");
                }
            }

            print_success = false; // Turn the final message off
            Ok(())
        }
    };
    let end = Instant::now();

    log::info!("Complete");
    if print_success && !args.quiet {
        eprintln!(
            "🧬🖋️ sketchlib done in {}s",
            end.duration_since(start).as_secs()
        );
    }
    result
}

// WASM implementation
#[cfg(target_arch = "wasm32")]
#[doc(hidden)]
pub fn main() {
    panic!("You've compiled sketchlib.rust for WebAssembly support, you cannot use it as a normal binary anymore!");
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = console)]
    fn log(s: &str);
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
/// Function that allows to propagate panic error messages when compiling to wasm, see https://github.com/rustwasm/console_error_panic_hook
pub fn init_panic_hook() {
    console_error_panic_hook::set_once();
}

#[cfg(target_arch = "wasm32")]
/// Logging wrapper function for the WebAssembly version
pub fn logw(text: &str, typ: Option<&str>) {
    if let Some(thetyp) = typ {
        log((String::from("sketchlib.rust::") + thetyp + "::" + text).as_str());
    } else {
        log(text);
    }
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
/// Struct to interact with JS when working with WebAssembly
pub struct SketchlibData {
    out_probs: Vec<(f64, usize)>,
    index: Inverted,
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
impl SketchlibData {
    /// Constructor of the SketchlibData struct
    pub fn new(skifile: web_sys::File) -> Self {
        let inverted_index =
            Inverted::load(&skifile, None, false).expect("Failed loading Sketchlib index");

        logw(
            format!("Read inverted index:\n{inverted_index:?}").as_str(),
            Some("info"),
        );

        Self {
            out_probs: Vec::new(),
            index: inverted_index,
        }
    }

    /// Query some files against an inverted index
    pub fn query(&mut self, file1: web_sys::File, file2: Option<web_sys::File>) {
        // TEMPORAL BEGIN
        let min_count = &DEFAULT_MINCOUNT;
        let min_qual = &DEFAULT_MINQUAL;
        let query_type = &InvertedQueryType::MatchCount;
        // TEMPORAL END

        // Get input files
        let (queries, _query_names) =
            self.index
                .sketch_queries((&file1, file2.as_ref()), *min_count, *min_qual, false);

        logw(
            format!("Running query in mode: {query_type}").as_str(),
            Some("info"),
        );

        // Query loop (parallelised)
        let dist = match query_type {
            InvertedQueryType::MatchCount => self
                .index
                .query_against_inverted_index(queries[0].as_slice()),
            InvertedQueryType::AllBins => self.index.all_shared_bins(queries[0].as_slice()),
            InvertedQueryType::AnyBins => self.index.any_shared_bins(queries[0].as_slice()),
        };

        let mut outvec: Vec<(f64, usize)> = Vec::with_capacity(dist.len());

        for (i, d) in dist.iter().enumerate() {
            outvec.push((
                (*d as f64) / ((2 * self.index.sketch_size()) as f64 - *d as f64),
                i,
            ));
        }

        outvec.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("NaN obtained!"));
        outvec.reverse();

        self.out_probs = outvec;
    }

    /// Mapping function.
    pub fn get_probs(&self, nouts: usize) -> String {
        if self.out_probs.is_empty() {
            panic!("No probabilities calculated!");
        }

        let mut results = json::JsonValue::new_array();

        logw(
            format!("Probabilities: {:?}", self.out_probs).as_str(),
            Some("info"),
        );

        results["probs"] = json::JsonValue::Array(
            self.out_probs
                .iter()
                .take(nouts)
                .map(|x| json::JsonValue::Number(x.0.into()))
                .collect(),
        );
        results["names"] = json::JsonValue::Array(
            self.out_probs
                .iter()
                .take(nouts)
                .map(|x| {
                    if let Some(labelsvec) = self.index.get_sample_labels() {
                        json::JsonValue::String(labelsvec[x.1].clone())
                    } else {
                        json::JsonValue::String("".to_string())
                    }
                })
                .collect(),
        );
        results["metadata"] = json::JsonValue::Array(
            self.out_probs
                .iter()
                .take(nouts)
                .map(|x| {
                    if let Some(metadatavec) = self.index.get_metadata() {
                        json::JsonValue::String(metadatavec[x.1].clone())
                    } else {
                        json::JsonValue::String("".to_string())
                    }
                })
                .collect(),
        );

        logw(results.dump().as_str(), Some("debug"));

        results.dump()
    }
}
