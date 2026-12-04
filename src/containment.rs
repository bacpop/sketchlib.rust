//! Native containment command orchestration and deterministic tabular output.
use std::fs::File;
use std::io::{BufReader, Write};

use anyhow::{bail, Result};

use crate::hashing::{nthash_iterator::NtHashIterator, RollHash};
use crate::inverted::Inverted;
use crate::io::{get_input_list, group_input_samples, set_ostream};
use crate::preprocessed::Preprocessed;
use crate::sketch::multisketch::MultiSketch;
use crate::utils::strip_sketch_extension;

fn select_k(available: &[usize], requested: Option<Vec<usize>>) -> Result<Vec<usize>> {
    let mut ks = requested.unwrap_or_else(|| available.to_vec());
    ks.sort_unstable();
    ks.dedup();
    for k in &ks {
        if !available.contains(k) {
            log::error!("K-mer size {k} not found in reference; available k values: {available:?}");
            bail!("Incompatible k-mer size {k}");
        }
    }
    Ok(ks)
}

/// Load a containment reference and compare direct or preprocessed named queries.
pub fn distance(
    reference: &str,
    files: &Option<Vec<String>>,
    rfile: &Option<String>,
    requested_k: Option<Vec<usize>>,
    min_qual: Option<u8>,
    output: &Option<String>,
) -> Result<()> {
    let prefix = strip_sketch_extension(reference);
    if reference.ends_with(".ski") {
        let index = Inverted::load(prefix, None, true)?;
        index.require_containment()?;
        let ks = select_k(&[index.kmer()], requested_k)?;
        let names: Vec<_> = index.sample_names().iter().map(String::as_str).collect();
        run_queries(
            files,
            rfile,
            min_qual,
            output,
            &names,
            &ks,
            &[index.containment_sizes().to_vec()],
            index.strand_policy(),
            |hashes, k| index.containment(hashes, k),
        )
    } else {
        let mut index = MultiSketch::load_metadata(prefix)?;
        index.require_containment()?;
        let ks = select_k(index.kmer_lengths(), requested_k)?;
        let rc = index.strand_policy()?;
        index.read_sketch_data(prefix);
        let names: Vec<_> = (0..index.number_samples_loaded())
            .map(|i| index.sketch_name(i))
            .collect();
        let sizes: Vec<_> = ks
            .iter()
            .map(|&k| index.containment_sizes(k))
            .collect::<Result<_>>()?;
        run_queries(
            files,
            rfile,
            min_qual,
            output,
            &names,
            &ks,
            &sizes,
            rc,
            |hashes, k| index.containment(hashes, k),
        )
    }
}

fn run_queries<F: FnMut(&mut NtHashIterator, usize) -> Result<Vec<u64>>>(
    files: &Option<Vec<String>>,
    rfile: &Option<String>,
    min_qual: Option<u8>,
    output: &Option<String>,
    references: &[&str],
    ks: &[usize],
    sizes: &[Vec<u64>],
    rc: bool,
    mut calculate: F,
) -> Result<()> {
    let preprocessed = files
        .as_ref()
        .is_some_and(|files| files.iter().any(|file| file.ends_with(".skp")));
    if preprocessed && (files.as_ref().unwrap().len() != 1 || min_qual.is_some()) {
        log::error!("Supply one .skp file without --min-qual; its qualities were filtered during preprocess");
        bail!("Incompatible preprocessed query arguments");
    }
    let mut writer = set_ostream(output);
    write!(writer, "query\treference")?;
    for k in ks {
        write!(
            writer,
            "\tintersection_k{k}\treference_size_k{k}\tcontainment_k{k}"
        )?;
    }
    writeln!(writer)?;

    let mut compare = |mut sample: Preprocessed| -> Result<()> {
        let name = std::mem::take(&mut sample.name);
        let mut hashes = sample.into_hashes(rc);
        let mut intersections = Vec::with_capacity(ks.len());
        for &k in ks {
            hashes.set_k(k)?;
            if !hashes.has_kmers() {
                log::warn!("Query {name} has no eligible k-mers at k={k}; reporting zero matches");
            }
            intersections.push(calculate(&mut hashes, k)?);
        }
        for (reference, reference_name) in references.iter().enumerate() {
            write!(writer, "{name}\t{reference_name}")?;
            for (counts, denominators) in intersections.iter().zip(sizes) {
                let count = counts[reference];
                let size = denominators[reference];
                let containment = if size == 0 {
                    0.0
                } else {
                    count as f64 / size as f64
                };
                write!(writer, "\t{count}\t{size}\t{containment}")?;
            }
            writeln!(writer)?;
        }
        Ok(())
    };
    if preprocessed {
        let file = File::open(&files.as_ref().unwrap()[0])?;
        let mut reader = BufReader::new(snap::read::FrameDecoder::new(BufReader::new(file)));
        while let Some(sample) = Preprocessed::read_next(&mut reader)? {
            compare(sample)?;
        }
    } else {
        let mut samples = get_input_list(rfile, files);
        if rfile.is_none() && samples.len() > 1 {
            samples = vec![(
                "query".to_owned(),
                samples.into_iter().flat_map(|sample| sample.1).collect(),
            )];
        }
        for sample in group_input_samples(samples) {
            compare(Preprocessed::from_input(
                &sample,
                min_qual.unwrap_or(crate::cli::DEFAULT_MINQUAL),
            )?)?;
        }
    }
    writer.flush()?;
    Ok(())
}
