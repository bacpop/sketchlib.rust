//! The class to support .skm/.skd reading and writing, containing multiple [`Sketch`] objects
use anyhow::{bail, Error, Result};

use core::panic;
use std::fmt;
use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::mem;

use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::hashing::HashType;
use crate::sketch::sketch_datafile::{SketchArrayReader, SketchArrayWriter};
use crate::sketch::{aligned_sketch_vec, aligned_sketch_vec_with_capacity, num_bins};
use crate::sketch::{Sketch, SketchVec, BIN_BITS, CONTAINMENT_BITS, LEGACY_BIN_BITS};

use super::sketch_datafile::append_batch;

/// Minimum supported .skd/.skm format version. The on-disk `MultiSketch` layout
/// changed as of v0.4, so files written by older versions cannot be loaded.
pub const MIN_SKETCH_VERSION: (u64, u64, u64) = (0, 4, 0);

/// Parses a `major.minor.patch` version string, returning `None` if it is
/// missing or malformed (which covers files predating the `sketch_version` field).
pub fn parse_version(version: &str) -> Option<(u64, u64, u64)> {
    let mut parts = version.split('.').map(str::parse::<u64>);
    Some((
        parts.next()?.ok()?,
        parts.next()?.ok()?,
        parts.next()?.ok()?,
    ))
}

/// A set of sketch files, with underlying storage as .skd/.skm
#[derive(Serialize, Deserialize)]
pub struct MultiSketch {
    /// Number of sketch bins (a multiple of 64)
    pub sketch_size: u64,
    /// Sketch size divided by 64
    #[serde(default)]
    pub sketchsize64: u64,
    kmer_lengths: Vec<usize>,
    sketch_metadata: Vec<Sketch>,
    name_map: HashMap<String, usize>,
    #[serde(skip)]
    // NB: another way to do this is with the ouroboros crate, which allows this to reference self
    // But this requires manual impl for ser and deser, and does the same indirection as an index anyway so not worth it
    block_reindex: Option<Vec<usize>>,
    #[serde(skip, default = "aligned_sketch_vec")]
    sketch_bins: SketchVec,
    bin_stride: usize,
    kmer_stride: usize,
    sample_stride: usize,
    #[serde(default)]
    sketch_version: String,
    hash_type: HashType,
    #[serde(default = "super::default_bin_bits")]
    bin_bits: usize,
}

impl MultiSketch {
    /// Create a new container for a `Vec<Sketch>`, emptying the Vec.
    ///
    /// Does not actually save the data
    pub fn new(
        sketches: &mut Vec<Sketch>,
        sketch_size: u64,
        kmer_lengths: &[usize],
        hash_type: HashType,
        containment: bool,
    ) -> Self {
        let mut name_map = HashMap::with_capacity(sketches.len());
        for sketch in sketches.iter() {
            name_map.insert(sketch.name().to_string(), sketch.get_index());
        }

        debug_assert!(sketch_size.is_multiple_of(u64::BITS as u64));
        let (sketchsize64, _, _) = num_bins(sketch_size);
        let bin_bits = if containment {
            CONTAINMENT_BITS
        } else {
            BIN_BITS
        };
        let kmer_stride = sketchsize64 as usize * bin_bits;
        Self {
            sketch_size,
            sketchsize64,
            kmer_lengths: kmer_lengths.to_vec(),
            sketch_metadata: mem::take(sketches),
            name_map,
            block_reindex: None,
            sketch_bins: aligned_sketch_vec(),
            bin_stride: 1,
            kmer_stride,
            sample_stride: kmer_stride * kmer_lengths.len(),
            sketch_version: env!("CARGO_PKG_VERSION").to_string(),
            hash_type,
            bin_bits,
        }
    }

    /// Create a new container for a `Vec<Sketch>`, emptying the Vec.
    ///
    /// Saves the data
    pub fn from_sketches(
        sketches: &mut Vec<Sketch>,
        sketch_size: u64,
        kmer_lengths: &[usize],
        hash_type: HashType,
    ) -> Self {
        for (idx, sketch) in sketches.iter_mut().enumerate() {
            sketch.set_index(idx);
        }

        let mut name_map = HashMap::with_capacity(sketches.len());
        for sketch in sketches.iter() {
            name_map.insert(sketch.name().to_string(), sketch.get_index());
        }

        debug_assert!(sketch_size.is_multiple_of(u64::BITS as u64));
        let (sketchsize64, _signs_size, _usigs_size) = num_bins(sketch_size);
        let bin_bits = if sketches
            .first()
            .is_some_and(|sketch| !sketch.occupied_bins.is_empty())
        {
            CONTAINMENT_BITS
        } else {
            BIN_BITS
        };
        let kmer_stride = sketchsize64 as usize * bin_bits;

        let mut sketch_bins =
            aligned_sketch_vec_with_capacity(sketches.len() * kmer_stride * kmer_lengths.len());
        for sketch in sketches.iter_mut() {
            sketch_bins.extend_from_slice(&sketch.get_usigs());
        }

        Self {
            sketch_size,
            sketchsize64,
            kmer_lengths: kmer_lengths.to_vec(),
            sketch_metadata: std::mem::take(sketches),
            name_map,
            block_reindex: None,
            sketch_bins,
            bin_stride: 1,
            kmer_stride,
            sample_stride: kmer_stride * kmer_lengths.len(),
            sketch_version: env!("CARGO_PKG_VERSION").to_string(),
            hash_type,
            bin_bits,
        }
    }

    /// Saves the metadata (.skm)
    pub fn save_metadata(&self, file_prefix: &str) -> Result<(), Error> {
        let filename = format!("{file_prefix}.skm");
        log::info!("Saving sketch metadata to {filename}");
        let serial_file = BufWriter::new(File::create(filename)?);
        let mut compress_writer = snap::write::FrameEncoder::new(serial_file);
        ciborium::ser::into_writer(self, &mut compress_writer)?;
        Ok(())
    }

    /// Loads the metadata (.skm)
    pub fn load_metadata(file_prefix: &str) -> Result<Self, Error> {
        let filename = format!("{file_prefix}.skm");
        log::info!("Loading sketch metadata from {filename}");
        let skm_file = BufReader::new(File::open(&filename)?);
        let decompress_reader = snap::read::FrameDecoder::new(skm_file);
        let mut skm_obj: Self = ciborium::de::from_reader(decompress_reader)?;

        if skm_obj.is_legacy_format() {
            let found_version = if skm_obj.sketch_version.is_empty() {
                "<unknown>"
            } else {
                &skm_obj.sketch_version
            };
            log::warn!(
                "Sketch file {filename} was created with sketchlib v{found_version}, older than v{}.{}.{} — legacy mode in use, resketching advised.",
                MIN_SKETCH_VERSION.0,
                MIN_SKETCH_VERSION.1,
                MIN_SKETCH_VERSION.2
            );
        }

        // For backwards compatibility (field added in v0.2.0)
        if skm_obj.sketchsize64 == 0 {
            skm_obj.sketchsize64 = skm_obj.sketch_size;
            skm_obj.sketch_size *= 64;
        }

        Ok(skm_obj)
    }

    /// Loads both metadata (.skm) and sketch data (.skd)
    pub fn load(file_prefix: &str) -> Result<Self, Error> {
        let mut multisketch = Self::load_metadata(file_prefix)?;
        multisketch.read_sketch_data(file_prefix);
        Ok(multisketch)
    }

    /// Number of samples loaded from the .skm/.skd
    pub fn number_samples_loaded(&self) -> usize {
        match &self.block_reindex {
            Some(block_map) => block_map.len(),
            None => self.sketch_metadata.len(),
        }
    }

    /// Find the index of the given k-mer
    ///
    /// Returns `None` if not in the sketches
    pub fn get_k_idx(&self, k: usize) -> Option<usize> {
        self.kmer_lengths
            .iter()
            .enumerate()
            .find_map(|(idx, val)| if *val == k { Some(idx) } else { None })
    }

    /// List of k-mer lengths sketched at
    pub fn kmer_lengths(&self) -> &[usize] {
        &self.kmer_lengths
    }

    /// Type of sequence sketched
    pub fn get_hash_type(&self) -> &HashType {
        &self.hash_type
    }

    /// Returns `true` if this database predates [`MIN_SKETCH_VERSION`] (i.e.
    /// was written with the legacy 14-bit, `SIGN_MOD`-based binning scheme
    /// used before v0.4). Legacy databases can still have distances
    /// calculated — `distances::self_dists_*`/`distances::cross_dists_*`
    /// dispatch to the legacy-width Jaccard math automatically based on this
    /// flag — but cannot be freshly created, and cannot be compared (query
    /// mode) or merged against a new-format database.
    pub fn is_legacy_format(&self) -> bool {
        parse_version(&self.sketch_version).is_none_or(|version| version < MIN_SKETCH_VERSION)
    }

    /// Number of retained hash bits, including the historical legacy width.
    pub fn bin_bits(&self) -> usize {
        if self.is_legacy_format() {
            LEGACY_BIN_BITS
        } else {
            self.bin_bits
        }
    }

    /// Whether these are non-densified containment references.
    pub fn is_containment(&self) -> bool {
        self.bin_bits == CONTAINMENT_BITS
    }

    /// Reject a containment reference in an ordinary comparison command.
    pub fn reject_containment(&self) -> Result<()> {
        super::check_containment_mode(self.is_containment(), false)
    }

    /// Require current-generation containment references.
    pub fn require_containment(&self) -> Result<()> {
        super::check_containment_mode(self.is_containment() && !self.is_legacy_format(), true)?;
        anyhow::ensure!(
            self.hash_type == HashType::DNA,
            "Containment supports DNA only"
        );
        Ok(())
    }

    /// Shared strand policy for a containment reference collection.
    pub fn strand_policy(&self) -> Result<bool> {
        let rc = self.sketch_metadata.first().is_none_or(|sketch| sketch.rc);
        anyhow::ensure!(
            self.sketch_metadata.iter().all(|sketch| sketch.rc == rc),
            "Containment reference samples have inconsistent strand settings"
        );
        Ok(rc)
    }

    fn occupancy(&self, sample: usize, k_idx: usize) -> &[u64] {
        let sample = self
            .block_reindex
            .as_ref()
            .map_or(sample, |map| map[sample]);
        let start = k_idx * self.sketchsize64 as usize;
        &self.sketch_metadata[sample].occupied_bins[start..start + self.sketchsize64 as usize]
    }

    /// Occupied-reference-bin denominators for a requested k.
    pub fn containment_sizes(&self, k: usize) -> Result<Vec<u64>> {
        self.require_containment()?;
        let k_idx = self
            .get_k_idx(k)
            .ok_or_else(|| anyhow::anyhow!("K-mer size {k} not found in file"))?;
        Ok((0..self.number_samples_loaded())
            .map(|sample| {
                self.occupancy(sample, k_idx)
                    .iter()
                    .map(|word| word.count_ones() as u64)
                    .sum()
            })
            .collect())
    }

    /// Stream initialized query hashes, matching each occupied bin at most once.
    /// Small reused batches amortize Rayon scheduling across reference samples.
    pub fn containment<I: Iterator<Item = u64>>(
        &self,
        mut hashes: I,
        k: usize,
    ) -> Result<Vec<u64>> {
        self.require_containment()?;
        let k_idx = self
            .get_k_idx(k)
            .ok_or_else(|| anyhow::anyhow!("K-mer size {k} not found in file"))?;
        let n = self.number_samples_loaded();
        let words = self.sketchsize64 as usize;
        if n == 0 || words == 0 {
            return Ok(vec![0; n]);
        }
        let mut matched = vec![0_u64; n * words];
        let mut batch = Vec::with_capacity(4096);
        loop {
            batch.clear();
            batch.extend(
                hashes
                    .by_ref()
                    .take(4096)
                    .map(|hash| (Sketch::bin_index(hash, self.sketch_size), hash as u32)),
            );
            if batch.is_empty() {
                break;
            }
            matched
                .par_chunks_mut(words)
                .enumerate()
                .for_each(|(sample, matches)| {
                    let bins = self.get_sketch_slice(sample, k_idx);
                    let occupied = self.occupancy(sample, k_idx);
                    for &(bin, fingerprint) in &batch {
                        let word = bin / 64;
                        let mask = 1_u64 << (bin % 64);
                        if (matches[word] | !occupied[word]) & mask != 0 {
                            continue;
                        }
                        let planes = &bins[word * CONTAINMENT_BITS..(word + 1) * CONTAINMENT_BITS];
                        // Fail fast on differing bits; no reconstructed reference copy.
                        if planes.iter().enumerate().all(|(bit, plane)| {
                            ((plane >> (bin % 64)) & 1) as u32 == (fingerprint >> bit) & 1
                        }) {
                            matches[word] |= mask;
                        }
                    }
                });
        }
        Ok(matched
            .par_chunks(words)
            .map(|sample| sample.iter().map(|word| word.count_ones() as u64).sum())
            .collect())
    }

    /// The stored metadata for each loaded sketch
    pub fn sketch_metadata(&self) -> &[Sketch] {
        &self.sketch_metadata
    }

    /// Returns the name of the sample at the given index.
    pub fn get_sample_name(&self, index: usize) -> &str {
        self.sketch_metadata[index].name()
    }

    /// Name of the sequence at the given index
    pub fn sketch_name(&self, index: usize) -> &str {
        match &self.block_reindex {
            Some(block_map) => self.sketch_metadata[block_map[index]].name(),
            None => self.sketch_metadata[index].name(),
        }
    }

    /// Get the logical index of a sample by name, if it exists
    /// Returns the index that should be used with completeness vectors (0..number_samples_loaded)
    pub fn get_sample_index(&self, name: &str) -> Option<usize> {
        match &self.block_reindex {
            Some(block_map) => {
                // When subsampled
                for (logical_idx, &metadata_idx) in block_map.iter().enumerate() {
                    if self.sketch_metadata[metadata_idx].name() == name {
                        return Some(logical_idx);
                    }
                }
                None
            }
            None => {
                // When not subsampled, use the name_map directly
                self.name_map.get(name).copied()
            }
        }
    }

    /// Read all the sketch bins from an .skd file
    pub fn read_sketch_data(&mut self, file_prefix: &str) {
        let filename = format!("{file_prefix}.skd");
        log::debug!(
            "bin_stride:{} kmer_stride:{} sample_stride:{}",
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride
        );
        let mut sketch_reader = SketchArrayReader::open(
            &filename,
            false,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        );
        self.sketch_bins =
            sketch_reader.read_all_from_skd(self.sample_stride * self.sketch_metadata.len());
    }

    /// Read a subset of the bins from an .skd file, in a memory efficient manner
    pub fn read_sketch_data_block(&mut self, file_prefix: &str, names: &[String]) {
        // Find the given names in the sketch metadata
        let mut block_reindex = Vec::with_capacity(names.len());
        let mut read_indices = Vec::with_capacity(names.len());
        for name in names {
            if let Some(sketch_idx) = self.name_map.get(name) {
                read_indices.push(self.sketch_metadata[*sketch_idx].get_index());
                block_reindex.push(*sketch_idx);
            } else {
                panic!("Could not find requested sample {name} in sketch metadata");
            }
        }
        self.block_reindex = Some(block_reindex);

        let filename = format!("{file_prefix}.skd");
        let sketch_reader = SketchArrayReader::open(
            &filename,
            true,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        );
        self.sketch_bins = sketch_reader.read_batch_from_skd(&read_indices, self.sample_stride);
    }

    /// Get the bins for a given sketch index at a given k-mer index
    pub fn get_sketch_slice(&self, sketch_idx: usize, k_idx: usize) -> &[u64] {
        debug_assert!(sketch_idx < self.sketch_metadata.len());
        let s1_offset = sketch_idx * self.sample_stride + k_idx * self.kmer_stride;
        let s1_slice = &self.sketch_bins[s1_offset..(s1_offset + self.kmer_stride)];
        log::trace!("s1_start:{s1_offset} s1_end:{}", s1_offset + s1_slice.len(),);
        s1_slice
    }

    /// Checks for query compatibility with another [`MultiSketch`] object
    pub fn is_compatible_with(&self, sketch2: &Self) -> bool {
        self.kmer_lengths() == sketch2.kmer_lengths()
            && self.sketch_size == sketch2.sketch_size
            && self.get_hash_type() == sketch2.get_hash_type()
            && self.is_legacy_format() == sketch2.is_legacy_format()
            && self.bin_bits() == sketch2.bin_bits()
            && (!self.is_containment() || self.strand_policy().ok() == sketch2.strand_policy().ok())
    }

    /// Checks for append compatibility with another [`MultiSketch`] object
    pub fn append_compatibility(&self, name_vec: &[(String, Vec<String>)]) -> bool {
        let mut compatibility = true;
        let mut duplicate_list = Vec::new();
        for (id, _) in name_vec.iter() {
            if self.name_map.contains_key(id) {
                duplicate_list.push(id);
                compatibility = false;
            }
        }

        if !duplicate_list.is_empty() {
            println!("Duplicates found: {duplicate_list:?}");
        }

        compatibility
    }

    /// Merge these sketches with a second set
    pub fn merge_sketches(&mut self, sketch2: &Self) -> &mut Self {
        // First metadata
        let offset = self.sketch_metadata.len();
        for (idx, sketch) in sketch2.sketch_metadata.iter().enumerate() {
            if self.name_map.contains_key(sketch.name()) {
                panic!(
                    "{} appears in both databases. Cannot merge sketches.",
                    sketch.name()
                );
            } else {
                let mut temp_sketch: Sketch = sketch.clone();
                let new_index = idx + offset;
                temp_sketch.set_index(new_index);
                self.name_map
                    .insert(temp_sketch.name().to_string(), new_index);
                self.sketch_metadata.push(temp_sketch);
            }
        }

        self
    }

    /// Delete samples from the .skm, writing to a new file
    pub fn remove_metadata(
        &mut self,
        output_file_name: &str,
        genome_ids_to_remove: &[String],
    ) -> anyhow::Result<()> {
        let mut new_sketch_metadata: Vec<Sketch> =
            Vec::with_capacity(self.sketch_metadata.len() - genome_ids_to_remove.len());
        let mut removed_samples = Vec::new();

        for sketch in &self.sketch_metadata {
            if !genome_ids_to_remove.contains(&(*sketch.name()).to_string()) {
                new_sketch_metadata.push(sketch.clone());
            } else {
                removed_samples.push(sketch.name());
            }
        }

        {
            let set1: HashSet<&str> = removed_samples.iter().map(AsRef::as_ref).collect();
            let set2: HashSet<&str> = genome_ids_to_remove.iter().map(AsRef::as_ref).collect();
            let missing: Vec<&&str> = set2.difference(&set1).collect();
            if !missing.is_empty() {
                bail!(
                    "The following samples have not been found in the database: {:?}",
                    missing
                );
            }
        }

        // Re-index retained samples to their new (compacted) position and
        // rebuild name_map to match. `remove_genomes` filters the .skd in the
        // same original relative order (using the pre-mutation name_map/count,
        // by design called before this), so position `idx` here also matches
        // the newly written .skd record `idx` it produces.
        let mut new_name_map = HashMap::with_capacity(new_sketch_metadata.len());
        for (idx, sketch) in new_sketch_metadata.iter_mut().enumerate() {
            sketch.set_index(idx);
            new_name_map.insert(sketch.name().to_string(), idx);
        }

        self.sketch_metadata = new_sketch_metadata;
        self.name_map = new_name_map;
        self.save_metadata(output_file_name)?;
        Ok(())
    }

    /// Delete samples from the .skd, writing to a new file
    pub fn remove_genomes(
        &mut self,
        input_prefix: &str,
        output_file: &str,
        genome_ids_to_remove: &[String],
    ) -> anyhow::Result<()> {
        let mut positions_to_remove = Vec::new();
        let mut missing_ids = Vec::new();

        for id in genome_ids_to_remove {
            if let Some(&position) = self.name_map.get(id) {
                positions_to_remove.push(position);
            } else {
                missing_ids.push(id);
            }
        }

        if !missing_ids.is_empty() {
            bail!("The following genome IDs were not found: {:?}", missing_ids);
        }

        // Create a list of indices to keep
        let indices_to_keep: Vec<usize> = (0..self.sketch_metadata.len())
            .filter(|&idx| !positions_to_remove.contains(&idx))
            .collect();

        let input_filename = format!("{input_prefix}.skd");
        let sketch_reader = SketchArrayReader::open(
            &input_filename,
            true,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        );
        let output_filename = format!("{output_file}.skd");
        let mut sketch_writer = SketchArrayWriter::new(
            &output_filename,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        );

        append_batch(&sketch_reader, &mut sketch_writer, &indices_to_keep)
    }
}

impl fmt::Debug for MultiSketch {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "sketch_version={}\nsequence_type={:?}\nsketch_size={}\nn_samples={}\nkmers={:?}\nbin_bits={}\ncontainment={}\ninverted=false",
            self.sketch_version,
            self.hash_type,
            self.sketch_size,
            self.sketch_metadata.len(),
            self.kmer_lengths,
            self.bin_bits(),
            self.is_containment(),
        )
    }
}

impl fmt::Display for MultiSketch {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        writeln!(f, "Name\tSequence length\tBase frequencies\tMissing/ambig bases\tFrom reads\tSingle strand\tDensified")?;
        for sketch in &self.sketch_metadata {
            write!(f, "{sketch}")?;
        }
        Ok(())
    }
}

// This is only used in the tests
// Ignores name_map and version
impl PartialEq for MultiSketch {
    fn eq(&self, other: &Self) -> bool {
        let mut metadata_match = true;
        if self.sketch_metadata.len() != other.sketch_metadata.len() {
            metadata_match = false;
            eprintln!(
                "Sketch metadata lengths is mismatching. Self: {}, Other: {}",
                self.sketch_metadata.len(),
                other.sketch_metadata.len()
            );
        }
        for (self_sketch, other_sketch) in self
            .sketch_metadata
            .iter()
            .zip(other.sketch_metadata.iter())
        {
            if self_sketch != other_sketch {
                metadata_match = false;
                eprintln!("Sketches mismatching. Self: {self_sketch}, Other: {other_sketch}");
                break;
            }
        }
        if self.sketch_size != other.sketch_size {
            metadata_match = false;
            eprintln!(
                "Sketch sizes are mismatching. Self: {}, Other: {}",
                self.sketch_size, other.sketch_size
            );
        }

        if self.kmer_lengths != other.kmer_lengths {
            metadata_match = false;
            eprintln!(
                "Kmer lengths are mismatching. Self: {:?}, Other: {:?}",
                self.kmer_lengths, other.kmer_lengths
            );
        }

        if self.sketch_bins != other.sketch_bins {
            metadata_match = false;
            eprintln!(
                "Sketch bins are mismatching. Self: {:?}, Other: {:?}",
                self.sketch_bins, other.sketch_bins
            );
        }

        if self.bin_stride != other.bin_stride {
            metadata_match = false;
            eprintln!(
                "Bin strides are mismatching. Self: {}, Other: {}",
                self.bin_stride, other.bin_stride
            );
        }

        if self.kmer_stride != other.kmer_stride {
            metadata_match = false;
            eprintln!(
                "Kmer strides are mismatching. Self: {}, Other: {}",
                self.kmer_stride, other.kmer_stride
            );
        }

        if self.sample_stride != other.sample_stride {
            metadata_match = false;
            eprintln!(
                "Sample strides are mismatching. Self: {}, Other: {}",
                self.sample_stride, other.sample_stride
            );
        }

        if self.sketch_version != other.sketch_version {
            // NB: Doesn't cause failure
            // metadata_match = false;
            log::warn!(
                "Sketch versions are mismatching. Self: {:?}, Other: {:?}",
                self.sketch_version,
                other.sketch_version
            );
        }

        if self.hash_type != other.hash_type {
            metadata_match = false;
            eprintln!(
                "Hash types are mismatching. Self: {:?}, Other: {:?}",
                self.hash_type, other.hash_type
            );
        }
        metadata_match
    }
}

#[cfg(test)]
mod containment_tests {
    use super::*;

    #[test]
    fn maximum_fingerprint_is_distinct_from_empty_bins() {
        let hash = 0x1234_ffff_ffff_u64;
        let mut signs = [u64::MAX; 64];
        signs[0] = hash;
        let mut bins = crate::sketch::aligned_sketch_vec_filled(CONTAINMENT_BITS, 0);
        Sketch::fill_usigs::<CONTAINMENT_BITS>(&mut bins, &signs);
        let sketch = Sketch {
            usigs: bins,
            occupied_bins: vec![1],
            ..Sketch::default()
        };
        let mut index = MultiSketch::from_sketches(&mut vec![sketch], 64, &[3], HashType::DNA);
        let empty_bin_hash = (63_u64 << 58) | u32::MAX as u64;
        assert_eq!(index.containment_sizes(3).unwrap(), vec![1]);
        assert_eq!(
            index
                .containment([hash, hash, empty_bin_hash].into_iter(), 3)
                .unwrap(),
            vec![1]
        );
        index.sketch_metadata[0].occupied_bins[0] = 0;
        assert_eq!(index.containment_sizes(3).unwrap(), vec![0]);
        assert_eq!(index.containment([hash].into_iter(), 3).unwrap(), vec![0]);
    }
}
