//! The class to support .skm/.skd reading and writing, containing multiple [`Sketch`] objects
use anyhow::{bail, Error, Result};

use core::panic;
use std::fmt;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read};
use std::mem;
#[cfg(feature = "gpu")]
use std::sync::Arc;

#[cfg(feature = "gpu")]
use cuda_async::device_context::with_cuda_context;
#[cfg(feature = "gpu")]
use cuda_core::PinnedHostBuffer;

use hashbrown::{HashMap, HashSet};
use serde::{Deserialize, Serialize};

use crate::hashing::HashType;
use crate::sketch::sketch_datafile::{SketchArrayReader, SketchArrayWriter};
use crate::sketch::{aligned_sketch_vec, aligned_sketch_vec_with_capacity, num_bins};
use crate::sketch::{Sketch, SketchVec};

use super::sketch_datafile::append_batch;

/// Minimum supported .skd/.skm format version. The on-disk `MultiSketch` layout
/// changed as of v0.4, so files written by older versions cannot be loaded.
pub const MIN_SKETCH_VERSION: (u64, u64, u64) = (0, 4, 0);

/// Final host allocation, selected before reading sketch data.
#[derive(Debug)]
enum SketchStorage {
    Cpu(SketchVec),
    #[cfg(feature = "gpu")]
    Pinned(Arc<PinnedHostBuffer<u64>>),
}

// Serde uses this for MultiSketch's skipped sketch_bins field when loading
// metadata. Reading sketch data later replaces it with CPU or pinned storage.
impl Default for SketchStorage {
    fn default() -> Self {
        Self::Cpu(aligned_sketch_vec())
    }
}

impl SketchStorage {
    fn as_slice(&self) -> &[u64] {
        match self {
            Self::Cpu(words) => words,
            #[cfg(feature = "gpu")]
            Self::Pinned(words) => words,
        }
    }
}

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
    #[serde(skip)]
    sketch_bins: SketchStorage,
    bin_stride: usize,
    kmer_stride: usize,
    sample_stride: usize,
    #[serde(default)]
    sketch_version: String,
    hash_type: HashType,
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
    ) -> Self {
        let mut name_map = HashMap::with_capacity(sketches.len());
        for sketch in sketches.iter() {
            name_map.insert(sketch.name().to_string(), sketch.get_index());
        }

        debug_assert!(sketch_size.is_multiple_of(u64::BITS as u64));
        let (sketchsize64, _signs_size, usigs_size) = num_bins(sketch_size);
        let kmer_stride = usigs_size as usize;
        Self {
            sketch_size,
            sketchsize64,
            kmer_lengths: kmer_lengths.to_vec(),
            sketch_metadata: mem::take(sketches),
            name_map,
            block_reindex: None,
            sketch_bins: SketchStorage::default(),
            bin_stride: 1,
            kmer_stride,
            sample_stride: kmer_stride * kmer_lengths.len(),
            sketch_version: env!("CARGO_PKG_VERSION").to_string(),
            hash_type,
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
        let (sketchsize64, _signs_size, usigs_size) = num_bins(sketch_size);
        let kmer_stride = usigs_size as usize;

        let mut sketch_bins = aligned_sketch_vec_with_capacity(sketches.len() * kmer_stride);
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
            sketch_bins: SketchStorage::Cpu(sketch_bins),
            bin_stride: 1,
            kmer_stride,
            sample_stride: kmer_stride * kmer_lengths.len(),
            sketch_version: env!("CARGO_PKG_VERSION").to_string(),
            hash_type,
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
        Self::load_metadata_from_reader(BufReader::new(File::open(&filename)?), &filename)
    }

    /// Loads the metadata (.skm) from any reader, such as an open file or the file's bytes
    /// (`&[u8]` is a reader). `source` names it in the legacy-format warning.
    pub fn load_metadata_from_reader(skm: impl Read, source: &str) -> Result<Self, Error> {
        let decompress_reader = snap::read::FrameDecoder::new(skm);
        let mut skm_obj: Self = ciborium::de::from_reader(decompress_reader)?;

        if skm_obj.is_legacy_format() {
            let found_version = if skm_obj.sketch_version.is_empty() {
                "<unknown>"
            } else {
                &skm_obj.sketch_version
            };
            log::warn!(
                "Sketch file {source} was created with sketchlib v{found_version}, older than v{}.{}.{} — legacy mode in use, resketching advised.",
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

    /// Loads a paired `.skm`/`.skd` database from bytes.
    pub fn load_bytes(metadata: &[u8], data: &[u8]) -> Result<Self, Error> {
        let mut sketches = Self::load_metadata_from_reader(metadata, "(.skm bytes)")?;
        sketches.read_sketch_data_bytes(data)?;
        Ok(sketches)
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
        self.sketch_bins = SketchStorage::Cpu(
            sketch_reader.read_all_from_skd(self.sample_stride * self.sketch_metadata.len()),
        );
        self.block_reindex = None;
    }

    /// Reads all sketch bins from an already materialised `.skd` file.
    pub fn read_sketch_data_bytes(&mut self, bytes: &[u8]) -> Result<(), Error> {
        if !bytes.len().is_multiple_of(std::mem::size_of::<u64>()) {
            bail!("sketch data length is not a multiple of eight bytes");
        }
        let expected = self
            .sample_stride
            .checked_mul(self.sketch_metadata.len())
            .ok_or_else(|| anyhow::anyhow!("sketch data size overflows memory limits"))?;
        // The length check above leaves no remainder.
        let (chunks, _) = bytes.as_chunks::<8>();
        let mut values = aligned_sketch_vec_with_capacity(chunks.len());
        for chunk in chunks {
            values.push(u64::from_le_bytes(*chunk));
        }
        if values.len() != expected {
            bail!(
                "sketch data contains {} bins but metadata requires {}",
                values.len(),
                expected
            );
        }
        self.sketch_bins = SketchStorage::Cpu(values);
        Ok(())
    }

    /// Read a subset of the bins from an .skd file, in a memory efficient manner
    pub fn read_sketch_data_block(&mut self, file_prefix: &str, names: &[String]) {
        let (block_reindex, read_indices) = self
            .subset_indices(names)
            .expect("Could not resolve selected sketch names");

        let filename = format!("{file_prefix}.skd");
        let sketch_reader = SketchArrayReader::open(
            &filename,
            true,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        );
        self.sketch_bins = SketchStorage::Cpu(
            sketch_reader.read_batch_from_skd(&read_indices, self.sample_stride),
        );
        self.block_reindex = Some(block_reindex);
    }

    fn subset_indices(&self, names: &[String]) -> Result<(Vec<usize>, Vec<usize>)> {
        // Find the given names in the sketch metadata
        let mut block_reindex = Vec::with_capacity(names.len());
        let mut read_indices = Vec::with_capacity(names.len());
        for name in names {
            if let Some(sketch_idx) = self.name_map.get(name) {
                read_indices.push(self.sketch_metadata[*sketch_idx].get_index());
                block_reindex.push(*sketch_idx);
            } else {
                bail!("Could not find requested sample {name} in sketch metadata");
            }
        }
        Ok((block_reindex, read_indices))
    }

    /// Get the bins for a given sketch index at a given k-mer index
    pub fn get_sketch_slice(&self, sketch_idx: usize, k_idx: usize) -> &[u64] {
        debug_assert!(sketch_idx < self.sketch_metadata.len());
        let s1_offset = sketch_idx * self.sample_stride + k_idx * self.kmer_stride;
        let s1_slice = &self.sketch_bins.as_slice()[s1_offset..(s1_offset + self.kmer_stride)];
        log::trace!("s1_start:{s1_offset} s1_end:{}", s1_offset + s1_slice.len(),);
        s1_slice
    }

    /// Borrow the packed bins in sample order, then k-mer length order.
    /// After a subset read, sample order is the order requested by the caller.
    pub fn get_sketch_all(&self) -> &[u64] {
        self.sketch_bins.as_slice()
    }

    /// Checks for query compatibility with another [`MultiSketch`] object
    pub fn is_compatible_with(&self, sketch2: &Self) -> bool {
        self.kmer_lengths() == sketch2.kmer_lengths()
            && self.sketch_size == sketch2.sketch_size
            && self.get_hash_type() == sketch2.get_hash_type()
            && self.is_legacy_format() == sketch2.is_legacy_format()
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
        for sketch in sketch2.sketch_metadata.iter() {
            if self.name_map.contains_key(sketch.name()) {
                panic!(
                    "{} appears in both databases. Cannot merge sketches.",
                    sketch.name()
                );
            } else {
                let mut temp_sketch: Sketch = sketch.clone();
                let new_index = temp_sketch.get_index() + offset;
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

    /// Get the (bin, kmer, sample) strides
    pub fn get_strides(&self) -> (usize, usize, usize) {
        (self.bin_stride, self.kmer_stride, self.sample_stride)
    }
}

#[cfg(feature = "gpu")]
impl MultiSketch {
    /// Read all sketch data directly into pinned memory for GPU distances.
    /// Provide the device ID for a visible CUDA GPU and a prefix without the .skd suffix.
    /// On success, the loaded samples are in file order.
    ///
    /// # Errors
    ///
    /// Returns an error if CUDA allocation fails or the file is unreadable or
    /// has the wrong size.
    pub fn read_sketch_data_pinned(&mut self, file_prefix: &str, device_id: usize) -> Result<()> {
        let mut words = with_cuda_context(device_id, |ctx| {
            PinnedHostBuffer::zeroed(ctx, self.sample_stride * self.sketch_metadata.len())
        })??;
        let mut reader = SketchArrayReader::try_open(
            &format!("{file_prefix}.skd"),
            false,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        )?;
        reader.read_all_into(&mut words)?;
        self.sketch_bins = SketchStorage::Pinned(Arc::new(words));
        self.block_reindex = None;
        Ok(())
    }

    /// Read selected sketches directly into pinned memory, preserving name order.
    /// Provide the device ID for a visible CUDA GPU and a prefix without the
    /// .skd suffix.
    ///
    /// # Errors
    ///
    /// Returns an error for unknown names, CUDA allocation failures or
    /// unreadable sketch data.
    pub fn read_sketch_data_block_pinned(
        &mut self,
        file_prefix: &str,
        names: &[String],
        device_id: usize,
    ) -> Result<()> {
        let (block_reindex, read_indices) = self.subset_indices(names)?;
        let mut words = with_cuda_context(device_id, |ctx| {
            PinnedHostBuffer::zeroed(ctx, self.sample_stride * read_indices.len())
        })??;

        let filename = format!("{file_prefix}.skd");
        let sketch_reader = SketchArrayReader::try_open(
            &filename,
            true,
            self.bin_stride,
            self.kmer_stride,
            self.sample_stride,
        )?;
        sketch_reader.read_batch_into(&read_indices, self.sample_stride, &mut words)?;
        self.sketch_bins = SketchStorage::Pinned(Arc::new(words));
        self.block_reindex = Some(block_reindex);
        Ok(())
    }

    /// Borrow the shared pinned allocation so pending transfers can retain it
    pub(crate) fn pinned_sketches(&self) -> Option<&Arc<PinnedHostBuffer<u64>>> {
        match &self.sketch_bins {
            SketchStorage::Pinned(words) => Some(words),
            SketchStorage::Cpu(_) => None,
        }
    }
}

impl fmt::Debug for MultiSketch {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "sketch_version={}\nsequence_type={:?}\nsketch_size={}\nn_samples={}\nkmers={:?}\ninverted=false",
            self.sketch_version,
            self.hash_type,
            self.sketch_size,
            self.sketch_metadata.len(),
            self.kmer_lengths,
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

        if self.sketch_bins.as_slice() != other.sketch_bins.as_slice() {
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
