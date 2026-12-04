//! Sequential, k-independent packed query samples stored in `.skp` files.
use std::io::{BufRead, Write};
#[cfg(not(target_arch = "wasm32"))]
use std::{fs::File, io::BufWriter};

use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};

use crate::hashing::nthash_iterator::NtHashIterator;

/// One named, quality-filtered sample in a Snappy-framed CBOR record stream.
/// Rolling hash state is excluded from serialization by `NtHashIterator`.
#[derive(Debug, Serialize, Deserialize)]
pub struct Preprocessed {
    /// Query sample identifier.
    pub name: String,
    /// PHRED cutoff applied before discarding the quality scores.
    pub min_qual: u8,
    version: u32,
    hashes: NtHashIterator,
}

impl Preprocessed {
    /// Pack the files belonging to one named sample without selecting k or strand.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn from_input(sample: &crate::io::InputFastx, min_qual: u8) -> Result<Self> {
        let (mut records, reads) = crate::io::open_fastx_files(&sample.1)?;
        Ok(Self {
            name: sample.0.clone(),
            min_qual,
            version: 1,
            hashes: NtHashIterator::from_records(&mut records, min_qual, reads),
        })
    }

    /// Move packed storage into the existing hasher without copying or unpacking.
    pub fn into_hashes(mut self, rc: bool) -> NtHashIterator {
        self.hashes.set_rc(rc);
        self.hashes
    }

    /// Write one sample to an already opened, shared compression stream.
    pub fn write_to<W: Write>(&self, writer: W) -> Result<()> {
        ciborium::ser::into_writer(self, writer)?;
        Ok(())
    }

    /// Read the next sample, returning `None` only at a record boundary at EOF.
    pub fn read_next<R: BufRead>(reader: &mut R) -> Result<Option<Self>> {
        if reader.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let sample: Self = ciborium::de::from_reader(reader)?;
        ensure!(
            sample.version == 1,
            "Unsupported .skp version {}",
            sample.version
        );
        Ok(Some(sample))
    }

    /// Preprocess named samples sequentially to `prefix.skp`.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn save_samples(
        prefix: &str,
        samples: &[crate::io::InputFastx],
        min_qual: u8,
    ) -> Result<()> {
        let file = BufWriter::new(File::create(format!("{prefix}.skp"))?);
        let mut writer = snap::write::FrameEncoder::new(file);
        for input in samples {
            Self::from_input(input, min_qual)?.write_to(&mut writer)?;
        }
        writer.flush()?;
        writer.into_inner()?.flush()?;
        Ok(())
    }
}
