//! FASTA/FASTQ records from a browser `File`, gzipped or not, read as the assembler (sparrowhawk-asm)
//! reads them: gzip by its magic bytes, FASTA from FASTQ by the first character, never by file name.

use flate2::read::MultiGzDecoder;
use seq_io::fasta::Reader as FastaReader;
use seq_io::fastq::{Reader as FastqReader, Record as _};
use std::io::{BufRead, BufReader, Read};

// What a .gz file starts with
const GZ_MAGIC: [u8; 2] = [0x1F, 0x8B];

/// The file's bytes, decompressed when they start with the gzip magic.
type Decoded = Box<dyn Read>;

/// One record: its bases, and its qualities when it comes from FASTQ.
pub(crate) type OwnedRecord = (Vec<u8>, Option<Vec<u8>>);

/// Every record of one file, owned, as the native needletail iterator yields them.
pub(crate) enum FastxRecords {
    /// A FASTQ file.
    Fastq(FastqReader<Decoded>),
    /// A FASTA file: no qualities.
    Fasta(FastaReader<Decoded>),
}

impl FastxRecords {
    /// Open `file`, telling gzip by its magic bytes and FASTA from FASTQ by the first character. An
    /// empty file reads as a FASTQ file with no records.
    pub(crate) fn open<R: Read + 'static>(file: R) -> std::io::Result<Self> {
        let mut raw = BufReader::new(file);
        let gzipped = raw.fill_buf()?.starts_with(&GZ_MAGIC);
        let decoded: Decoded = if gzipped {
            Box::new(MultiGzDecoder::new(raw))
        } else {
            Box::new(raw)
        };
        let mut decoded = BufReader::new(decoded);
        let first = decoded.fill_buf()?.first().copied();
        let decoded: Decoded = Box::new(decoded);
        match first {
            Some(b'>') => Ok(Self::Fasta(FastaReader::new(decoded))),
            _ => Ok(Self::Fastq(FastqReader::new(decoded))),
        }
    }

    /// Whether the file holds reads (FASTQ) rather than assembled sequence (FASTA).
    pub(crate) fn is_fastq(&self) -> bool {
        matches!(self, Self::Fastq(_))
    }
}

impl Iterator for FastxRecords {
    type Item = std::io::Result<OwnedRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Fastq(reader) => reader.next().map(|record| {
                record
                    .map(|record| (record.seq().to_vec(), Some(record.qual().to_vec())))
                    .map_err(|error| {
                        std::io::Error::new(std::io::ErrorKind::InvalidData, error.to_string())
                    })
            }),
            Self::Fasta(reader) => reader.next().map(|record| {
                record
                    .map(|record| (record.full_seq().into_owned(), None))
                    .map_err(|error| {
                        std::io::Error::new(std::io::ErrorKind::InvalidData, error.to_string())
                    })
            }),
        }
    }
}

/// The records of a sample's one or two files for `NtHashIterator::new`, and whether they are reads
/// (decided by the first file). Reads keep a `proportion_reads` of each file's records, spread evenly
/// and starting with the first (see `RecordSampler`); a record that does not parse panics with its
/// file's name.
pub(crate) fn sample_records(
    files: (&web_sys::File, Option<&web_sys::File>),
    proportion_reads: Option<f64>,
) -> (Vec<impl Iterator<Item = OwnedRecord>>, bool) {
    let opened: Vec<(String, FastxRecords)> = std::iter::once(files.0)
        .chain(files.1)
        .map(|file| {
            let name = file.name();
            let records =
                FastxRecords::open(wasm_bindgen_file_reader::WebSysFile::new(file.clone()))
                    .unwrap_or_else(|error| panic!("{name}: {error}"));
            (name, records)
        })
        .collect();
    let reads = opened[0].1.is_fastq();
    let proportion = proportion_reads.filter(|&p| reads && p < 1.0);
    assert!(
        proportion.is_none_or(|p| p > 0.0),
        "The proportion of reads must be above 0"
    );
    // Scaled once for the sample; each file's records are numbered from 0.
    let sampler = proportion.map(super::RecordSampler::new);
    let records = opened
        .into_iter()
        .map(|(name, records)| {
            records
                .map(move |record| record.unwrap_or_else(|error| panic!("{name}: {error}")))
                .enumerate()
                .filter(move |&(index, _)| sampler.is_none_or(|sampler| sampler.keeps(index)))
                .map(|(_, record)| record)
        })
        .collect();
    (records, reads)
}
