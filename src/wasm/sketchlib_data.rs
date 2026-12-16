//! `SketchlibData`, the handle the Taxonomic ID worker builds once from the index and queries for
//! every sample.

use wasm_bindgen::prelude::*;

use super::{logging, select_ranked_matches};
use crate::cli::InvertedQueryType;
use crate::distances::ani_pois;
use crate::inverted::Inverted;

#[wasm_bindgen]
/// Function that allows to propagate panic error messages when compiling to wasm, see https://github.com/rustwasm/console_error_panic_hook
pub fn init_panic_hook() {
    console_error_panic_hook::set_once();
}

#[wasm_bindgen]
/// Struct to interact with JS when working with WebAssembly
pub struct SketchlibData {
    out_probs: Vec<(u32, usize)>,
    index: Inverted,
}

#[wasm_bindgen]
impl SketchlibData {
    /// Constructor of the SketchlibData struct
    pub fn new(skifile: web_sys::File) -> Self {
        logging::init();
        let inverted_index =
            Inverted::load(&skifile, None, false).expect("Failed loading Sketchlib index");

        log::info!("Read inverted index:\n{inverted_index:?}");

        Self {
            out_probs: Vec::new(),
            index: inverted_index,
        }
    }

    /// Query some files against an inverted index
    pub fn query(
        &mut self,
        file1: web_sys::File,
        file2: Option<web_sys::File>,
        proportion_reads: f64,
        min_count: u16,
        min_qual: u8,
    ) {
        let query_type = &InvertedQueryType::MatchCount;
        let prop = if proportion_reads >= 1.0 {
            None
        } else {
            Some(proportion_reads)
        };

        // Get input files
        let (queries, _query_names) =
            self.index
                .sketch_queries((&file1, file2.as_ref()), min_count, min_qual, false, prop);

        log::info!("Running query in mode: {query_type}");

        // Query loop (parallelised)
        let dist = match query_type {
            InvertedQueryType::MatchCount => self
                .index
                .query_against_inverted_index(queries[0].as_slice()),
            InvertedQueryType::AllBins => self.index.all_shared_bins(queries[0].as_slice()),
            InvertedQueryType::AnyBins => self.index.any_shared_bins(queries[0].as_slice()),
        };

        let mut outvec: Vec<(u32, usize)> = Vec::with_capacity(dist.len());

        for (i, d) in dist.iter().enumerate() {
            outvec.push((*d, i));
        }

        outvec.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

        self.out_probs = outvec;
    }

    /// Mapping function.
    pub fn get_ani(&self, nouts: usize) -> String {
        if self.out_probs.is_empty() {
            panic!("No probabilities calculated!");
        }

        let mut results = json::JsonValue::new_array();

        log::debug!("Probabilities: {:?}", self.out_probs);

        let selected = select_ranked_matches(&self.out_probs, nouts);

        results["ani"] = json::JsonValue::Array(
            selected
                .iter()
                .map(|x| {
                    let matches = x.0 as f64;
                    let jaccard = matches / ((2 * self.index.sketch_size()) as f64 - matches);
                    json::JsonValue::Number(ani_pois(jaccard, self.index.kmer() as f64).into())
                })
                .collect(),
        );
        results["ranks"] = json::JsonValue::Array(
            selected
                .iter()
                .map(|x| json::JsonValue::Number((x.2 + 1).into()))
                .collect(),
        );
        results["names"] = json::JsonValue::Array(
            selected
                .iter()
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
            selected
                .iter()
                .map(|x| {
                    if let Some(metadatavec) = self.index.get_metadata() {
                        json::JsonValue::String(metadatavec[x.1].clone())
                    } else {
                        json::JsonValue::String("".to_string())
                    }
                })
                .collect(),
        );

        log::debug!("{}", results.dump());

        results.dump()
    }
}
