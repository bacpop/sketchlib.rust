//! CUDA self-distances and nearest neighbours for sketch collections.
//! Load the sketches into pinned host memory before calling the distance API.

use std::collections::{BinaryHeap, VecDeque};
use std::fmt::Write as FmtWrite;
use std::future::Future;
use std::io::Write as IoWrite;
use std::ops::Range;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, SyncSender};
use std::sync::Arc;

use anyhow::{anyhow, Context, Error};
use rayon::prelude::*;

use cuda_async::device_box::DeviceBox;
use cuda_async::device_context::init_device_contexts;
use cuda_async::device_operation::{value, DeviceOperation, Zippable};
use cuda_async::zip;
use cuda_core::{LaunchConfig1D, PinnedHostBuffer};
use cuda_device::{device, kernel, launch_bounds, launch_contract, thread, DisjointSlice};
use cuda_host::cuda_module;
use tokio::sync::oneshot;
use tokio::task::JoinSet;

use crate::distances::distance_matrix::*;
use crate::distances::jaccard::ani_pois;
use crate::distances::{push_heap, write_jaccard_heap};
use crate::sketch::multisketch::MultiSketch;
use crate::sketch::BIN_BITS;
use crate::utils::get_progress_bar;

mod distance_devices;
mod operations;
mod tile_output;
mod topk;
use distance_devices::{DistanceDevice, MemoryPlan, TileKind, TileQueue};
use operations::{h2d, retain, zeroed};
use tile_output::{CompletedCandidates, CompletedOutput, HostOutput};

const BBITS: u64 = BIN_BITS as u64;
const DENSE_CHUNK_SIZE: usize = 1000;

/// Keep the async boundary here; callers do not need a runtime or async API.
fn run_gpu_batches<T>(work: impl Future<Output = Result<T, Error>>) -> Result<T, Error> {
    tokio::runtime::Builder::new_current_thread()
        .build()?
        .block_on(work)
}

/// Decode the same tile-local pair on the device and in the host consumer.
#[device]
fn dist_pair_indices(
    idx: usize,
    n_ref_samples: usize,
    n_query_samples: usize,
    diagonal: bool,
) -> (usize, usize) {
    if diagonal {
        let i = calc_row_idx(idx, n_ref_samples);
        (i, calc_col_idx(idx, i, n_ref_samples))
    } else {
        calc_query_indices(idx, n_query_samples)
    }
}

#[device]
fn calc_jaccard_index(
    sketch1: &[u64],
    sketch2: &[u64],
    sketch1_stride: u64,
    sketch2_stride: u64,
    sketchsize64: u64,
) -> f64 {
    let unionsize = (u64::BITS as u64 * sketchsize64) as f64;
    let mut samebits: u32 = 0;
    for i in 0..sketchsize64 {
        let mut bits: u64 = !0;
        for j in 0..BBITS {
            bits &= !(sketch1[((i * BBITS + j) * sketch1_stride) as usize]
                ^ sketch2[((i * BBITS + j) * sketch2_stride) as usize]);
        }
        samebits += bits.count_ones();
    }
    // Correction for random matches
    let expected_random = unionsize / (1u64 << BBITS) as f64;
    let jaccard_index =
        ((samebits as f64 - expected_random) / (unionsize - expected_random)).clamp(0.0, 1.0);

    jaccard_index
}

#[cuda_module]
mod kernels {
    use super::*;

    /// Compute sketch-pair scores (ANI/Jaccard) using one GPU thread per pair,
    /// writing to `dist` in row-major order. Diagonal tiles include only pairs
    /// with `i < j`; off-diagonal tiles include every pair
    #[kernel]
    #[launch_bounds(256)]
    #[launch_contract(domain = 1, block = (256, 1, 1))]
    pub fn dists(
        ref_sketches: &[u64],
        query_sketches: &[u64],
        n_ref_samples: usize,
        n_query_samples: usize,
        ref_strides: (usize, usize, usize), // (bin, k-mer, sample)
        query_strides: (usize, usize, usize), // (bin, k-mer, sample)
        sketchsize64: u64,
        _kmers: &[usize],
        _dist_type: DistType,
        k_vals: Option<(usize, f64)>,
        ani: bool,
        inverse_ani: bool,
        diagonal: bool,
        completeness: &[f32],
        correct_completeness: bool,
        completeness_cutoff: f32,
        sample_offsets: (usize, usize),
        mut dist: DisjointSlice<f32>,
    ) {
        let idx = thread::index_1d();
        let idx_raw = idx.get();

        if let Some(dist_elem) = dist.get_mut(idx) {
            let (i, j) = dist_pair_indices(idx_raw, n_ref_samples, n_query_samples, diagonal);

            if let Some((k_idx, k_f64)) = k_vals {
                let i_idx = i * ref_strides.2 + k_idx * ref_strides.1;
                let j_idx = j * query_strides.2 + k_idx * query_strides.1;

                let mut jaccard_index = calc_jaccard_index(
                    &ref_sketches[i_idx..],
                    &query_sketches[j_idx..],
                    ref_strides.0 as u64,
                    query_strides.0 as u64,
                    sketchsize64,
                );

                if correct_completeness {
                    let c1 = completeness[sample_offsets.0 + i];
                    let c2 = completeness[sample_offsets.1 + j];
                    let product = c1 * c2;
                    // Use the CPU pair-product rule, with f32 correction arithmetic.
                    // Rounding near the cutoff can select a different branch from f64.
                    if product >= completeness_cutoff {
                        jaccard_index = ((jaccard_index as f32 / (product / (c1 + c2 - product)))
                            .min(1.0)) as f64;
                    }
                }

                *dist_elem = if ani {
                    let similarity = ani_pois(jaccard_index, k_f64);
                    if inverse_ani {
                        (1.0_f64 - similarity) as f32
                    } else {
                        similarity as f32
                    }
                } else {
                    (1.0_f64 - jaccard_index) as f32
                };
            } else {
                todo!("path iterating over k-mers and doing regression")
            }
        }
    }

    /// Change the sketch layout so adjacent samples are contiguous in device
    /// memory: `[sample][k-mer][bin]` -> `[k-mer][bin][sample]`.
    /// Strides in `u64` words, ordered as `(sample, k-mer, bin)`:
    /// `(n_bins * n_kmers, n_bins, 1)` -> `(1, n_samples * n_bins, n_samples)`.
    /// `n_bins` includes all bit planes.
    #[kernel]
    #[launch_bounds(256)]
    #[launch_contract(domain = 1, block = (256, 1, 1))]
    pub fn interleave_sketches(
        sketch_slice: &[u64],
        n_samples: usize,
        n_kmers: usize,
        n_bins: usize,
        mut interleaved: DisjointSlice<u64>,
    ) {
        let idx = thread::index_1d();
        let idx_raw = idx.get();

        if let Some(interleaved_elem) = interleaved.get_mut(idx) {
            let sample_idx = idx_raw % n_samples;
            let bin_idx = (idx_raw / n_samples) % n_bins;
            let kmer_idx = idx_raw / (n_samples * n_bins);

            let sample_stride_in = n_bins * n_kmers;
            let kmer_stride_in = n_bins;
            *interleaved_elem =
                sketch_slice[sample_idx * sample_stride_in + kmer_idx * kmer_stride_in + bin_idx];
        }
    }
}

/// One pair of sketch blocks, with launch ranges and shared host ownership.
struct DistTile {
    sketches: Arc<PinnedHostBuffer<u64>>,
    ref_samples: Range<usize>,
    query_samples: Range<usize>,
    ref_bins: Range<usize>,
    query_bins: Range<usize>,
    n_kmers: usize,
    n_bins: usize,
    sketchsize64: u64,
    kind: TileKind,
    n_distances: usize,
    interleave_ref_cfg: LaunchConfig1D,
    interleave_query_cfg: LaunchConfig1D,
    distance_cfg: LaunchConfig1D,
}

impl DistTile {
    fn new(
        tile_idx: usize,
        sketches: &MultiSketch,
        max_sketch_batch: usize,
        pinned_sketches: Arc<PinnedHostBuffer<u64>>,
    ) -> Self {
        let n = sketches.number_samples_loaded();
        let n_blocks = n.div_ceil(max_sketch_batch);
        let block_i = calc_row_idx_diag(tile_idx, n_blocks);
        let block_j = calc_col_idx_diag(tile_idx, block_i, n_blocks);
        let start_i = block_i * max_sketch_batch;
        let start_j = block_j * max_sketch_batch;
        let ref_samples = start_i..n.min(start_i + max_sketch_batch);
        let query_samples = start_j..n.min(start_j + max_sketch_batch);
        let n_ref = ref_samples.len();
        let n_query = query_samples.len();
        let (_, n_bins, sample_stride) = sketches.get_strides();
        let ref_bins = ref_samples.start * sample_stride..ref_samples.end * sample_stride;
        let query_bins = query_samples.start * sample_stride..query_samples.end * sample_stride;
        let diagonal = block_i == block_j;
        let n_distances = if diagonal {
            n_ref * (n_ref - 1) / 2
        } else {
            n_ref * n_query
        };

        Self {
            sketches: pinned_sketches,
            interleave_ref_cfg: LaunchConfig1D::new(ref_bins.len().div_ceil(256) as u32, 256, 0),
            interleave_query_cfg: LaunchConfig1D::new(
                query_bins.len().div_ceil(256) as u32,
                256,
                0,
            ),
            distance_cfg: LaunchConfig1D::new(n_distances.div_ceil(256) as u32, 256, 0),
            ref_samples,
            query_samples,
            ref_bins,
            query_bins,
            n_kmers: sketches.kmer_lengths().len(),
            n_bins,
            sketchsize64: sketches.sketchsize64,
            kind: TileKind::new(diagonal, n_query, max_sketch_batch),
            n_distances,
        }
    }

    /// Builds a sequence of operations for one CUDA stream: upload and
    /// interleave the tile's sketches, compute pairwise scores, and copy the
    /// results to the host. If `selection` is set, selects nearest-neighbour
    /// candidates on the GPU before copying. The caller submits the operation
    /// and awaits completion.
    fn pipeline(
        &self,
        module: kernels::LoadedModule,
        kmers: Arc<DeviceBox<[usize]>>,
        dist_type: DistType,
        k_vals: Option<(usize, f64)>,
        ani: bool,
        selection: Option<topk::PreparedSelection>,
        completeness: Arc<DeviceBox<[f32]>>,
        correct_completeness: bool,
        completeness_cutoff: f32,
        host_output: HostOutput,
    ) -> Result<
        impl DeviceOperation<Output = (CompletedOutput, impl Send), IntoFuture: Send> + '_,
        Error,
    > {
        // Prepare launch contracts before any device work is submitted, so
        // failures propagate normally rather than panicking inside a pipeline
        // closure.
        let prepared_ref = module.prepare_interleave_sketches(self.interleave_ref_cfg)?;
        let prepared_query = module.prepare_interleave_sketches(self.interleave_query_cfg)?;
        let prepared_dist = module.prepare_dists(self.distance_cfg)?;
        let n_ref = self.ref_samples.len();
        let n_query = self.query_samples.len();
        let n_kmers = self.n_kmers;
        let n_bins = self.n_bins;
        let sketchsize64 = self.sketchsize64;
        let diagonal = self.kind.is_diagonal();
        let n_distances = self.n_distances;
        let sample_offsets = (self.ref_samples.start, self.query_samples.start);
        let query_slice = &self.sketches[self.query_bins.clone()];
        let host_sketches = Arc::clone(&self.sketches);
        let module_owner = module.clone();
        // Whether (1 - ANI) should be calculated instead of ANI in kNN mode.
        // Allows using `cub::DeviceBatchedTopK::MinPairs()` in both Jaccard and
        // ANI modes. If inverse ANI is used, it is un-inverted later
        let inverse_ani = selection.is_some();

        // https://nvidia.github.io/cuda-rust/cuda-oxide/async-programming/concurrent-execution.html
        Ok(
            retain((Arc::clone(&host_sketches), module_owner.clone()))
                .and_then(move |_| {
                    zip!(
                        h2d(&self.sketches[self.ref_bins.clone()]),
                        zeroed::<u64>(self.ref_bins.len())
                    )
                })
                .and_then(move |(input, interleaved)| {
                    module
                        .interleave_sketches_async_owned(
                            &prepared_ref,
                            input,
                            n_ref,
                            n_kmers,
                            n_bins,
                            interleaved,
                        )
                        .and_then(move |(input, interleaved)| value((input, interleaved, module)))
                })
                .and_then(move |(ref_input, ref_interleaved, module)| {
                    zip!(h2d(query_slice), zeroed::<u64>(query_slice.len())).and_then(
                        move |(input, interleaved)| {
                            module
                                .interleave_sketches_async_owned(
                                    &prepared_query,
                                    input,
                                    n_query,
                                    n_kmers,
                                    n_bins,
                                    interleaved,
                                )
                                .and_then(move |(query_input, query_interleaved)| {
                                    value((
                                        ref_input,
                                        ref_interleaved,
                                        query_input,
                                        query_interleaved,
                                        module,
                                    ))
                                })
                        },
                    )
                })
                .and_then(
                    move |(ref_input, ref_interleaved, query_input, query_interleaved, module)| {
                        zeroed::<f32>(n_distances).and_then(move |output| {
                            module
                                .dists_async_owned(
                                    &prepared_dist,
                                    ref_interleaved,
                                    query_interleaved,
                                    n_ref,
                                    n_query,
                                    (n_ref, n_ref * n_bins, 1),
                                    (n_query, n_query * n_bins, 1),
                                    sketchsize64,
                                    kmers,
                                    dist_type,
                                    k_vals,
                                    ani,
                                    inverse_ani,
                                    diagonal,
                                    completeness,
                                    correct_completeness,
                                    completeness_cutoff,
                                    sample_offsets,
                                    output,
                                )
                                .and_then(
                                    move |(
                                        ref_interleaved,
                                        query_interleaved,
                                        kmers,
                                        completeness,
                                        output,
                                    )| {
                                        tile_output::Finish {
                                            distances: output,
                                            host: host_output,
                                            selection,
                                        }
                                        .and_then(
                                            move |(completed, output)| {
                                                // Submission leases independently retain these
                                                // resources through completion or cancellation
                                                value((
                                                    completed,
                                                    (
                                                        ref_input,
                                                        ref_interleaved,
                                                        query_input,
                                                        query_interleaved,
                                                        kmers,
                                                        completeness,
                                                        output,
                                                        host_sketches,
                                                        module_owner,
                                                    ),
                                                ))
                                            },
                                        )
                                    },
                                )
                        })
                    },
                ),
        )
    }

    fn merge_candidates(
        &self,
        candidates: &CompletedCandidates,
        heaps: &mut [BinaryHeap<SparseJaccard>],
    ) -> Result<(), Error> {
        let CompletedCandidates { keys, ids, layout } = candidates;
        let k = layout.k;
        let ref_count = self.ref_samples.len() * layout.ref_stride;
        let merge_direction = |heaps: &mut [BinaryHeap<SparseJaccard>],
                               start: usize,
                               stride: usize,
                               neighbours: &Range<usize>|
         -> Result<(), Error> {
            if stride == 0 {
                return Ok(());
            }
            let end = start + heaps.len() * stride;
            let keys = &keys[start..end];
            let ids = &ids[start..end];
            let merge_row =
                |(heap, (keys, ids)): (&mut BinaryHeap<SparseJaccard>, (&[f32], &[u32]))| {
                    for (&distance, &id) in keys.iter().zip(ids) {
                        let id = id as usize;
                        if id >= neighbours.len() {
                            return Err(anyhow!("CUB returned an invalid neighbour ID"));
                        }
                        push_heap(heap, SparseJaccard(neighbours.start + id, distance), k);
                    }
                    Ok(())
                };
            heaps
                .iter_mut()
                .zip(keys.chunks_exact(stride).zip(ids.chunks_exact(stride)))
                .try_for_each(merge_row)
        };
        merge_direction(
            &mut heaps[self.ref_samples.clone()],
            0,
            layout.ref_stride,
            &self.query_samples,
        )?;
        merge_direction(
            &mut heaps[self.query_samples.clone()],
            ref_count,
            layout.query_stride,
            &self.ref_samples,
        )
    }

    fn consume_dense(
        &self,
        distances: &[f32],
        names: &[&str],
        text_tx: &SyncSender<(String, usize, Option<oneshot::Sender<()>>)>,
        written: oneshot::Sender<()>,
        cancelled: &AtomicBool,
    ) -> Result<(), Error> {
        let n_ref = self.ref_samples.len();
        let n_query = self.query_samples.len();
        let diagonal = self.kind.is_diagonal();
        distances
            .par_chunks(DENSE_CHUNK_SIZE)
            .enumerate()
            .try_for_each(|(chunk_idx, chunk)| -> Result<(), Error> {
                if cancelled.load(Ordering::Relaxed) {
                    return Err(anyhow!("GPU distance calculation cancelled"));
                }
                let (mut i, mut j) =
                    dist_pair_indices(chunk_idx * DENSE_CHUNK_SIZE, n_ref, n_query, diagonal);
                let mut text = String::with_capacity(chunk.len() * 24);
                for &distance in chunk {
                    writeln!(
                        text,
                        "{}\t{}\t{distance}",
                        names[self.ref_samples.start + i],
                        names[self.query_samples.start + j]
                    )?;
                    j += 1;
                    if j == n_query {
                        i += 1;
                        j = if diagonal { i + 1 } else { 0 };
                    }
                }
                text_tx
                    .send((text, chunk.len(), None))
                    .context("GPU distance writer stopped")?;
                Ok(())
            })?;
        // All parallel sends have completed, so the marker follows every
        // chunk of this tile even though producers use different threads.
        text_tx
            .send((String::new(), 0, Some(written)))
            .context("GPU distance writer stopped")?;
        Ok(())
    }
}

/// Computes self-distances on a single CUDA device and writes results to
/// `writer` on the host.
/// See [`self_dists_stream_multi`] for input requirements and output order.
pub fn self_dists_stream<W: IoWrite + Send>(
    writer: &mut W,
    sketches: &MultiSketch,
    n: usize,
    knn: Option<usize>,
    dist_type: DistType,
    quiet: bool,
    completeness_vec: Option<&Vec<f64>>,
    completeness_cutoff: f64,
    gpu_device_id: usize,
    max_sketch_batch: usize,
    max_in_flight_tiles: usize,
) -> Result<(), Error> {
    self_dists_stream_multi(
        writer,
        sketches,
        n,
        knn,
        dist_type,
        quiet,
        completeness_vec,
        completeness_cutoff,
        &[gpu_device_id],
        max_sketch_batch,
        max_in_flight_tiles,
    )
}

/// Check that the list contains at least one visible CUDA device ID and that
/// every selected device supports unified addressing.
/// Call this before allocating pinned sketch storage.
pub fn validate_devices(device_ids: &[usize]) -> Result<(), Error> {
    distance_devices::validate(device_ids)
}

/// Computes self-distances on one or more CUDA devices and writes results to `writer` on the host.
///
/// Supports current-format sketches (legacy format not supported).
///
/// Load the input with [`MultiSketch::read_sketch_data_pinned`] or
/// [`MultiSketch::read_sketch_data_block_pinned`]. Computes Jaccard distance or
/// ANI at a single k-mer length. Optional completeness values must follow
/// loaded sample order. The pair-product cutoff uses `f32`, so values near the
/// cutoff can behave differently from the CPU calculation.
///
/// With `knn = None`, write each unordered pair once, in no fixed order. Dense
/// mode needs at least two Rayon workers, including one for writing. With
/// `Some(k)`, write each sample's neighbours best first, with `1 <= k < n`.
/// The neighbours returned can vary due to tied scores, even across runs with
/// identical inputs and parameters.
///
/// `max_sketch_batch` and `max_in_flight_tiles` must be positive. The in-flight
/// tile limit applies per GPU and includes host consumption. On multi-GPU runs,
/// the planner may reduce the common block size or per-device tile limits as
/// needed to fit within 80% of each GPU's free memory.
///
/// Currently requires a minimum of 256 sketches.
///
/// # Errors
///
/// Returns an error for unsupported inputs or failed CUDA or output operations.
/// Dense output may already be partly written when an error occurs.
///
/// # Panics
///
/// Panics if `n` differs from the number of loaded samples.
pub fn self_dists_stream_multi<W: IoWrite + Send>(
    writer: &mut W,
    sketches: &MultiSketch,
    n: usize,
    knn: Option<usize>,
    dist_type: DistType,
    quiet: bool,
    completeness_vec: Option<&Vec<f64>>,
    completeness_cutoff: f64,
    gpu_device_ids: &[usize],
    max_sketch_batch: usize,
    max_in_flight_tiles: usize,
) -> Result<(), Error> {
    validate_devices(gpu_device_ids)?;
    anyhow::ensure!(max_sketch_batch > 0, "max_sketch_batch must be at least 1");
    if max_in_flight_tiles == 0 {
        return Err(anyhow!("max_in_flight_tiles must be at least 1"));
    }
    if sketches.is_legacy_format() {
        return Err(anyhow!(
            "GPU dists supports only new-format sketches with BIN_BITS={BIN_BITS}"
        ));
    }

    assert_eq!(n, sketches.number_samples_loaded());
    if n < 256 {
        return Err(anyhow!("GPU self-distances require at least 256 samples"));
    }
    if knn.is_some_and(|knn| knn == 0 || knn >= n) {
        return Err(anyhow!("GPU kNN requires 1 <= knn < n"));
    }
    let (k_vals, ani) = match dist_type {
        DistType::Jaccard(k_idx, k_val, ani) => (Some((k_idx, k_val)), ani),
        DistType::CoreAcc => return Err(anyhow!("GPU core/accessory regression is not supported")),
    };
    let pool_size = rayon::current_num_threads();
    if knn.is_none() && pool_size < 2 {
        return Err(anyhow!("GPU dense streaming requires a Rayon producer and writer; configure the pool with set_threads_with_writer()"));
    }

    let pinned_sketches = Arc::clone(sketches.pinned_sketches().context(
        "GPU distances require pinned sketches; use read_sketch_data_pinned() or read_sketch_data_block_pinned()",
    )?);

    init_device_contexts(gpu_device_ids[0], gpu_device_ids.len())?;
    // A disabled correction still passes a valid buffer to the typed launch;
    // its single placeholder value is never indexed by the kernel.
    let completeness: Vec<f32> = completeness_vec.map_or_else(
        || vec![1.0],
        |values| values.iter().map(|&value| value as f32).collect(),
    );
    let mut devices = gpu_device_ids
        .iter()
        .map(|&id| {
            DistanceDevice::new(id, sketches.kmer_lengths(), &completeness)
                .with_context(|| format!("Initialising GPU {id}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let layout = MemoryPlan::new(
        n,
        max_sketch_batch,
        max_in_flight_tiles,
        sketches.get_strides().2,
        knn,
        &devices,
    )?;
    let correct_completeness = completeness_vec.is_some();
    let mut heaps = if let Some(knn) = knn {
        log::info!("Calculating sparse ref vs ref distances with {knn} nearest neighbours (GPU)");
        // Construct individually: cloning an empty heap loses its reserved capacity.
        // push_heap temporarily needs one spare element before removing the worst.
        (0..n)
            .map(|_| BinaryHeap::with_capacity(knn + 1))
            .collect::<Vec<_>>()
    } else {
        log::info!("Calculating all ref vs ref distances (GPU)");
        Vec::new()
    };
    let names = <DistanceMatrix as Distances>::sketch_names(sketches);
    let n_blocks = n.div_ceil(layout.block);
    let n_tiles = n_blocks * (n_blocks + 1) / 2; // Checked by MemoryPlan.
    let tile_iter = (0..n_tiles)
        .map(|idx| DistTile::new(idx, sketches, layout.block, Arc::clone(&pinned_sketches)))
        .filter(|tile| tile.n_distances != 0);
    // Allocate before dispatch: pinned allocations can synchronize. Interleave
    // initial device slots, and retain each slot until CPU consumption completes.
    let mut ready = VecDeque::new();
    for slot in 0..layout.limits.iter().copied().max().unwrap_or(0) {
        for (i, device) in devices.iter().enumerate() {
            if slot < layout.limits[i] {
                let output = HostOutput::new(
                    &device.context,
                    layout.max_distances,
                    layout.max_candidates,
                )
                .with_context(|| format!("GPU {}: allocating pinned output slot", device.id))?;
                ready.push_back((i, output));
            }
        }
    }
    log::info!(
        "Distributing {} tiles across {} GPU(s), {} total slots",
        layout.nonempty_tiles,
        devices.len(),
        ready.len()
    );
    let mut tiles = TileQueue::new(tile_iter, ready);
    let progress = get_progress_bar(n * (n - 1) / 2, true, quiet);
    let cancelled = AtomicBool::new(false);
    let dense = knn.is_none();
    let consumer_threads = if dense { pool_size - 1 } else { pool_size };

    let mut merge_time = std::time::Duration::ZERO;
    let result = rayon::in_place_scope(|scope| {
        let (text_tx, text_rx) = mpsc::sync_channel::<(
            String, usize, Option<oneshot::Sender<()>>,
        )>(2 * consumer_threads);
        let (writer_done_tx, mut writer_done_rx) = oneshot::channel();
        let (writer_started_tx, writer_started_rx) = oneshot::channel();
        if dense {
            let writer = &mut *writer;
            let progress = &progress;
            let cancelled = &cancelled;
            scope.spawn(move |_| {
                let _ = writer_started_tx.send(());
                let result = catch_unwind(AssertUnwindSafe(|| -> Result<(), Error> {
                    for (text, records, written) in text_rx.iter() {
                        if cancelled.load(Ordering::Relaxed) {
                            return Err(anyhow!("GPU distance calculation cancelled"));
                        }
                        writer.write_all(text.as_bytes())
                            .context("Error writing streamed GPU distance output")?;
                        progress.inc(records as u64);
                        if let Some(written) = written {
                            let _ = written.send(());
                        }
                    }
                    Ok(())
                })).unwrap_or_else(|_| Err(anyhow!("GPU distance writer panicked")));
                // Publish the actual I/O error before receiver drop wakes producers
                let failed = result.is_err();
                let _ = writer_done_tx.send(result);
                if failed {
                    cancelled.store(true, Ordering::Relaxed);
                }
            });
        } else {
            drop(text_rx);
            drop(writer_done_tx);
            drop(writer_started_tx);
        }

        run_gpu_batches(async {
            if dense {
                // Reserve the writer worker before parallel producers can block
                // on the bounded channel, including with --threads 1.
                writer_started_rx.await.context("GPU distance writer failed to start")?;
            }
            let mut gpu_jobs = JoinSet::<Result<_, Error>>::new();
            let mut consumers = JoinSet::<Result<(usize, HostOutput), Error>>::new();
            let result = async {
                loop {
                    if cancelled.load(Ordering::Relaxed) {
                        (&mut writer_done_rx).await.context("GPU distance writer stopped")??;
                        return Err(anyhow!("GPU distance calculation cancelled"));
                    }
                    // A buffer returns only after consumption, not merely GPU completion.
                    while let Some((tile, device_index, host_output)) = tiles.take() {
                        let device = &devices[device_index];
                        let id = device.id;
                        let ranges = (tile.ref_samples.clone(), tile.query_samples.clone());
                        let selection = layout.selection(device_index, tile.kind);
                        let module = device.module.clone();
                        let policy = Arc::clone(&device.policy);
                        let kmers = Arc::clone(&device.kmers);
                        let completeness = Arc::clone(&device.completeness);
                        gpu_jobs.spawn(async move {
                            async {
                                let operation = tile.pipeline(
                                    module, kmers, dist_type, k_vals, ani, selection,
                                    completeness, correct_completeness, completeness_cutoff as f32,
                                    host_output,
                                )?;
                                let (output, device_buffers) = operation.schedule(policy.as_ref())?.await?;
                                // Device buffers are dropped on the GPU dispatch thread
                                drop(device_buffers);
                                Ok::<_, Error>((device_index, tile, output))
                            }.await.with_context(|| format!("GPU {id}, tile {:?} x {:?}", ranges.0, ranges.1))
                        });
                    }
                    if gpu_jobs.is_empty() && consumers.is_empty() {
                        break;
                    }
                    tokio::select! {
                        biased;
                        writer_result = &mut writer_done_rx, if dense => {
                            writer_result.context("GPU distance writer stopped")??;
                            return Err(anyhow!("GPU distance writer stopped before all tiles were consumed"));
                        }
                        Some(completed) = consumers.join_next(), if !consumers.is_empty() => {
                            let (device_index, host) = completed
                                .context("GPU tile consumer task failed")??;
                            tiles.release(device_index, host);
                        }
                        Some(completed) = gpu_jobs.join_next(), if !gpu_jobs.is_empty() => {
                            let (device_index, tile, output) = completed.context("GPU tile task failed")??;
                            devices[device_index].tiles += 1;
                            devices[device_index].pairs += tile.n_distances;
                            let distances = match output {
                                CompletedOutput::Dense(distances) => distances,
                                CompletedOutput::Candidates(candidates) => {
                                    let start = std::time::Instant::now();
                                    tile.merge_candidates(&candidates, &mut heaps)?;
                                    merge_time += start.elapsed();
                                    progress.inc(tile.n_distances as u64);
                                    tiles.release(device_index, candidates.into_buffers());
                                    continue;
                                }
                            };
                            let (done_tx, done_rx) = oneshot::channel();
                            let (written_tx, written_rx) = oneshot::channel();
                            let text_tx = text_tx.clone();
                            let names = &names;
                            let cancelled = &cancelled;
                            scope.spawn(move |_| {
                                let result = catch_unwind(AssertUnwindSafe(|| {
                                    tile.consume_dense(
                                        &distances[..tile.n_distances], names,
                                        &text_tx, written_tx, cancelled,
                                    )?;
                                    Ok(HostOutput::Dense(distances))
                                })).unwrap_or_else(|_| Err(anyhow!("GPU tile consumer panicked")));
                                let _ = done_tx.send(result);
                            });
                            consumers.spawn(async move {
                                let result = done_rx.await.context("GPU tile consumer stopped")??;
                                // Wait for the writer as well as the formatter so
                                // unfinished output still counts against the tile limit
                                written_rx.await.context("GPU distance writer stopped")?;
                                Ok::<_, Error>((device_index, result))
                            });
                        }
                    }
                }
                Ok(())
            }.await;

            if result.is_err() {
                cancelled.store(true, Ordering::Relaxed);
                gpu_jobs.abort_all();
                consumers.abort_all();
                // Join cancellation, not GPU execution: DeviceFuture retains its
                // owned resources behind a completion event until safe reclamation.
                while gpu_jobs.join_next().await.is_some() {}
                while consumers.join_next().await.is_some() {}
            }
            drop(text_tx);
            result?;
            if dense {
                writer_done_rx.await.context("GPU distance writer stopped")??;
            }
            Ok(())
        })
    }).inspect(|_| {
        // Close the distance bar before sparse output moves stderr's cursor.
        progress.finish_and_clear();
    }).inspect_err(|_| {
        progress.abandon();
    }).and_then(|()| {
        if let Some(knn) = knn {
            let mut distances = SparseDistanceMatrix::new(sketches, knn, dist_type);
            if let DistVec::Jaccard(rows) = distances.dists_mut() {
                for (heap, row) in heaps.into_iter().zip(rows.chunks_mut(knn)) {
                    write_jaccard_heap(heap, row, ani);
                }
            }
            log::info!("Writing out in sparse matrix form");
            write!(writer, "{distances}")?;
        }
        Ok(())
    });
    for device in &devices {
        log::info!(
            "GPU {} completed {} tiles / {} sample pairs",
            device.id,
            device.tiles,
            device.pairs
        );
    }
    if knn.is_some() {
        log::info!(
            "Accumulated time for host global kNN merging: {:.3}s",
            merge_time.as_secs_f64()
        );
    }
    result
}
