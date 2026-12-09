use wgpu;
use crate::distances::distance_matrix::{
    calc_col_idx, calc_query_indices, calc_row_idx, square_to_condensed, DistType, SparseJaccard,
};
use crate::distances::push_heap;
use crate::sketch::multisketch::MultiSketch;
use anyhow::{bail, ensure, Context};
use flume::bounded;
use rayon::prelude::*;
use std::collections::{BinaryHeap, HashMap, VecDeque};
use std::fmt::Write as FmtWrite;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::SyncSender;


use wgpu::util::DeviceExt; // This helps you creating and initialising a buffer, either for reading or writing

// Invocations per workgroup that copy the query sketch into workgroup memory. Could later be set from the adapter's subgroup size, so that we're adaptive on them. This could enhance performance on the different platforms
// I read that Intel's can go as low as 8, whereas AMD by default (and actually the ONLY valid value for older GPUs, IIRC) uses 64.
const QUERY_LOADERS: u32 = 32;

// Default workgroup size: used to size the tile ranges, so it always fits, and for the
// interleaving
const DEFAULT_WORKGROUP_SIZE: u32 = 256;
// Smallest workgroup size tile_workgroup_size() may choose, so that the cap on resident
// workgroups per compute unit doesn't limit occupancy (see the notes there)
const MIN_WORKGROUP_SIZE: u32 = 128;
// Whether to choose the workgroup size per tile (tile_workgroup_size()) rather than use
// DEFAULT_WORKGROUP_SIZE for every tile. This could, in principle, be useful but I think other aspects
// like memory usage affect. On my Intel it wasn't worth vs fixed 256 with large indices.
const CHOOSE_WORKGROUP_SIZE_PER_TILE: bool = false;
// Most samples per tile range. The device limits can lower it (max_tilerange_size())
const MAX_TILERANGE_SIZE: usize = 10_000;
// Tiles queued on the GPU at once. With wgpu's single queue and one tile formatted at a
// time, 2 would already overlap the CPU and the GPU; the extra slots absorb tiles of
// different lengths (diagonal ones have about half the pairs), at one largest-tile staging
// buffer each
const MAX_IN_FLIGHT_TILES: usize = 4;
// Distances per chunk of formatted text
const DENSE_CHUNK_SIZE: usize = 1000;

#[repr(C, align(16))]
#[derive(Clone, Copy, Debug, bytemuck::Pod, bytemuck::Zeroable)]
struct SketchStrides {   // 32 BYTES
    bin_stride: u32,     // 4 bytes
    kmer_stride: u32,    // 4 bytes
    sample_stride: u32,  // 4 bytes
    sketchsize64: u32,   // 4 bytes

    bbits: u32,          // 4 bytes
    _padding: [u32; 3],  // 12 bytes
}

#[repr(C, align(16))]
#[derive(Clone, Copy, Debug, bytemuck::Pod, bytemuck::Zeroable)]
struct DistanceParams {            // 96 BYTES
    ref_strides: SketchStrides,    // 32 bytes
    query_strides: SketchStrides,  // 32 bytes

    ref_n: u32,                   // 4 bytes
    query_n: u32,                 // 4 bytes
    kmer_n: u32,                  // 4 bytes
    dist_n: u32,                  // 4 bytes
    self_comparison: u32,         // 4 bytes
    use_shared: u32,              // 4 bytes

    tilerange_ref_offset: u32,    // 4 bytes: tilerange_ref's first sample in the completeness values
    tilerange_query_offset: u32,  // 4 bytes: tilerange_query's first sample in the completeness values
}

// NOTE on padding: we have 16 bytes WORDS we must align to.
// Type             Size        Alignment
// =======================================
// u32, i32, f32    4 bytes     4 bytes
// vec2<u32>        8 bytes     8 bytes
// vec3<u32>        12 bytes    16 bytes
// vec4<u32>        16 bytes    16 bytes

// Uniform of interleave_sketches.wgsl, for one tile range
#[repr(C)]
#[derive(Clone, Copy, Debug, bytemuck::Pod, bytemuck::Zeroable)]
struct InterleaveParams { // 16 BYTES
    n_samples: u32,       // samples in this tile range
    n_kmers: u32,
    n_bins: u32,          // words per k-mer sketch, all bit planes included
    bin_stride: u32,      // the tile-range size, padded to a multiple of 32
}

// The distance pipeline for one workgroup size, with its bind groups (they belong to the
// pipeline's layout). A diagonal tile reads its one tile range through both sketch bindings
struct DistsPipeline {
    pipeline: wgpu::ComputePipeline,
    diagonal_bg: wgpu::BindGroup,
    off_diagonal_bg: Option<wgpu::BindGroup>, // only with a ref side
}

// The ref side of the off-diagonal tiles: a tile range as stored and interleaved, with its
// interleave parameters and bind group
struct RefSideBuffers {
    raw: wgpu::Buffer,
    interleaved: wgpu::Buffer,
    params: wgpu::Buffer,
    interleave_bg: wgpu::BindGroup,
}

/// One pair of tile ranges, computed in one dispatch. Rows are tilerange_query and
/// columns tilerange_ref
pub struct DistTile {
    /// Samples of the rows
    pub tilerange_query: Range<usize>,
    /// Samples of the columns
    pub tilerange_ref: Range<usize>,
    /// Both tile ranges are the same one, compared all-vs-all
    pub diagonal: bool,
}

impl DistTile {
    /// Number of distances in this tile
    pub fn n_distances(&self) -> usize {
        let n_ref = self.tilerange_ref.len();
        if self.diagonal {
            n_ref * n_ref.saturating_sub(1) / 2
        } else {
            self.tilerange_query.len() * n_ref
        }
    }

    // Tile-local (query, ref) indices of distance `idx`
    fn dist_pair_indices(&self, idx: usize) -> (usize, usize) {
        let n_ref = self.tilerange_ref.len();
        if self.diagonal {
            let i = calc_row_idx(idx, n_ref);
            (i, calc_col_idx(idx, i, n_ref))
        } else {
            calc_query_indices(idx, n_ref)
        }
    }

    /// Dense (`knn` None): formats this tile's distances in parallel chunks of text, each
    /// sent to the writer with its number of distances as soon as it is ready, in no
    /// particular order; lines start with the query sample in self mode (the lower index
    /// first, as the CPU code), or else with the ref one (query vs ref, as the CPU code).
    /// kNN: one heap per row of this tile's knn nearest neighbours, holding global sample
    /// indices, for the caller to merge: the query samples, then (self mode, off-diagonal)
    /// the ref samples. Both stop once `cancelled` is set
    pub fn consume(
        &self,
        distances: &[f32],
        knn: Option<usize>,
        query_names: &[&str],
        ref_names: &[&str],
        self_mode: bool,
        text_tx: &SyncSender<(String, usize)>,
        cancelled: &AtomicBool,
    ) -> anyhow::Result<Vec<BinaryHeap<SparseJaccard>>> {
        let n_query = self.tilerange_query.len();
        let n_ref = self.tilerange_ref.len();
        if let Some(knn) = knn {
            // Parallel kNN tasks own one sample row's heap each, sharing the Rayon pool: each
            // stored pair is read for both of its samples in self mode, avoiding locks, extra
            // partial heaps, and distance copies. Query vs ref: query rows only
            let n_rows = n_query + if self.diagonal || !self_mode { 0 } else { n_ref };
            let mut heaps = vec![BinaryHeap::new(); n_rows];
            heaps
                .par_iter_mut()
                .enumerate()
                .try_for_each(|(row, heap)| -> anyhow::Result<()> {
                    let (n_neighbours, sample_start) = if self.diagonal || row < n_query {
                        (n_ref, self.tilerange_ref.start)
                    } else {
                        (n_query, self.tilerange_query.start)
                    };
                    // Keep cancellation checks coarse, as in dense formatting
                    for start in (0..n_neighbours).step_by(DENSE_CHUNK_SIZE) {
                        if cancelled.load(Ordering::Relaxed) {
                            bail!("GPU distance calculation cancelled");
                        }
                        for neighbour in start..n_neighbours.min(start + DENSE_CHUNK_SIZE) {
                            let idx = if self.diagonal {
                                if row == neighbour {
                                    continue;
                                }
                                square_to_condensed(row.min(neighbour), row.max(neighbour), n_ref)
                            } else if row < n_query {
                                row * n_ref + neighbour
                            } else {
                                neighbour * n_ref + row - n_query
                            };
                            push_heap(
                                heap,
                                SparseJaccard(sample_start + neighbour, distances[idx]),
                                knn,
                            );
                        }
                    }
                    Ok(())
                })?;
            Ok(heaps)
        } else {
            distances
                .par_chunks(DENSE_CHUNK_SIZE)
                .enumerate()
                .try_for_each(|(chunk_idx, chunk)| -> anyhow::Result<()> {
                    if cancelled.load(Ordering::Relaxed) {
                        bail!("GPU distance calculation cancelled");
                    }
                    let (mut i, mut j) = self.dist_pair_indices(chunk_idx * DENSE_CHUNK_SIZE);
                    let mut text = String::with_capacity(chunk.len() * 24);
                    for &distance in chunk {
                        let query_name = query_names[self.tilerange_query.start + i];
                        let ref_name = ref_names[self.tilerange_ref.start + j];
                        if self_mode {
                            writeln!(text, "{query_name}\t{ref_name}\t{distance}")?;
                        } else {
                            writeln!(text, "{ref_name}\t{query_name}\t{distance}")?;
                        }
                        j += 1;
                        if j == n_ref {
                            i += 1;
                            j = if self.diagonal { i + 1 } else { 0 };
                        }
                    }
                    text_tx
                        .send((text, chunk.len()))
                        .context("Distance writer stopped")
                })?;
            Ok(Vec::new())
        }
    }
}

// SHADER_SAFETY: both shaders are compiled without wgpu's runtime checks, so every array
// index must be in range, every loop must end, and no integer division may be by zero.
// Changing a shader, a buffer size, a binding or a dispatch count means rechecking these.
//
// calculate_distances.wgsl
// - Dispatch: exactly tile_workgroups() workgroups, so query_idx < query_n in off-diagonal
//   tiles; in diagonal tiles the search loop stops at query_idx <= ref_n - 1.
// - make_tiles() drops tiles without distances: ref_n >= 1 off the diagonal, >= 2 on it.
//   So workgroups_per_query >= 1 (it divides), and the search loop ends.
// - Sketch reads, query_sketches and ref_sketches: index = sample + bin * bin_stride, with
//   sample < bin_stride (tile range padded to 32) and bin < sketchsize64 * bbits = n_bins.
//   Each binding starts at the k-mer's offset and runs to the end of a buffer of n_kmers *
//   kmer_stride words, so at least kmer_stride = n_bins * bin_stride words remain.
//   kmer_n is 1, so ref_start and query_start never move past the first k-mer.
// - query_shared: SHARED_WORDS = sketchsize64 * bbits whenever use_shared, and both sides
//   have the same sketchsize64 and bbits (is_compatible_with, and tilerange_strides checks
//   bbits against bin_bits). It is never read or written without use_shared.
// - output_dists, completeness, and the kernel's reads of the ref side: only when
//   ref_idx < ref_n. Then dist_idx < n_distances() <= the output buffer, sized for the
//   largest tile. The completeness indices are below n_ref (+ n_query off self mode).
// - kmers: kmer_idx < kmer_n = 1, one element.
// - Divisions: by WORKGROUP_SIZE (>= 1, ensured in get_distances_wgpu), workgroups_per_query
//   (>= 1) and 2. All integers are unsigned, so no signed overflow.
//
// interleave_sketches.wgsl
// - idx < total = n_kmers * n_bins * bin_stride = the interleaved buffer's words.
// - sketch_slice: read only when sample_idx < n_samples, at an index below n_samples *
//   words_per_sample, within this tile range's upload.
// - The grid-stride loop ends: max_tilerange_size() keeps total + one stride within u32.
// - Divisions: bin_stride >= 32; n_bins = sketchsize64 * bbits >= 1 (sketchsize64 > 0 is
//   checked, and bbits equals BIN_BITS or LEGACY_BIN_BITS).

/// Jaccard distances (or ANI), all-vs-all within `ref_sketches` (self mode) or between
/// `query_sketches` and `ref_sketches`, computed tile by tile, with up to
/// MAX_IN_FLIGHT_TILES tiles queued on the GPU. `on_tile` gets every tile's distances as
/// soon as they are read back, in the kernel's dist_idx order within the tile
// TODO: subject to a potential renaming to make everything more uniform and synch with CPU's and CUDA's code, so that it's not a nightmare to support all
pub async fn get_distances_wgpu(
    ref_sketches: &MultiSketch,
    query_sketches: Option<&MultiSketch>, // None: all-vs-all within ref_sketches (self mode)
    dist_type: &DistType,
    inverse_ani: bool, // ANI as 1 - ANI, for kNN ranking
    ref_completeness_vec: Option<&Vec<f64>>,
    query_completeness_vec: Option<&Vec<f64>>, // only read with query_sketches
    completeness_cutoff: f64,
    bin_bits: usize, // BB chosen by the CPU dispatch: BIN_BITS, or LEGACY_BIN_BITS
    gpu_device: Option<usize>, // index in gpu_list(); None: wgpu's choice
    mut on_tile: impl FnMut(&DistTile, &[f32]) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let &DistType::Jaccard(k_idx, _, ani) = dist_type else {
        bail!("The wgpu backend only supports Jaccard distances for now");
    };
    // Self mode is the reference set against itself, as both the query and the ref side
    let self_mode = query_sketches.is_none();
    let query_sketches = query_sketches.unwrap_or(ref_sketches);
    let n_ref = ref_sketches.number_samples_loaded();
    let n_query = query_sketches.number_samples_loaded();
    // No pairs, and wgpu rejects zero-sized buffers
    if n_ref == 0 || n_query == 0 || (self_mode && n_ref < 2) {
        return Ok(());
    }
    ensure!(
        k_idx < ref_sketches.kmer_lengths().len(),
        "k-mer index {k_idx} out of range"
    );
    // Both sets are read with one layout and the same k-mer index
    ensure!(
        ref_sketches.is_compatible_with(query_sketches),
        "Reference and query sketches differ in k-mer lengths, sketch size, hash type or format"
    );

    let instance = create_instance();
    let adapter = select_adapter(&instance, gpu_device).await?;
    let info = adapter.get_info();

    // Ask for the hardware limits rather than the WebGPU defaults, so the tile ranges and
    // workgroup sizes reflect what this device can actually do
    let (device, queue) = adapter
        .request_device(&wgpu::DeviceDescriptor {
            label: Some("sketchlib.rust_gpu"),
            required_limits: adapter.limits(),
            ..Default::default()
        })
        .await
        .context("Failed to get GPU device")?;

    log::info!("Using this GPU: {} ({:?}, {:?})", info.name, info.device_type, info.backend);

    // =============================================
    // SETTING UP DATA!
    // (before the pipeline: the overrides depend on the sketch shape)

    // Here we consult the limits of the user's hardware. TODO: use them for QUERY_LOADERS
    // too (the subgroup/warp size)
    let limits = device.limits();
    let max_workgroups = u64::from(limits.max_compute_workgroups_per_dimension);

    // Workgroup sizes to choose from per tile (see tile_workgroup_size()): whole subgroups,
    // from MIN_WORKGROUP_SIZE (or less, on a device whose maximum is lower) up to the
    // device's maximum
    let max_workgroup_size = limits
        .max_compute_workgroup_size_x
        .min(limits.max_compute_invocations_per_workgroup);
    let subgroup_size = adapter.get_info().subgroup_max_size.clamp(1, max_workgroup_size);
    let largest_workgroup_size = max_workgroup_size / subgroup_size * subgroup_size;
    let smallest_workgroup_size = (MIN_WORKGROUP_SIZE.min(max_workgroup_size).div_ceil(subgroup_size)
        * subgroup_size)
        .min(largest_workgroup_size);
    let workgroup_sizes: Vec<u32> = (smallest_workgroup_size..=largest_workgroup_size)
        .step_by(subgroup_size as usize)
        .collect();
    // Always among workgroup_sizes, so every tile has at least one size that fits
    let default_workgroup_size =
        DEFAULT_WORKGROUP_SIZE.min(max_workgroup_size) / subgroup_size * subgroup_size;
    // Both shaders divide by WORKGROUP_SIZE, unchecked (SHADER_SAFETY)
    ensure!(
        default_workgroup_size > 0,
        "No usable workgroup size: subgroups of {subgroup_size}, device maximum {max_workgroup_size}"
    );

    // Sketches as stored, [sample][k-mer][bin] (the same strides for both sets, as they are
    // compatible)
    let (_, n_bins, words_per_sample) = ref_sketches.get_strides();
    let n_kmers = ref_sketches.kmer_lengths().len();

    // Tiles: tile ranges balanced to at most max_tilerange_size() samples, so that every
    // tile fits this device in one dispatch. Self mode takes the upper triangle of tiles;
    // query vs ref, every pair of tile ranges
    let max_size = max_tilerange_size(&limits, default_workgroup_size, words_per_sample)?;
    let tileranges_query = balanced_tileranges(n_query, max_size);
    let tileranges_ref = if self_mode {
        tileranges_query.clone()
    } else {
        balanced_tileranges(n_ref, max_size)
    };
    let tiles = make_tiles(&tileranges_query, &tileranges_ref, self_mode);
    // Per tile, the workgroup size with the fewest idle invocations, or the default one for
    // every tile
    let tile_workgroup_sizes = tiles
        .iter()
        .map(|tile| {
            if CHOOSE_WORKGROUP_SIZE_PER_TILE {
                tile_workgroup_size(tile, &workgroup_sizes, max_workgroups)
            } else {
                Ok(default_workgroup_size)
            }
        })
        .collect::<anyhow::Result<Vec<u32>>>()?;
    let mut distinct_sizes = tile_workgroup_sizes.clone();
    distinct_sizes.sort_unstable();
    distinct_sizes.dedup();
    log::info!(
        "{} tile(s), from {} query and {} ref tile range(s) of up to {} and {} samples; workgroup sizes {distinct_sizes:?} (subgroups of up to {subgroup_size}, device maximum {max_workgroup_size})",
        tiles.len(),
        tileranges_query.len(),
        tileranges_ref.len(),
        tileranges_query[0].len(),
        tileranges_ref[0].len(),
    );

    // Every query tile range is interleaved with the same strides, and every ref one too
    // (both the same in self mode)
    let query_strides = tilerange_strides(query_sketches, tileranges_query[0].len(), bin_bits)?;
    let ref_strides = tilerange_strides(ref_sketches, tileranges_ref[0].len(), bin_bits)?;

    // Single k-mer (kmer_n = 1): WGSL has no pointer arithmetic, so the selected k-mer's
    // offset goes into the binding. We essentially pass as buffer the vector of k values.
    let kmers = [u32::try_from(ref_sketches.kmer_lengths()[k_idx])?];
    let kmer_offset = |strides: &SketchStrides| -> anyhow::Result<u64> {
        let offset = u64::try_from(k_idx)? * u64::from(strides.kmer_stride) * std::mem::size_of::<u64>() as u64;
        // bin_stride is a multiple of 32 words (256 bytes), which satisfies every adapter
        assert!(
            offset % u64::from(limits.min_storage_buffer_offset_alignment) == 0,
            "k-mer offset of {offset} bytes is not aligned to {}",
            limits.min_storage_buffer_offset_alignment
        );
        Ok(offset)
    };
    let query_kmer_offset = kmer_offset(&query_strides)?;
    let ref_kmer_offset = kmer_offset(&ref_strides)?;

    // As the CPU code, a pair is corrected only when both of its samples have a value. One
    // array holds every ref sample's, then (query vs ref) every query sample's; the tiles
    // index it with their offsets
    let use_completeness =
        ref_completeness_vec.is_some() && (self_mode || query_completeness_vec.is_some());
    let query_completeness_start = if self_mode { 0 } else { n_ref };
    let completeness: Vec<f32> = match ref_completeness_vec {
        Some(ref_cv) if use_completeness => {
            ensure!(
                ref_cv.len() == n_ref,
                "{} completeness values for {n_ref} reference samples",
                ref_cv.len()
            );
            let query_cv: &[f64] = match query_completeness_vec {
                Some(query_cv) if !self_mode => {
                    ensure!(
                        query_cv.len() == n_query,
                        "{} completeness values for {n_query} query samples",
                        query_cv.len()
                    );
                    query_cv
                }
                _ => &[],
            };
            ref_cv.iter().chain(query_cv).map(|&c| c as f32).collect()
        }
        // Never read with USE_COMPLETENESS = false, but the binding must exist
        _ => vec![1.0],
    };

    // Query sketch in workgroup memory if it fits
    // Right now, "query" is also a reference, because we only have all vs all
    let query_words = query_strides.sketchsize64 * query_strides.bbits;
    let query_bytes = u64::from(query_words) * std::mem::size_of::<u64>() as u64;
    let use_shared = query_bytes <= u64::from(limits.max_compute_workgroup_storage_size);
    if !use_shared {
        log::warn!(
            "You are using a sketch size that doesn't allow us to use a memory optimisation for the GPGPU code. This might slow down computation on this device. Reduce sketch size to {} or less for better performance",
            64 * u64::from(limits.max_compute_workgroup_storage_size)
                / (u64::from(query_strides.bbits) * std::mem::size_of::<u64>() as u64)
        );
    }
    log::info!(
        "use_shared={use_shared}: query sketch {query_bytes} bytes, workgroup memory limit {} bytes",
        limits.max_compute_workgroup_storage_size
    );

    // Now we compile the kernel/shader, and prepare to put it as a execution pipeline

    // For embedding at compilation time. Compiled without wgpu's runtime checks (bounds,
    // loop bounding and integer division): see SHADER_SAFETY for why no access, loop or
    // division needs them
    // SAFETY: SHADER_SAFETY, above get_distances_wgpu
    let shader = unsafe {
        device.create_shader_module_trusted(
            wgpu::include_wgsl!("calculate_distances.wgsl"),
            wgpu::ShaderRuntimeChecks::unchecked(),
        )
    };

    // For runtime recompilation, useful for debugging:
    // let shader_source = std::fs::read_to_string("/home/vrbouza/Projects/Miscellaneous/tests_wgpu/sketchlib.rust/src/gpu/calculate_distances.wgsl").expect("Failed to read WGSL shader");
    // let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
    //         label: Some("calculate_distances"),
    //         source: wgpu::ShaderSource::Wgsl(
    //             shader_source.into()
    //         ),
    //     },
    // );

    // The interleaving kernel (interleave_sketches.wgsl)
    // SAFETY: SHADER_SAFETY, above get_distances_wgpu
    let interleave_shader = unsafe {
        device.create_shader_module_trusted(
            wgpu::include_wgsl!("interleave_sketches.wgsl"),
            wgpu::ShaderRuntimeChecks::unchecked(),
        )
    };
    let interleave_pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
        label: Some("interleave_sketches"),
        layout: None,
        module: &interleave_shader,
        entry_point: None,
        compilation_options: wgpu::PipelineCompilationOptions {
            constants: &[("WORKGROUP_SIZE", f64::from(default_workgroup_size))],
            ..Default::default()
        },
        cache: Default::default(),
    });


    // =============================================
    // We've got the device and other preliminary things set up, we now need to set up the data transfer

    let use_input   = wgpu::BufferUsages::STORAGE  | wgpu::BufferUsages::COPY_DST;
    let use_output  = wgpu::BufferUsages::STORAGE  | wgpu::BufferUsages::COPY_SRC;
    let use_staging = wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST;
    let use_uniform = wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST;
    let create_gpu_buffer = |label: &str, size: u64, usage: wgpu::BufferUsages| {
        device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage, mapped_at_creation: false })
    };

    let word_bytes = std::mem::size_of::<u64>() as u64;
    // A tile range as stored, and interleaved (samples padded to bin_stride), per side
    let raw_bytes = |tileranges: &[Range<usize>]| (tileranges[0].len() * words_per_sample) as u64 * word_bytes;
    let interleaved_words = |strides: &SketchStrides| u64::from(strides.kmer_stride) * n_kmers as u64;
    // Sized for the largest tile, and reused by every tile
    let output_bytes = tiles.iter().map(DistTile::n_distances).max().unwrap_or(0) as u64
        * std::mem::size_of::<f32>() as u64;

    // Parameters, written by each tile before its dispatches
    let input_parameters_gpu = create_gpu_buffer("input_parameters_gpu", std::mem::size_of::<DistanceParams>() as u64, use_uniform);
    let interleave_query_params_gpu = create_gpu_buffer("interleave_query_params_gpu", std::mem::size_of::<InterleaveParams>() as u64, use_uniform);

    // The tile's query tile range as stored, and interleaved by interleave_sketches.wgsl.
    // The ref side's are created further down
    let tilerange_query_raw_gpu = create_gpu_buffer("tilerange_query_raw_gpu", raw_bytes(&tileranges_query), use_input);
    let tilerange_query_gpu = create_gpu_buffer("tilerange_query_gpu", interleaved_words(&query_strides) * word_bytes, wgpu::BufferUsages::STORAGE);

    // the k values
    let input_kmers_gpu = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("input_kmers_gpu"),
        contents: bytemuck::cast_slice(&kmers),
        usage: use_input,
    });

    // the completeness, of every sample (tiles index it with their offsets)
    let input_completeness_gpu = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("input_completeness_gpu"),
        contents: bytemuck::cast_slice(&completeness),
        usage: use_input,
    });

    let output_dists_gpu = create_gpu_buffer("output_dists_gpu", output_bytes, use_output);
    // One staging buffer per tile in flight: the CPU reads one while the GPU fills the others
    let n_slots = MAX_IN_FLIGHT_TILES.min(tiles.len());
    let mut free_staging: Vec<wgpu::Buffer> = (0..n_slots)
        .map(|_| create_gpu_buffer("output_dists_staging", output_bytes, use_staging))
        .collect();

    // Interleaving bind groups: raw tile range -> interleaved tile range
    let create_interleave_bind_group = |params: &wgpu::Buffer, raw: &wgpu::Buffer, interleaved: &wgpu::Buffer| {
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &interleave_pipeline.get_bind_group_layout(0),
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: params.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: raw.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: interleaved.as_entire_binding() },
            ],
        })
    };
    let interleave_query_bg = create_interleave_bind_group(&interleave_query_params_gpu, &tilerange_query_raw_gpu, &tilerange_query_gpu);

    // The ref side only exists if some tile compares two tile ranges: always query vs ref,
    // and in self mode only with more than one tile range
    let ref_side: Option<RefSideBuffers> = tiles.iter().any(|tile| !tile.diagonal).then(|| {
        let params = create_gpu_buffer("interleave_ref_params_gpu", std::mem::size_of::<InterleaveParams>() as u64, use_uniform);
        let raw = create_gpu_buffer("tilerange_ref_raw_gpu", raw_bytes(&tileranges_ref), use_input);
        let interleaved = create_gpu_buffer("tilerange_ref_gpu", interleaved_words(&ref_strides) * word_bytes, wgpu::BufferUsages::STORAGE);
        let interleave_bg = create_interleave_bind_group(&params, &raw, &interleaved);
        RefSideBuffers { raw, interleaved, params, interleave_bg }
    });

    // One distance pipeline per workgroup size in use: WGSL fixes the workgroup size when
    // the pipeline is created
    let create_dists_pipeline = |workgroup_size: u32| {
        // WebGPU overrides use f64 representation; for bools 0 is false and anything else true
        // This is slightly (I think) better than uniform buffers, that would be the alternative. I've tried to keep equivalence to CUDA's code, unless it could affect seriously performance, to make it easier to mantain.
        let constants = [
            ("WORKGROUP_SIZE", f64::from(workgroup_size)),
            ("SHARED_WORDS", f64::from(if use_shared { query_words } else { 1 })),
            // Every loader must be inside the workgroup, or some words would never be copied
            ("QUERY_LOADERS", f64::from(QUERY_LOADERS.min(workgroup_size))),
            ("ANI", f64::from(u8::from(ani))),
            ("INVERSE_ANI", f64::from(u8::from(inverse_ani))),
            ("USE_COMPLETENESS", f64::from(u8::from(use_completeness))),
            ("COMPLETENESS_CUTOFF", completeness_cutoff),
        ];
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("calculate_distances"),
            layout: None,
            module: &shader,
            entry_point: None,
            compilation_options: wgpu::PipelineCompilationOptions {
                constants: &constants,
                ..Default::default()
            },
            cache: Default::default(),
        });
        let create_dists_bind_group = |ref_sketches: &wgpu::Buffer, ref_sketches_offset: u64| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: None,
                layout: &pipeline.get_bind_group_layout(0),
                entries: &[
                    wgpu::BindGroupEntry { // Parameters
                        binding: 0,
                        resource: input_parameters_gpu.as_entire_binding()
                    },
                    wgpu::BindGroupEntry { // tilerange_ref's sketches
                        binding: 1,
                        // The host-side pointer arithmetic: start at the selected k-mer
                        resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                            buffer: ref_sketches,
                            offset: ref_sketches_offset, // This is for ONLY Jaccard distances. For when we implement core/acc, we'd need to go over all kmers, but not yet.
                            size: None,
                        }),
                    },
                    wgpu::BindGroupEntry { // output
                        binding: 2,
                        resource: output_dists_gpu.as_entire_binding() },
                    wgpu::BindGroupEntry {// k values
                        binding: 3,
                        resource: input_kmers_gpu.as_entire_binding() },
                    wgpu::BindGroupEntry {// completeness
                        binding: 4,
                        resource: input_completeness_gpu.as_entire_binding() },
                    wgpu::BindGroupEntry { // tilerange_query's sketches, also from the selected k-mer
                        binding: 5,
                        resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                            buffer: &tilerange_query_gpu,
                            offset: query_kmer_offset,
                            size: None,
                        }),
                    },
                ],
            })
        };
        DistsPipeline {
            off_diagonal_bg: ref_side
                .as_ref()
                .map(|ref_side| create_dists_bind_group(&ref_side.interleaved, ref_kmer_offset)),
            // Self mode only: the one tile range, through both bindings
            diagonal_bg: create_dists_bind_group(&tilerange_query_gpu, query_kmer_offset),
            pipeline,
        }
    };
    let dists_pipelines: HashMap<u32, DistsPipeline> = distinct_sizes
        .iter()
        .map(|&size| (size, create_dists_pipeline(size)))
        .collect();

    let interleave_params = |tilerange: &Range<usize>, strides: &SketchStrides| -> anyhow::Result<InterleaveParams> {
        Ok(InterleaveParams {
            n_samples: u32::try_from(tilerange.len())?,
            n_kmers: u32::try_from(n_kmers)?,
            n_bins: u32::try_from(n_bins)?,
            bin_stride: strides.bin_stride,
        })
    };
    // The shader loops over its own invocations, so this stays within the workgroup limit
    let interleave_workgroups = |strides: &SketchStrides| {
        interleaved_words(strides)
            .div_ceil(u64::from(default_workgroup_size))
            .min(max_workgroups) as u32
    };

    // The loop over tiles: up to n_slots tiles queued on the GPU, each handed to on_tile
    // once read back. The queue runs every write, dispatch and copy in submission order, so
    // the GPU buffers are shared
    let mut tiles_left = tiles.iter().zip(&tile_workgroup_sizes);
    let mut in_flight = VecDeque::new();
    loop {
        // Keep the GPU fed
        while !free_staging.is_empty() {
            let Some((tile, &workgroup_size)) = tiles_left.next() else { break };
            let staging = free_staging.pop().unwrap();

            // The ref side, for an off-diagonal tile
            let tile_ref_side = if tile.diagonal {
                None
            } else {
                Some(ref_side.as_ref().context("Off-diagonal tile without ref-side buffers")?)
            };

            // Upload the tile ranges; a diagonal tile has just one
            queue.write_buffer(&tilerange_query_raw_gpu, 0, bytemuck::cast_slice(tilerange_words(query_sketches, &tile.tilerange_query, words_per_sample)));
            queue.write_buffer(&interleave_query_params_gpu, 0, bytemuck::bytes_of(&interleave_params(&tile.tilerange_query, &query_strides)?));
            if let Some(ref_side) = tile_ref_side {
                queue.write_buffer(&ref_side.raw, 0, bytemuck::cast_slice(tilerange_words(ref_sketches, &tile.tilerange_ref, words_per_sample)));
                queue.write_buffer(&ref_side.params, 0, bytemuck::bytes_of(&interleave_params(&tile.tilerange_ref, &ref_strides)?));
            }

            let n_distances = tile.n_distances();
            let params = DistanceParams {
                ref_strides,     // the same as query_strides in self mode, so diagonal tiles can use either
                query_strides,
                ref_n:           u32::try_from(tile.tilerange_ref.len())?,
                query_n:         u32::try_from(tile.tilerange_query.len())?,
                kmer_n:          1, // single k-mer, selected by the binding offset
                dist_n:          u32::try_from(n_distances)?,
                self_comparison: u32::from(tile.diagonal), // bools are not supported in structs to parse them to wgsl
                use_shared:      u32::from(use_shared),
                tilerange_ref_offset:   u32::try_from(tile.tilerange_ref.start)?,
                tilerange_query_offset: u32::try_from(query_completeness_start + tile.tilerange_query.start)?,
            };
            queue.write_buffer(&input_parameters_gpu, 0, bytemuck::bytes_of(&params));

            let mut encoder = device.create_command_encoder(&Default::default());
            {
                let mut pass = encoder.begin_compute_pass(&Default::default());
                // Reorder on the GPU
                pass.set_pipeline(&interleave_pipeline);
                pass.set_bind_group(0, &interleave_query_bg, &[]);
                pass.dispatch_workgroups(interleave_workgroups(&query_strides), 1, 1);
                if let Some(ref_side) = tile_ref_side {
                    pass.set_bind_group(0, &ref_side.interleave_bg, &[]);
                    pass.dispatch_workgroups(interleave_workgroups(&ref_strides), 1, 1);
                }
                // Distances, with this tile's workgroup size
                let dists = &dists_pipelines[&workgroup_size];
                pass.set_pipeline(&dists.pipeline);
                let dists_bg = match tile_ref_side {
                    None => &dists.diagonal_bg,
                    Some(_) => dists
                        .off_diagonal_bg
                        .as_ref()
                        .context("Off-diagonal tile without its bind group")?,
                };
                pass.set_bind_group(0, dists_bg, &[]);
                pass.dispatch_workgroups(u32::try_from(tile_workgroups(tile, workgroup_size)?)?, 1, 1);
            } // THis scope is needed because we need to drop pass. We could also drop pass manually
            // Only this tile's distances go back through its staging/intermediate buffer
            let tile_bytes = (n_distances * std::mem::size_of::<f32>()) as u64;
            encoder.copy_buffer_to_buffer(&output_dists_gpu, 0, &staging, 0, tile_bytes);
            let submission = queue.submit([encoder.finish()]);

            // Mapped once the copy is done; checked when this tile's turn comes
            let (tx, rx) = bounded(1);
            staging.map_async(wgpu::MapMode::Read, ..tile_bytes, move |result| {
                // The receiver is gone if an earlier tile failed
                let _ = tx.send(result);
            });
            in_flight.push_back((tile, staging, tile_bytes, submission, rx));
        }

        // The oldest tile: wait for its submission only, so the later ones keep running
        let Some((tile, staging, tile_bytes, submission, rx)) = in_flight.pop_front() else {
            break;
        };
        device.poll(wgpu::PollType::Wait { submission_index: Some(submission), timeout: None })?;
        rx.recv_async().await??;
        {
            let output_data = staging.get_mapped_range(..tile_bytes)?;
            on_tile(tile, bytemuck::cast_slice(&output_data))?;
        }
        // Back to the pool only after consumption
        staging.unmap();
        free_staging.push(staging);
    }
    Ok(())
}

// Native backends only: with OpenGL too, a GPU would be listed twice
const GPU_BACKENDS: wgpu::Backends = wgpu::Backends::PRIMARY;

// The wgpu instance behind every GPU entry point
fn create_instance() -> wgpu::Instance {
    wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: GPU_BACKENDS,
        // This fills the remaining items with the "..THING" and the thing itself.
        ..wgpu::InstanceDescriptor::new_without_display_handle()
    })
}

// Hardware adapters only: software ones (lavapipe/llvmpipe, WARP) report DeviceType::Cpu
async fn gpu_adapters(instance: &wgpu::Instance) -> Vec<wgpu::Adapter> {
    instance
        .enumerate_adapters(GPU_BACKENDS)
        .await
        .into_iter()
        .filter(|adapter| adapter.get_info().device_type != wgpu::DeviceType::Cpu)
        .collect()
}

// The adapter --gpu N names, by its index in gpu_adapters() (as --list-gpus shows it);
// with --gpu alone, the adapter wgpu prefers for performance, a discrete GPU if any
async fn select_adapter(
    instance: &wgpu::Instance,
    gpu_device: Option<usize>,
) -> anyhow::Result<wgpu::Adapter> {
    match gpu_device {
        Some(index) => {
            let mut adapters = gpu_adapters(instance).await;
            ensure!(
                index < adapters.len(),
                "There is no GPU {index}: `sketchlib dist --list-gpus` lists the {} available",
                adapters.len()
            );
            Ok(adapters.swap_remove(index))
        }
        None => {
            let adapter = instance
                .request_adapter(&wgpu::RequestAdapterOptions {
                    power_preference: wgpu::PowerPreference::HighPerformance,
                    ..Default::default()
                })
                .await
                .context("No GPU adapter found")?;
            // Without a real GPU, wgpu can still offer a software one
            let info = adapter.get_info();
            ensure!(
                info.device_type != wgpu::DeviceType::Cpu,
                "No GPU found, only the software adapter {}",
                info.name
            );
            Ok(adapter)
        }
    }
}

/// The GPUs --gpu N chooses from, one line each, `index: name (type, backend)`, in the
/// order it numbers them
pub fn gpu_list() -> Vec<String> {
    let adapters = pollster::block_on(gpu_adapters(&create_instance()));
    adapters
        .iter()
        .enumerate()
        .map(|(index, adapter)| {
            let info = adapter.get_info();
            format!("{index}: {} ({:?}, {:?})", info.name, info.device_type, info.backend)
        })
        .collect()
}

// Workgroups needed for all-vs-all: each query row of n - q - 1 references gets its
// own workgroups
fn self_dispatch_count(n: u32, workgroup_size: u32) -> u64 {
    (0..n.saturating_sub(1))
        .map(|q| u64::from((n - q - 1).div_ceil(workgroup_size)))
        .sum()
}

// Largest tile range whose tiles each fit this device in one dispatch at workgroup_size. An
// off-diagonal tile is the biggest: size² distances, over ceil(size / workgroup_size)
// workgroups per query row. Each interleaved tile range must also fit a binding and the
// shader's u32 indices
fn max_tilerange_size(
    limits: &wgpu::Limits,
    workgroup_size: u32,
    words_per_sample: usize,
) -> anyhow::Result<usize> {
    let max_binding = (limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size);
    let max_workgroups = u64::from(limits.max_compute_workgroups_per_dimension);
    (2..=MAX_TILERANGE_SIZE)
        .rev()
        .find(|&size| {
            let size = size as u64;
            let tilerange_words = size.div_ceil(32) * 32 * words_per_sample as u64;
            size.div_ceil(u64::from(workgroup_size)) * size <= max_workgroups
                && size * size * std::mem::size_of::<f32>() as u64 <= max_binding
                && tilerange_words * std::mem::size_of::<u64>() as u64 <= max_binding
                // interleave_sketches.wgsl's grid-stride index (idx += workgroups * size) must
                // not wrap around u32: its loop runs without wgpu's loop bounding
                && tilerange_words + max_workgroups * u64::from(workgroup_size)
                    <= u64::from(u32::MAX)
        })
        .context("This device can't fit a tile of two samples")
}

// Tile ranges of at most max_size samples, balanced: ceil(n / max_size) ranges, all the same
// size but the last, which may be smaller
fn balanced_tileranges(n: usize, max_size: usize) -> Vec<Range<usize>> {
    let tilerange_size = n.div_ceil(n.div_ceil(max_size));
    (0..n)
        .step_by(tilerange_size)
        .map(|start| start..n.min(start + tilerange_size))
        .collect()
}

// Tiles in row-major order: in self mode the pairs of tile ranges i <= j (the others
// mirror them), and query vs ref every pair. Tiles without pairs (a tile range of one
// sample against itself) are dropped
fn make_tiles(
    tileranges_query: &[Range<usize>],
    tileranges_ref: &[Range<usize>],
    self_mode: bool,
) -> Vec<DistTile> {
    let mut tiles = Vec::new();
    for (i, tilerange_query) in tileranges_query.iter().enumerate() {
        let first_ref = if self_mode { i } else { 0 };
        for (j, tilerange_ref) in tileranges_ref.iter().enumerate().skip(first_ref) {
            let tile = DistTile {
                tilerange_query: tilerange_query.clone(),
                tilerange_ref: tilerange_ref.clone(),
                diagonal: self_mode && i == j,
            };
            if tile.n_distances() > 0 {
                tiles.push(tile);
            }
        }
    }
    tiles
}

// The words of a tile range as stored
fn tilerange_words<'a>(
    sketches: &'a MultiSketch,
    tilerange: &Range<usize>,
    words_per_sample: usize,
) -> &'a [u64] {
    &sketches.get_sketch_all()[tilerange.start * words_per_sample..tilerange.end * words_per_sample]
}

// Workgroups for one tile
fn tile_workgroups(tile: &DistTile, workgroup_size: u32) -> anyhow::Result<u64> {
    let n_ref = u32::try_from(tile.tilerange_ref.len())?;
    Ok(if tile.diagonal {
        self_dispatch_count(n_ref, workgroup_size)
    } else {
        u64::from(n_ref.div_ceil(workgroup_size)) * tile.tilerange_query.len() as u64
    })
}

// Workgroup size for one tile, among the allowed ones (ascending). Design notes:
//
// - Why per tile: each query row of a tile is covered by whole workgroups, so the end of
//   every row leaves invocations idle: ceil(L / W) * W - L for a row of L references and
//   workgroups of W. Each tile takes the allowed W with the fewest total invocations, which
//   is the one with the fewest idle invocations along the ref axis.
// - Why idle invocations matter: an idle invocation still reaches every workgroupBarrier(),
//   so it holds its slot on the compute unit until its whole workgroup ends. That slot
//   can't run useful work from another workgroup, so idle invocations lower occupancy.
// - Allowed sizes: multiples of the adapter's largest subgroup size, up to the device's
//   maximum workgroup size. The largest subgroup size is a multiple of whatever size the
//   driver picks, so no subgroup is ever left partly filled.
// - Why never below MIN_WORKGROUP_SIZE (128): on its own, "fewest idle invocations" picks
//   tiny workgroups (32 for a diagonal tile of 1,859 samples). But each compute unit also
//   caps how many workgroups it holds at once, whatever their size, and with small
//   workgroups that cap is reached before the unit is full. On NVIDIA (CUDA Programming
//   Guide, compute capabilities), workgroups of 32 reach only 50% occupancy on Hopper and
//   Blackwell (32 blocks x 32 of 2,048 threads per SM) and 33% on Ampere consumer cards
//   (16 x 32 of 1,536). From 128 the cap never binds on any GPU whose limits are documented
//   (Ampere: 16 x 128 = 2,048 >= 1,536). AMD's doesn't bind there either (single-wave
//   workgroups on CDNA; barriers never limit occupancy on RDNA), and Intel and Apple don't
//   publish theirs. wgpu doesn't report these per-unit limits, so the floor is fixed.
// - Ties go to the larger size: fewer workgroups, so fewer copies of the query sketch into
//   workgroup memory, and fewer barriers.
// - Sizes that would need more workgroups than one dispatch allows are skipped. The tile
//   ranges are sized for DEFAULT_WORKGROUP_SIZE (256), so at least one size fits.
// - WGSL fixes the workgroup size when a pipeline is created, so every size in use gets its
//   own pipeline.
// - None of this guarantees full occupancy: registers, and sizes that don't divide the
//   unit's invocation limit (e.g. 3 x 480 = 1,440 of 1,536 on Ada), can still leave slots
//   empty.
// - Only used when CHOOSE_WORKGROUP_SIZE_PER_TILE is on, which it isn't for now (see there).
fn tile_workgroup_size(
    tile: &DistTile,
    workgroup_sizes: &[u32],
    max_workgroups: u64,
) -> anyhow::Result<u32> {
    let mut best: Option<(u64, u32)> = None; // (invocations, workgroup size)
    for &size in workgroup_sizes {
        let workgroups = tile_workgroups(tile, size)?;
        if workgroups > max_workgroups {
            continue;
        }
        let invocations = workgroups * u64::from(size);
        if best.map_or(true, |(fewest, _)| invocations <= fewest) {
            best = Some((invocations, size));
        }
    }
    best.map(|(_, size)| size)
        .context("No workgroup size fits this tile in one dispatch")
}



// The layout interleave_sketches.wgsl produces for each tile range on the GPU.
//
// Originally, the sketches are stored contiguously by sample:
//
//     Sample 0: [A0, A1, A2, A3, ...]
//     Sample 1: [B0, B1, B2, B3, ...]
//     Sample 2: [C0, C1, C2, C3, ...]
//
// The shader transposes them so that samples are the innermost dimension:
//
//     Bin 0: [A0, B0, C0, padding ...]
//     Bin 1: [A1, B1, C1, padding ...]
//     Bin 2: [A2, B2, C2, padding ...]
//     Bin 3: [A3, B3, C3, padding ...]
//
// Each row is padded to a multiple of 32 u64 elements, matching CUDA's
// warpPad() function. The complete layout is [kmer][bin][sample].
//
// WHY?
// In the CUDA distance kernel, each thread in a block compares the same
// query genome against a different reference genome. All threads process
// the same sketch bin at approximately the same time.
//
// By placing the corresponding reference words next to each other in
// memory, neighbouring threads read neighbouring addresses:
//
//     Thread 0 -> A0
//     Thread 1 -> B0
//     Thread 2 -> C0
//
// This allows coalesced memory accesses, reducing the number of memory
// transactions. We preserve this layout in WGSL for compatibility with
// the CUDA implementation, although optimal alignment may differ across
// GPU architectures.
//
// The resulting strides are measured in u64 elements (not bytes):
//
//     sample_stride = 1
//     bin_stride    = the tile-range size, padded to a multiple of 32
//     kmer_stride   = bin_stride * number of words per k-mer sketch
//
// Address of a word:
//     offset = kmer_idx * kmer_stride
//            + bin_idx  * bin_stride
//            + sample_idx * sample_stride

// NOTE TODO: a cool thing would be to make the subgroup/warp size depending on the architecture and make detected, i.e. on the actual GPU you're going to run.

fn tilerange_strides(
    sketches: &MultiSketch,
    tilerange_size: usize,
    bin_bits: usize,
) -> anyhow::Result<SketchStrides> {
    // Sketch size is measured in groups of 64 bins.
    let sketchsize64 = usize::try_from(sketches.sketchsize64)?;
    ensure!(sketchsize64 > 0, "Invalid sketch size");

    // Each k-mer sketch consists of 'sketchsize64 * bbits' u64 words.
    let (_, num_bins, _) = sketches.get_strides();
    ensure!(
        num_bins % sketchsize64 == 0,
        "Sketch word count is not divisible by sketchsize64"
    );
    let bbits = num_bins / sketchsize64;
    ensure!(
        bbits == bin_bits,
        "Sketches have {bbits} bits per bin, but the CPU dispatch expects {bin_bits}"
    );

    // Strides of one tile range
    let bin_stride = tilerange_size.div_ceil(32) * 32;
    let kmer_stride = bin_stride
        .checked_mul(num_bins)
        .context("k-mer stride overflow")?;

    // Convert to the u32 fields used by the WGSL uniform.
    Ok(SketchStrides {
        bin_stride: u32::try_from(bin_stride)?,
        kmer_stride: u32::try_from(kmer_stride)?,
        sample_stride: 1,
        sketchsize64: u32::try_from(sketchsize64)?,
        bbits: u32::try_from(bbits)?,
        _padding: [0; 3],
    })
}
