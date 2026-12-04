// Initial struct declarations
struct SketchStrides {
    bin_stride: u32,     // 4 bytes, offset 0
    kmer_stride: u32,    // 4 bytes, offset 4
    sample_stride: u32,  // 4 bytes, offset 8
    sketchsize64: u32,   // 4 bytes, offset 12
    bbits: u32,          // 4 bytes, offset 16
    _pad0: u32,          // 4 bytes, offset 20
    _pad1: u32,          // 4 bytes, offset 24
    _pad2: u32,          // 4 bytes, offset 28
};

struct DistanceParams {
    ref_strides: SketchStrides,   // 32 bytes, offset 0
    query_strides: SketchStrides, // 32 bytes, offset 32

    ref_n: u32,           // 4 bytes, offset 64
    query_n: u32,         // 4 bytes, offset 68
    kmer_n: u32,          // 4 bytes, offset 72
    dist_n: u32,          // 4 bytes, offset 76
    self_comparison: u32, // 4 bytes, offset 80
    use_shared: u32,      // 4 bytes, offset 84

    tilerange_ref_offset: u32,   // 4 bytes, offset 88: tilerange_ref's first sample in `completeness`
    tilerange_query_offset: u32, // 4 bytes, offset 92: tilerange_query's first sample in `completeness`
};

// Get your bindings
@group(0) @binding(0) var<uniform> params: DistanceParams;
// tilerange_ref's sketches, CUDA's `ref`
@group(0) @binding(1) var<storage, read> ref_sketches: array<vec2<u32>>;
// This storage buffer can be read from and written to
@group(0) @binding(2) var<storage, read_write> output_dists: array<f32>;
// k-mer lengths, CUDA's `const int *kmers`
@group(0) @binding(3) var<storage, read> kmers: array<u32>;
// Completeness of each ref sample, then (query vs ref) of each query sample (only read when
// USE_COMPLETENESS)
@group(0) @binding(4) var<storage, read> completeness: array<f32>;
// tilerange_query's sketches, CUDA's `query` (the same buffer as ref_sketches in a diagonal tile)
@group(0) @binding(5) var<storage, read> query_sketches: array<vec2<u32>>;

// Tells wgpu that this function is a valid compute pipeline entry_point
override WORKGROUP_SIZE: u32 = 256;
// Words of the query sketch held in workgroup memory (1 when it doesn't fit): CUDA's
// shared memory size at launch
override SHARED_WORDS: u32 = 1u;
// Invocations that copy the query into workgroup memory: CUDA's warp_size
override QUERY_LOADERS: u32 = 32u;
// Not in CUDA: CPU-only features
override ANI: bool = false;
// kNN ranks ANI by 1 - ANI, as the CPU code (the CUDA code's inverse_ani)
override INVERSE_ANI: bool = false;
override USE_COMPLETENESS: bool = false;
override COMPLETENESS_CUTOFF: f32 = 0.64;

// CUDA's extern __shared__ uint64_t query_shared[]
var<workgroup> query_shared: array<vec2<u32>, SHARED_WORDS>;


// Specifies the "dimension" of this work group
// It cannot be accessed later! Thus, I define a constant that I can use in the different functions
// The compute attribute defines that this is a compute shader. IF YOU PUT THINGS BETWEEN IT AND @WORKGROUP_SIZE, BAD THINGS HAPPEN!!!
@compute @workgroup_size(WORKGROUP_SIZE, 1, 1)

// NOTE: because I keep forgetting
// CUDA ================ WGSL
// thread -------------- (local) invocation
// warp   -------------- subgroup
// block  -------------- workgroup
// grid   -------------- workgroups
// global thread index - global invocation index


fn main(
    // global_invocation_id specifies our position in the invocation grid
    // builtin is the way of importting special values from the execution environment, normally these workgroup/invocation IDs
    @builtin(global_invocation_id) global_invocation_id: vec3<u32>,
    @builtin(workgroup_id) workgroup_id: vec3<u32>,
    @builtin(local_invocation_id) local_invocation_id: vec3<u32>,
) {
    // Indices within this tile, as CUDA's calculate_dists (dist.cu:175-200)
    var query_idx: u32 = 0u;
    var ref_idx: u32 = 0u;
    var dist_idx: u32 = 0u;
    if (params.self_comparison != 0u) {
        // ALL-vs-ALL (a diagonal tile). This gets "query_idx", which allows you to know which query genome we are processing
        var workgroups_done : u32 = 0;
        loop {
            if (query_idx >= params.ref_n - 1u) { // Suggestion from CHatty to prevent underflows in veeeeeeeery large data sets (should not happen ever... I think?)
                break;
            }

            workgroups_done +=
                (params.ref_n + WORKGROUP_SIZE - 2 - query_idx) / WORKGROUP_SIZE;

            if (workgroups_done > workgroup_id.x) {
                break;
            }
            query_idx++;
        }

        // How many workgroups/blocks are there per query (i.e. share the same query genome in their shared memory)
        let workgroups_per_query : u32 = (params.ref_n + WORKGROUP_SIZE - 2 - query_idx) / WORKGROUP_SIZE;
        // Local ID in the query, starting from zero
        let local_workgroup_idx : u32 = workgroup_id.x - (workgroups_done - workgroups_per_query);
        // What reference genome we are going to calculate the distance against
        ref_idx = query_idx + 1u + local_workgroup_idx * WORKGROUP_SIZE + local_invocation_id.x;
        dist_idx =
            query_idx * (2u * params.ref_n - query_idx - 1u) / 2u
            + (ref_idx - query_idx - 1u);
    } else {
        // QUERY vs REF (an off-diagonal tile): each query row gets its own workgroups
        let workgroups_per_query : u32 = (params.ref_n + WORKGROUP_SIZE - 1u) / WORKGROUP_SIZE;
        query_idx = workgroup_id.x / workgroups_per_query;
        ref_idx = (workgroup_id.x % workgroups_per_query) * WORKGROUP_SIZE + local_invocation_id.x;
        dist_idx = query_idx * params.ref_n + ref_idx;
    }

    // SO that we don't access references that are not there! Invocations past the last
    // reference must still reach every workgroupBarrier(), so no early return
    let valid = ref_idx < params.ref_n;

    // Entries of the flatten vectors where we have the data. Each binding already starts at
    // the selected k-mer of its tile range, as CUDA's `ref + k * kmer_stride`
    var ref_start = ref_idx * params.ref_strides.sample_stride;
    var query_start = query_idx * params.query_strides.sample_stride;
    let query_words = params.query_strides.sketchsize64 * params.query_strides.bbits;

    // Loop over k-mer lengths, as CUDA's calculate_dists. Jaccard runs a single k-mer
    var dist: f32 = 0.0;
    for (var kmer_idx = 0u; kmer_idx < params.kmer_n; kmer_idx++) {
        // Nobody may still be reading the previous k-mer's query (CUDA's block.sync())
        workgroupBarrier();
        // Copy the query sketch into workgroup memory with QUERY_LOADERS invocations
        if (params.use_shared != 0u && local_invocation_id.x < QUERY_LOADERS) {
            for (var w = local_invocation_id.x; w < query_words; w += QUERY_LOADERS) {
                query_shared[w] =
                    query_sketches[query_start + w * params.query_strides.bin_stride];
            }
        }
        // CUDA's barrier.arrive_and_wait()
        workgroupBarrier();

        if (valid) {
            let samebits = count_samebits(ref_start, query_start);
            dist = jaccard_output(
                samebits,
                params.tilerange_query_offset + query_idx,
                params.tilerange_ref_offset + ref_idx,
                kmers[kmer_idx],
            );
        }

        // Move to next k-mer length
        ref_start += params.ref_strides.kmer_stride;
        query_start += params.query_strides.kmer_stride;
    }

    if (valid) {
        output_dists[dist_idx] = dist;
    }
}

// A query word, from workgroup memory or from the storage buffer. CUDA switches
// query_ptr between the two; WGSL can't point at either, so branch on the flag
fn query_word(query_start: u32, bin_index: u32) -> vec2<u32> {
    if (params.use_shared != 0u) {
        return query_shared[bin_index];
    }
    return query_sketches[query_start + bin_index * params.query_strides.bin_stride];
}

// Number of matching bins (CUDA's jaccard_dist() up to the popcount)
fn count_samebits(ref_start: u32, query_start: u32) -> u32 {
    var samebits = 0u;

    for (var i = 0u; i < params.ref_strides.sketchsize64; i++) {
        var bin_index = i * params.ref_strides.bbits;
        var bits = vec2<u32>(0xffffffffu); // all 1s

        for (var j = 0u; j < params.ref_strides.bbits; j++) {
            let ref_word =
                ref_sketches[ref_start + bin_index * params.ref_strides.bin_stride];

            bits &= ~(ref_word ^ query_word(query_start, bin_index));
            bin_index++;
        }

        samebits +=
            countOneBits(bits[0]) + countOneBits(bits[1]);
    }
    return samebits;
}

// jaccard_index_generic() plus the distance/ANI step of the CPU code
fn jaccard_output(samebits: u32, query_idx: u32, ref_idx: u32, kmer: u32) -> f32 {
    // Correction for randomness
    let total_bins = f32(params.ref_strides.sketchsize64 * 64u);
    let expected_random = total_bins / f32(1u << params.ref_strides.bbits);
    let denominator = total_bins - expected_random; // exact in f32
    var jaccard = clamp((f32(samebits) - expected_random) / denominator, 0.0, 1.0);

    var corrected = false;
    if (USE_COMPLETENESS) {
        let c1 = completeness[query_idx];
        let c2 = completeness[ref_idx];
        if (c1 * c2 >= COMPLETENESS_CUTOFF) {
            jaccard = min(jaccard / (c1 * c2 / (c1 + c2 - c1 * c2)), 1.0);
            corrected = true;
        }
    }

    if (ANI) {
        // log(0) is undefined in WGSL; on the CPU ln(0) = -inf ends as max(0, -inf) = 0
        var similarity = 0.0;
        if (jaccard != 0.0) {
            similarity = max(0.0, 1.0 + 1.0 / f32(kmer) * log(2.0 * jaccard / (1.0 + jaccard)));
        }
        if (INVERSE_ANI) {
            return 1.0 - similarity;
        }
        return similarity;
    }
    if (corrected) {
        return 1.0 - jaccard;
    }
    // 1 - J without cancellation: total_bins - samebits is exact
    return clamp((total_bins - f32(samebits)) / denominator, 0.0, 1.0);
}
