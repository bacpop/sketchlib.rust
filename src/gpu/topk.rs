//! Selects kNN candidates from computed GPU tile scores using CUB.
//!
//! Sizes the temporary workspace and runs selection on the tile's CUDA stream.

use super::operations::allocate;
use anyhow::{ensure, Context, Result};
use cuda_async::{device_box::DeviceBox, device_operation::ExecutionContext, error::DeviceError};
use cuda_core::Context as CudaContext;
use std::{
    ffi::{c_char, c_int, c_void, CStr},
    mem, ptr,
};

/// Defines how CUB reads each sample's candidate scores from the tile buffer.
/// Discriminants must match `Layout` in `cub_topk.cu`.
#[repr(i32)]
#[derive(Clone, Copy, Debug, PartialEq)]
enum Layout {
    ReferenceRows = 0,
    QueryColumns = 1,
    DiagonalRows = 2,
}

/// Must match `View` in `cub_topk.cu`. Each call builds a view for workspace
/// sizing or candidate selection.
#[repr(C)]
struct View {
    keys: *const f32,
    width: usize,
    columns: usize,
    samples: usize,
    layout: Layout,
}

extern "C" {
    fn sketchlib_topk_limits(chunk: *mut usize, k: *mut usize);
    fn sketchlib_batched_topk(
        workspace: *mut c_void,
        bytes: *mut usize,
        input: *const View,
        chunks: usize,
        output_width: usize,
        k: c_int,
        segments: c_int,
        keys: *mut f32,
        ids: *mut u32,
        stream: *mut c_void,
    ) -> c_int;
    fn sketchlib_rows_topk(
        workspace: *mut c_void,
        bytes: *mut usize,
        input: *const View,
        rows: usize,
        k: usize,
        keys: *mut f32,
        ids: *mut u32,
        stream: *mut c_void,
    ) -> c_int;
    fn sketchlib_topk_error_string(status: c_int) -> *const c_char;
}

fn check(status: c_int) -> Result<(), DeviceError> {
    if status == 0 {
        return Ok(());
    }
    // CUDA runtime error strings are static and NUL terminated.
    let message = unsafe { CStr::from_ptr(sketchlib_topk_error_string(status)) }.to_string_lossy();
    Err(DeviceError::Internal(format!(
        "CUB tile selection: {message} (runtime error {status})"
    )))
}

/// Chunk width and maximum k compiled into the CUB wrapper
#[derive(Clone, Copy)]
pub(super) struct Limits {
    chunk: usize,
    k: usize,
}

impl Limits {
    /// Read the limits compiled into the CUB wrapper
    pub fn compiled() -> Self {
        let mut limits = Self { chunk: 0, k: 0 };
        unsafe { sketchlib_topk_limits(&mut limits.chunk, &mut limits.k) };
        limits
    }
}

/// Describes the packed kNN candidates, with one row per sample.
/// Off-diagonal tiles store reference rows first, then query rows.
/// Candidate IDs are local to the block containing the neighbour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct CandidateLayout {
    /// Maximum neighbours for each sample after host merge
    pub k: usize,
    /// Number of candidates per reference row
    pub ref_stride: usize,
    /// Number of candidates per query row. Zero for diagonal tiles
    pub query_stride: usize,
    /// Total number of candidate score-ID pairs in the tile output
    pub count: usize,
}

#[derive(Clone, Copy)]
struct Batch {
    chunks: usize,
    segments: c_int,
}

#[derive(Clone, Copy)]
struct Direction {
    layout: Layout,
    rows: usize,
    width: usize,
    k: usize,
    stride: usize,
    batch: Option<Batch>,
}

impl Direction {
    fn new(layout: Layout, rows: usize, width: usize, k: usize, limits: Limits) -> Result<Self> {
        let k = k.min(width);
        let (stride, batch) = if k <= limits.k {
            let chunks = width.div_ceil(limits.chunk);
            let segments = rows
                .checked_mul(chunks)
                .and_then(|n| c_int::try_from(n).ok())
                .context("CUB segment count exceeds int")?;
            // Each discarded candidate has at least k candidates with equal or
            // better scores in its chunk. Keep up to k candidates per chunk for
            // the host merge. The last chunk may contain fewer than k entries.
            let stride = width / limits.chunk * k + (width % limits.chunk).min(k);
            (stride, Some(Batch { chunks, segments }))
        } else {
            // Fall back to selecting from a whole row when k exceeds the
            // batched limit
            (k, None)
        };
        Ok(Self {
            layout,
            rows,
            width,
            k,
            stride,
            batch,
        })
    }

    // A null workspace queries scratch size. Otherwise CUB writes this
    // direction's candidates into the supplied output section on the stream.
    unsafe fn dispatch(
        self,
        workspace: *mut c_void,
        bytes: &mut usize,
        view: &View,
        keys: *mut f32,
        ids: *mut u32,
        stream: *mut c_void,
    ) -> Result<(), DeviceError> {
        let status = unsafe {
            match self.batch {
                Some(batch) => sketchlib_batched_topk(
                    workspace,
                    bytes,
                    view,
                    batch.chunks,
                    self.stride,
                    self.k as c_int,
                    batch.segments,
                    keys,
                    ids,
                    stream,
                ),
                None => sketchlib_rows_topk(
                    workspace, bytes, view, self.rows, self.k, keys, ids, stream,
                ),
            }
        };
        check(status)
    }
}

/// Holds the selection plan, candidate layout, and required CUB workspace size
/// for a tile shape on a specific CUDA device.
#[derive(Clone, Copy)]
pub(super) struct PreparedSelection {
    /// Candidate layout shared with the host merge
    pub layout: CandidateLayout,
    nr: usize,
    nq: usize,
    ref_rows: Option<Direction>,
    query_columns: Option<Direction>,
    scratch_bytes: usize,
}

impl PreparedSelection {
    fn plan(nr: usize, nq: usize, k: usize, diagonal: bool, limits: Limits) -> Result<Self> {
        ensure!(
            nr > 0 && nq > 0 && k > 0,
            "CUB tile dimensions and k must be positive"
        );
        ensure!(
            nr <= u32::MAX as usize && nq <= u32::MAX as usize,
            "CUB block-local IDs exceed u32"
        );
        ensure!(!diagonal || nr == nq, "Diagonal CUB tile must be square");

        // Off-diagonal tiles contribute candidates to both blocks. For a
        // diagonal tile, each sample's row reads every pair involving
        // that sample from the packed upper triangle.
        let ref_rows = if diagonal {
            (nr > 1)
                .then(|| Direction::new(Layout::DiagonalRows, nr, nr - 1, k, limits))
                .transpose()?
        } else {
            Some(Direction::new(Layout::ReferenceRows, nr, nq, k, limits)?)
        };
        let query_columns = (!diagonal)
            .then(|| Direction::new(Layout::QueryColumns, nq, nr, k, limits))
            .transpose()?;
        let ref_stride = ref_rows.map_or(0, |d| d.stride);
        let query_stride = query_columns.map_or(0, |d| d.stride);
        let count = nr
            .checked_mul(ref_stride)
            .and_then(|n| nq.checked_mul(query_stride).and_then(|q| n.checked_add(q)))
            .context("CUB candidate count overflow")?;
        let selection = Self {
            layout: CandidateLayout {
                k,
                ref_stride,
                query_stride,
                count,
            },
            nr,
            nq,
            ref_rows,
            query_columns,
            // Keep a non-null allocation even if CUB reports no scratch
            scratch_bytes: 1,
        };
        selection.device_bytes()?;
        Ok(selection)
    }

    /// Plan selection and query workspace sizes on the selected device
    pub fn new(
        nr: usize,
        nq: usize,
        k: usize,
        diagonal: bool,
        limits: Limits,
        context: &CudaContext,
    ) -> Result<Self> {
        let mut selection = Self::plan(nr, nq, k, diagonal, limits)?;
        // CUB queries may inspect device properties, even with null inputs.
        context.bind_to_thread()?;
        for direction in [selection.ref_rows, selection.query_columns]
            .into_iter()
            .flatten()
        {
            let mut bytes = 0;
            unsafe {
                direction.dispatch(
                    ptr::null_mut(),
                    &mut bytes,
                    &selection.view(direction, ptr::null()),
                    ptr::null_mut(),
                    ptr::null_mut(),
                    ptr::null_mut(),
                )?;
            }
            // Both directions run in order on one stream and reuse the workspace
            selection.scratch_bytes = selection.scratch_bytes.max(bytes);
        }
        selection.device_bytes()?;
        Ok(selection)
    }

    /// Count bytes for the candidate keys, IDs and scratch space
    pub fn device_bytes(self) -> Result<usize> {
        self.layout
            .count
            .checked_mul(mem::size_of::<f32>() + mem::size_of::<u32>())
            .and_then(|n| n.checked_add(self.scratch_bytes))
            .context("GPU selection byte size overflow")
    }

    fn view(self, direction: Direction, keys: *const f32) -> View {
        View {
            keys,
            width: direction.width,
            columns: self.nq,
            samples: self.nr,
            layout: direction.layout,
        }
    }
}

/// Enqueues candidate selection on the tile's CUDA stream and returns device
/// buffers for the selected scores and neighbour IDs.
///
/// # Safety
/// The CUDA context `ctx` must be current on the calling thread. `selection`
/// must have been prepared for that device and the layout of `distances`. The
/// distance buffer must remain valid until selection completes.
pub(super) unsafe fn select(
    ctx: &ExecutionContext,
    distances: &DeviceBox<[f32]>,
    selection: PreparedSelection,
) -> Result<(DeviceBox<[f32]>, DeviceBox<[u32]>), DeviceError> {
    let device_keys = unsafe { allocate::<f32>(ctx, selection.layout.count)? };
    let device_ids = unsafe { allocate::<u32>(ctx, selection.layout.count)? };
    let workspace = unsafe { allocate::<u8>(ctx, selection.scratch_bytes)? };
    let stream = ctx.get_cuda_stream().cu_stream().cast();
    let query_offset = selection.nr * selection.layout.ref_stride;
    for (direction, offset) in [
        (selection.ref_rows, 0),
        (selection.query_columns, query_offset),
    ] {
        if let Some(direction) = direction {
            let mut bytes = selection.scratch_bytes;
            unsafe {
                direction.dispatch(
                    workspace.cu_deviceptr() as *mut c_void,
                    &mut bytes,
                    &selection.view(direction, distances.cu_deviceptr() as *const f32),
                    (device_keys.cu_deviceptr() as *mut f32).add(offset),
                    (device_ids.cu_deviceptr() as *mut u32).add(offset),
                    stream,
                )?;
            }
        }
    }
    Ok((device_keys, device_ids))
}

#[cfg(test)]
mod tests {
    use super::*;
    const LIMITS: Limits = Limits {
        chunk: 8192,
        k: 2048,
    };

    #[test]
    fn candidate_strides_include_chunk_winners_and_row_fallback() {
        for (width, k, expected_stride, expected_segments) in [
            (8192, 50, 50, Some(3)),
            (8193, 50, 51, Some(6)),
            (10000, 50, 100, Some(6)),
            (25000, 50, 200, Some(12)),
            (8193, 2049, 2049, None),
        ] {
            let selection = PreparedSelection::plan(3, width, k, false, LIMITS).unwrap();
            let direction = selection.ref_rows.unwrap();
            assert_eq!(selection.layout.ref_stride, expected_stride);
            assert_eq!(selection.layout.query_stride, 3);
            assert_eq!(selection.layout.count, 3 * expected_stride + width * 3);
            assert_eq!(direction.batch.map(|b| b.segments), expected_segments);
        }
    }

    #[test]
    fn selection_clamps_k_and_excludes_diagonal_self_pairs() {
        let layout = PreparedSelection::plan(7, 7, 50, true, LIMITS)
            .unwrap()
            .layout;
        assert_eq!(
            (layout.ref_stride, layout.query_stride, layout.count),
            (6, 0, 42)
        );
        assert_eq!(
            PreparedSelection::plan(1, 1, 50, true, LIMITS)
                .unwrap()
                .layout
                .count,
            0
        );
        assert!(PreparedSelection::plan(3, 7, 2, true, LIMITS).is_err());
        assert!(PreparedSelection::plan(0, 7, 2, false, LIMITS).is_err());
        assert!(PreparedSelection::plan(3, 7, 0, false, LIMITS).is_err());
    }

    #[test]
    fn planning_rejects_overflows_before_workspace_queries() {
        assert!(PreparedSelection::plan(u32::MAX as usize, 8193, 2048, false, LIMITS).is_err());
        assert!(PreparedSelection::plan(
            u32::MAX as usize,
            u32::MAX as usize,
            u32::MAX as usize,
            false,
            LIMITS,
        )
        .is_err());
    }
}
