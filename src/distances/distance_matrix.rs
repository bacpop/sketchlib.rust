//! Functions and traits for calculating and storing distances
use std::cmp::Ordering;
use std::fmt;

// use ordered_float::NotNan;

use crate::sketch::multisketch::MultiSketch;

/// Index `k` in long form for ref vs ref sample pair `(i, j)` in a square
/// matrix of size `n × n`, packing the strict upper triangle (`i < j`) row by row
#[inline(always)]
pub fn square_to_condensed(i: usize, j: usize, n: usize) -> usize {
    debug_assert!(j > i);
    n * i - ((i * (i + 1)) >> 1) + j - 1 - i
}

/// Index `k` in long form for ref vs query sample pair `(i, j)` in a
/// rectangular matrix with `n` query columns, storing all pairs row by row
#[inline(always)]
pub fn ref_query_index(i: usize, j: usize, n: usize) -> usize {
    debug_assert!(j > i);
    i * n + j
}

/// Indices `(i, j)` in a rectangular ref vs query matrix with `n` query
/// columns, given the row-major index `k` in long form
#[inline(always)]
#[cfg_attr(feature = "gpu", cuda_device::device)]
pub fn calc_query_indices(k: usize, n: usize) -> (usize, usize) {
    let i = k / n;
    let j = k % n;
    debug_assert!(j < n);
    (i, j)
}

/// Column `j` in an `n × n` square matrix, given the index `k` in the row-major
/// strict upper triangle (`i < j`) and the row `i` from [`calc_row_idx`]
#[inline(always)]
#[cfg_attr(feature = "gpu", cuda_device::device)]
pub fn calc_col_idx(k: usize, i: usize, n: usize) -> usize {
    debug_assert!(i < n);
    let k_i64 = k as i64;
    let i_i64 = i as i64;
    let n_i64 = n as i64;
    (k_i64 + i_i64 + 1 - n_i64 * (n_i64 - 1) / 2 + (n_i64 - i_i64) * ((n_i64 - i_i64) - 1) / 2)
        as usize
}

/// Row `i` in an `n × n` square matrix, given the index `k` in the row-major
/// strict upper triangle (`i < j`)
#[cfg_attr(not(feature = "gpu"), inline(always))]
#[cfg_attr(feature = "gpu", cuda_device::device)]
pub fn calc_row_idx(k: usize, n: usize) -> usize {
    let k_i64 = k as i64;
    let n_i64 = n as i64;
    n - 2
        - (((-8 * k_i64 + 4 * n_i64 * (n_i64 - 1) - 7) as f64).sqrt() / 2.0 - 0.5).floor() as usize
}

#[inline(always)]
fn triangular_n_diag(x: usize) -> usize {
    x * (x + 1) / 2
}

/// Index where row `i` begins in the packed upper triangle of an `n × n`
/// matrix, including the diagonal. For `i == n`, returns the total length.
#[inline(always)]
fn row_start_inclusive(i: usize, n: usize) -> usize {
    triangular_n_diag(n) - triangular_n_diag(n - i)
}

/// Row `i` in an `n × n` square matrix, given the index `k` in the row-major
/// upper triangle, including the diagonal (`i <= j`)
#[inline(always)]
pub fn calc_row_idx_diag(k: usize, n: usize) -> usize {
    debug_assert!(k < triangular_n_diag(n));
    let n64 = n as i64;

    let a = 2 * n64 + 1;
    let d = a * a - 8 * (k as i64);

    // Invert the row-start formula. Rounding the square root up keeps the
    // last index of a row from spilling into the next row.
    let sqrt_floor = d.isqrt();
    let sqrt_ceil = sqrt_floor + i64::from(sqrt_floor * sqrt_floor != d);

    ((a - sqrt_ceil) / 2) as usize
}

/// Column `j` in an `n × n` square matrix, given the index `k` in the row-major
/// upper triangle, including the diagonal (`i <= j`), and the row `i` from
/// [`calc_row_idx_diag`]
#[inline(always)]
pub fn calc_col_idx_diag(k: usize, i: usize, n: usize) -> usize {
    debug_assert!(i < n);

    let start = row_start_inclusive(i, n);
    let end = row_start_inclusive(i + 1, n);
    debug_assert!(start <= k && k < end);

    i + k - start
}

/// Types of distance, single k-mer (Jaccard) or multi-k (core/accessory)
#[derive(Copy, Clone, PartialEq, PartialOrd)]
pub enum DistType {
    /// Jaccard distance (k-mer index, k-mer size, ANI on/off)
    Jaccard(usize, f64, bool),
    /// Core and accessory distances
    CoreAcc,
}

impl fmt::Display for DistType {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match *self {
            DistType::CoreAcc => write!(f, "Distances: core/accessory regression"),
            DistType::Jaccard(_, k, ani) => {
                let k = k as usize;
                if ani {
                    write!(f, "Distances: ANI at k={k}")
                } else {
                    write!(f, "Distances: Jaccard distances at k={k}")
                }
            }
        }
    }
}

/// Metadata shared by all distance matrices
pub trait Distances<'a> {
    /// Distance type
    fn jaccard(&self) -> &DistType;

    /// Whether calculating ANI
    fn ani(&self) -> bool {
        match self.jaccard() {
            DistType::Jaccard(_, _, ani_on) => *ani_on,
            _ => false,
        }
    }

    /// If calcualting Jaccard distances, the index of the k-mer, and the k-mer as a float
    fn k_vals(&self) -> Option<(usize, f64)> {
        match self.jaccard() {
            DistType::Jaccard(k_idx, k_val, _) => Some((*k_idx, *k_val)),
            _ => None,
        }
    }

    /// Number of distance columns in the output
    fn n_dist_cols(&self) -> usize {
        match self.jaccard() {
            DistType::CoreAcc => 2,
            DistType::Jaccard(_, _, _) => 1,
        }
    }

    /// Names of the sketch files in the distance matrix
    fn sketch_names(sketches: &'a MultiSketch) -> Vec<&'a str> {
        let n_samples = sketches.number_samples_loaded();
        let mut names = Vec::with_capacity(n_samples);
        for idx in 0..n_samples {
            names.push(sketches.sketch_name(idx));
        }
        names
    }

    /// The number of reference and query (if set) samples
    fn n_samples(&self) -> (usize, Option<usize>);

    /// The (rows, columns) of the underlying data (C-order/row-major)
    fn shape(&self) -> (usize, usize);
}

/// A dense distance matrix in long form, which can represent ref vs ref
/// or ref vs query depending on whether `query_names` is set
pub struct DistanceMatrix<'a> {
    n_distances: usize,
    jaccard: DistType,
    distances: Vec<f32>,
    ref_names: Vec<&'a str>,
    query_names: Option<Vec<&'a str>>,
}

impl<'a> DistanceMatrix<'a> {
    /// Create a new distance matrix for the given [`MultiSketch`] objects
    /// with the parameters set by the [`DistType`]
    pub fn new(
        ref_sketches: &'a MultiSketch,
        query_sketches: Option<&'a MultiSketch>,
        jaccard: DistType,
    ) -> Self {
        let n_distances;
        let query_names = if let Some(query) = query_sketches {
            n_distances = ref_sketches.number_samples_loaded() * query.number_samples_loaded();
            Some(Self::sketch_names(query))
        } else {
            n_distances = ref_sketches.number_samples_loaded()
                * (ref_sketches.number_samples_loaded() - 1)
                / 2;
            None
        };

        // Pre-allocate distances
        let mut distances = vec![0.0; n_distances];
        if jaccard == DistType::CoreAcc {
            distances.append(&mut vec![0.0; n_distances]);
        }

        Self {
            n_distances,
            distances,
            ref_names: Self::sketch_names(ref_sketches),
            query_names,
            jaccard,
        }
    }

    /// Reference to the underlying distances. User needs to deal with shape
    pub fn dists_as_ref(&self) -> &Vec<f32> {
        &self.distances
    }

    /// Reference to the underlying distances which can be written to (typically used for parallel construction)
    pub fn dists_mut(&mut self) -> &mut Vec<f32> {
        &mut self.distances
    }

    /// Iterates over the distances as `(primary, accessory)` pairs.
    ///
    /// The second element is `Some` only for [`DistType::CoreAcc`] matrices
    /// (interleaved core/accessory pairs written by `self_dists_all`/`cross_dists_all`);
    /// `None` for Jaccard/ANI matrices, where each entry is a single value. Iteration
    /// order matches the row-major order used by `Display` (ref-outer, query- or
    /// ref-inner — see `self_dists_all`/`cross_dists_all` docs).
    pub fn dists_iter(&self) -> Box<dyn Iterator<Item = (f32, Option<f32>)> + '_> {
        if self.jaccard == DistType::CoreAcc {
            Box::new(
                self.distances
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|pair| (pair[0], Some(pair[1]))),
            )
        } else {
            Box::new(self.distances.iter().copied().map(|d| (d, None)))
        }
    }
}

impl<'a> Distances<'a> for DistanceMatrix<'a> {
    fn jaccard(&self) -> &DistType {
        &self.jaccard
    }

    fn n_samples(&self) -> (usize, Option<usize>) {
        (
            self.ref_names.len(),
            self.query_names.as_ref().map(|q_names| q_names.len()),
        )
    }

    fn shape(&self) -> (usize, usize) {
        (self.n_distances, self.n_dist_cols())
    }
}

impl fmt::Display for DistanceMatrix<'_> {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let mut dist_idx = 0;
        if let Some(queries) = &self.query_names {
            for ref_name in &self.ref_names {
                for query_name in queries {
                    write!(f, "{ref_name}\t{query_name}\t{}", self.distances[dist_idx])?;
                    if self.jaccard == DistType::CoreAcc {
                        write!(f, "\t{}", self.distances[dist_idx + 1])?;
                        dist_idx += 1;
                    }
                    writeln!(f)?;
                    dist_idx += 1;
                }
            }
        } else {
            for (i, ref_name) in self.ref_names.iter().enumerate() {
                for j in (i + 1)..self.ref_names.len() {
                    write!(
                        f,
                        "{ref_name}\t{}\t{}",
                        self.ref_names[j], self.distances[dist_idx]
                    )?;
                    if self.jaccard == DistType::CoreAcc {
                        write!(f, "\t{}", self.distances[dist_idx + 1])?;
                        dist_idx += 1;
                    }
                    writeln!(f)?;
                    dist_idx += 1;
                }
            }
        }
        Ok(())
    }
}

/// Sparse distance struct which contains the index of the query sample
/// and the Jaccard/ANI distance
#[derive(Debug, Clone)]
pub struct SparseJaccard(pub usize, pub f32);
impl Ord for SparseJaccard {
    fn cmp(&self, other: &Self) -> Ordering {
        self.1.partial_cmp(&other.1).unwrap()
        // Could also use
        /*
        NotNan::new(other.1)
            .unwrap()
            .cmp(&NotNan::new(self.1).unwrap())
        */
    }
}
impl PartialOrd for SparseJaccard {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for SparseJaccard {
    fn eq(&self, other: &Self) -> bool {
        self.1 == other.1
    }
}
impl Eq for SparseJaccard {}

/// Sparse distance struct for a single distance entry which contains the
/// index of the query sample and the core and accessory distances.

// TODO: could either change the field to compare on, or add Euclidean dists
#[derive(Debug, Clone)]
pub struct SparseCoreAcc(pub usize, pub f32, pub f32);

impl Ord for SparseCoreAcc {
    fn cmp(&self, other: &Self) -> Ordering {
        self.1.partial_cmp(&other.1).unwrap()
        // Could also use
        /*
        NotNan::new(self.1)
            .unwrap()
            .cmp(&NotNan::new(other.1).unwrap())
        */
    }
}
impl PartialOrd for SparseCoreAcc {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for SparseCoreAcc {
    fn eq(&self, other: &Self) -> bool {
        self.1 == other.1
    }
}
impl Eq for SparseCoreAcc {}

/// Underlying distance objects for sparse distances which wrap distance and
/// query index for both types of distance
pub enum DistVec {
    /// Jaccard distances (and index)
    Jaccard(Vec<SparseJaccard>),
    /// Core-accessory distances (and index)
    CoreAcc(Vec<SparseCoreAcc>),
}

/// A sparse distance matrix with a maximum of `knn` distances for each sample.
///
/// In self-query mode (one database), `query_names` is `None` and `ref_names` is
/// used for both row iteration and column index lookup.
///
/// In cross-query mode (two databases), `query_names` holds the query genome names
/// (one per row) and `ref_names` holds the reference genome names (indexed by
/// the stored neighbour index inside each distance item).
pub struct SparseDistanceMatrix<'a> {
    /// Total number of distances
    pub n_distances: usize,
    /// Maximum number of distances kept per sample: k smallest distances
    pub knn: usize,
    jaccard: DistType,
    distances: DistVec,
    /// Reference genome names — used as column labels (neighbour index lookup)
    ref_names: Vec<&'a str>,
    /// Query genome names — used as row labels in cross-query mode (`None` in self-query mode)
    query_names: Option<Vec<&'a str>>,
}

impl<'a> SparseDistanceMatrix<'a> {
    /// Self-query constructor: one database, rows and columns are the same set.
    pub fn new(ref_sketches: &'a MultiSketch, knn: usize, jaccard: DistType) -> Self {
        let n_distances = ref_sketches.number_samples_loaded() * knn;

        let distances = match jaccard {
            DistType::CoreAcc => DistVec::CoreAcc(vec![SparseCoreAcc(0, 0.0, 0.0); n_distances]),
            DistType::Jaccard(_, _, _) => {
                DistVec::Jaccard(vec![SparseJaccard(0, 0.0); n_distances])
            }
        };

        Self {
            n_distances,
            knn,
            jaccard,
            distances,
            ref_names: Self::sketch_names(ref_sketches),
            query_names: None,
        }
    }

    /// Cross-query constructor: two databases.
    /// Rows are query genomes; column indices index into the reference genome list.
    pub fn new_cross_query(
        ref_sketches: &'a MultiSketch,
        query_sketches: &'a MultiSketch,
        knn: usize,
        jaccard: DistType,
    ) -> Self {
        let n_query = query_sketches.number_samples_loaded();
        let n_distances = n_query * knn;

        let distances = match jaccard {
            DistType::CoreAcc => DistVec::CoreAcc(vec![SparseCoreAcc(0, 0.0, 0.0); n_distances]),
            DistType::Jaccard(_, _, _) => {
                DistVec::Jaccard(vec![SparseJaccard(0, 0.0); n_distances])
            }
        };

        Self {
            n_distances,
            knn,
            jaccard,
            distances,
            ref_names: Self::sketch_names(ref_sketches),
            query_names: Some(Self::sketch_names(query_sketches)),
        }
    }

    /// Reference/borrow of underlying distance storage
    pub fn dists_as_ref(&self) -> &DistVec {
        &self.distances
    }

    /// Mutable reference to the underlying distance storage
    pub fn dists_mut(&mut self) -> &mut DistVec {
        &mut self.distances
    }
}

impl<'a> Distances<'a> for SparseDistanceMatrix<'a> {
    fn jaccard(&self) -> &DistType {
        &self.jaccard
    }

    fn n_samples(&self) -> (usize, Option<usize>) {
        (
            self.ref_names.len(),
            self.query_names.as_ref().map(|q_names| q_names.len()),
        )
    }

    fn shape(&self) -> (usize, usize) {
        (self.n_distances, self.knn)
    }
}

impl fmt::Display for SparseDistanceMatrix<'_> {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        // In cross-query mode use query genome names as row labels;
        // in self-query mode fall back to ref_names.
        let query_names = self.query_names.as_deref().unwrap_or(&self.ref_names);
        let mut row_name_iter = query_names.iter();
        let mut row_name = row_name_iter.next().unwrap();
        let mut k = 0;
        match &self.distances {
            DistVec::Jaccard(dists) => {
                for dist_item in dists {
                    k += 1;
                    if k > self.knn {
                        row_name = row_name_iter.next().unwrap();
                        k = 1;
                    }
                    // dist_item.0 is always an index into ref_names
                    let col_name = self.ref_names[dist_item.0];
                    // Padding entries (dist == 1.0, col == row) are skipped
                    if dist_item.1 < 1.0_f32 || col_name != *row_name {
                        writeln!(f, "{row_name}\t{col_name}\t{}", dist_item.1)?;
                    }
                }
            }
            DistVec::CoreAcc(dists) => {
                for dist_item in dists {
                    k += 1;
                    if k > self.knn {
                        row_name = row_name_iter.next().unwrap();
                        k = 1;
                    }
                    writeln!(
                        f,
                        "{row_name}\t{}\t{}\t{}",
                        self.ref_names[dist_item.0], dist_item.1, dist_item.2,
                    )?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{calc_col_idx_diag, calc_row_idx_diag};

    #[test]
    fn diagonal_tile_indices_match_row_major_order() {
        for n in 1..=64 {
            let expected_tiles = (0..n).flat_map(|row| (row..n).map(move |col| (row, col)));
            for (k, (expected_row, expected_col)) in expected_tiles.enumerate() {
                let row = calc_row_idx_diag(k, n);
                assert_eq!(row, expected_row, "row for tile {k} in a {n}×{n} matrix");

                let col = calc_col_idx_diag(k, row, n);
                assert_eq!(col, expected_col, "column for tile {k} in a {n}×{n} matrix");
            }
        }
    }
}
