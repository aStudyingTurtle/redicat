//! High-performance sparse matrix utilities shared across REDICAT

use crate::core::error::{RedicatError, Result};
use itertools::Itertools;
use nalgebra_sparse::ops::serial::spadd_csr_prealloc;
use nalgebra_sparse::ops::Op;
use nalgebra_sparse::{CooMatrix, CsrMatrix};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

pub struct SparseOps;

/// Reusable old-column -> new-column mapping for one site filter. Dense maps
/// avoid hashing each nonzero; sparse maps avoid O(ncols) scratch for wide,
/// sparsely selected matrices. The public filtering API retains last-wins
/// duplicate-index and out-of-range-index behavior.
pub(crate) struct ColumnSelection {
    mapping: ColumnMapping,
    ncols: usize,
}

enum ColumnMapping {
    Dense(Vec<usize>),
    Sparse(FxHashMap<usize, usize>),
}

impl ColumnSelection {
    pub(crate) fn new(old_ncols: usize, keep: &[usize]) -> Self {
        const MAX_DENSE_BYTES: usize = 64 * 1024 * 1024;
        let dense = old_ncols <= MAX_DENSE_BYTES / std::mem::size_of::<usize>()
            && old_ncols <= keep.len().saturating_mul(16)
            && keep.iter().all(|&col| col < old_ncols);
        let mapping = if dense {
            let mut map = vec![usize::MAX; old_ncols];
            for (new, &old) in keep.iter().enumerate() {
                map[old] = new;
            }
            ColumnMapping::Dense(map)
        } else {
            ColumnMapping::Sparse(keep.iter().enumerate().map(|(new, &old)| (old, new)).collect())
        };
        Self { mapping, ncols: keep.len() }
    }

    fn get(&self, col: usize) -> Option<usize> {
        match &self.mapping {
            ColumnMapping::Dense(map) => map.get(col).copied().filter(|&idx| idx != usize::MAX),
            ColumnMapping::Sparse(map) => map.get(&col).copied(),
        }
    }

    pub(crate) fn filter(&self, matrix: &CsrMatrix<u32>) -> Result<CsrMatrix<u32>> {
        if self.ncols == 0 {
            return Ok(CsrMatrix::zeros(matrix.nrows(), 0));
        }
        let mut offsets = Vec::with_capacity(matrix.nrows() + 1);
        let mut columns = Vec::new();
        let mut values = Vec::new();
        offsets.push(0);
        for row in matrix.row_iter() {
            for (&old, &value) in row.col_indices().iter().zip(row.values()) {
                if let Some(new) = self.get(old) {
                    columns.push(new);
                    values.push(value);
                }
            }
            offsets.push(columns.len());
        }
        CsrMatrix::try_from_csr_data(matrix.nrows(), self.ncols, offsets, columns, values)
            .map_err(|e| RedicatError::SparseMatrix(format!("Failed to create filtered matrix: {:?}", e)))
    }
}

// Bound the dense scratch arrays used by one column-sum operation. A single
// accumulator is unavoidable when a result vector alone exceeds this budget.
const COL_SUM_WORKSPACE_BYTES: usize = 64 * 1024 * 1024;
const MIN_PARALLEL_COL_SUM_NNZ: usize = 32_768;

fn col_sum_partitions(ncols: usize, nnz: usize, threads: usize) -> usize {
    let bytes_per_accumulator = ncols.saturating_mul(std::mem::size_of::<u64>()).max(1);
    let memory_limit = (COL_SUM_WORKSPACE_BYTES / bytes_per_accumulator).max(1);
    let work_limit = (nnz / MIN_PARALLEL_COL_SUM_NNZ).max(1);
    threads.max(1).min(memory_limit).min(work_limit)
}

impl SparseOps {
    /// Create CSR matrix from COO format using nalgebra_sparse native conversion
    pub fn from_triplets_u32(
        nrows: usize,
        ncols: usize,
        triplets: Vec<(usize, usize, u32)>,
    ) -> Result<CsrMatrix<u32>> {
        if nrows == 0 || ncols == 0 {
            return Ok(CsrMatrix::zeros(nrows, ncols));
        }

        if triplets.is_empty() {
            return Ok(CsrMatrix::zeros(nrows, ncols));
        }

        // Validate indices
        for &(row, col, _) in &triplets {
            if row >= nrows || col >= ncols {
                return Err(RedicatError::InvalidInput(format!(
                    "Index ({}, {}) exceeds matrix dimensions ({}, {})",
                    row, col, nrows, ncols
                )));
            }
        }

        // Use COO format first, then convert to CSR using native nalgebra_sparse
        let (row_indices, col_indices, values): (Vec<_>, Vec<_>, Vec<_>) =
            triplets.into_iter().multiunzip();

        let coo = CooMatrix::try_from_triplets(nrows, ncols, row_indices, col_indices, values)
            .map_err(|e| RedicatError::SparseMatrix(format!("COO creation failed: {:?}", e)))?;

        // Use native conversion from COO to CSR
        let csr = CsrMatrix::from(&coo);
        Ok(csr)
    }

    /// Create CSR matrix from triplets with u8 values
    pub fn from_triplets(
        nrows: usize,
        ncols: usize,
        triplets: Vec<(usize, usize, u8)>,
    ) -> Result<CsrMatrix<u8>> {
        if nrows == 0 || ncols == 0 {
            return Ok(CsrMatrix::zeros(nrows, ncols));
        }

        if triplets.is_empty() {
            return Ok(CsrMatrix::zeros(nrows, ncols));
        }

        let (row_indices, col_indices, values): (Vec<_>, Vec<_>, Vec<_>) =
            triplets.into_iter().multiunzip();

        let coo = CooMatrix::try_from_triplets(nrows, ncols, row_indices, col_indices, values)
            .map_err(|e| RedicatError::SparseMatrix(format!("COO creation failed: {:?}", e)))?;

        Ok(CsrMatrix::from(&coo))
    }

    /// Highly optimized matrix addition using nalgebra_sparse's spadd operation
    pub fn add_matrices(a: &CsrMatrix<u32>, b: &CsrMatrix<u32>) -> Result<CsrMatrix<u32>> {
        if a.nrows() != b.nrows() || a.ncols() != b.ncols() {
            return Err(RedicatError::DimensionMismatch {
                expected: format!("{}×{}", a.nrows(), a.ncols()),
                actual: format!("{}×{}", b.nrows(), b.ncols()),
            });
        }

        // Use nalgebra_sparse's native sparse addition pattern computation
        let pattern = nalgebra_sparse::ops::serial::spadd_pattern(a.pattern(), b.pattern());

        // Pre-allocate result matrix with computed pattern
        let mut result =
            CsrMatrix::try_from_pattern_and_values(pattern.clone(), vec![0u32; pattern.nnz()])
                .map_err(|e| {
                    RedicatError::SparseMatrix(format!("Failed to create result matrix: {:?}", e))
                })?;

        // Use native sparse addition operation with correct API
        // API signature: spadd_csr_prealloc(beta, C, alpha, Op<A>)
        spadd_csr_prealloc(1u32, &mut result, 1u32, Op::NoOp(a))
            .map_err(|e| RedicatError::SparseMatrix(format!("Sparse addition failed: {:?}", e)))?;

        spadd_csr_prealloc(1u32, &mut result, 1u32, Op::NoOp(b))
            .map_err(|e| RedicatError::SparseMatrix(format!("Sparse addition failed: {:?}", e)))?;

        Ok(result)
    }

    /// Sum multiple sparse matrices into a single result using a single-allocation
    /// fold strategy optimized for ≤8 matrices.
    ///
    /// Instead of the previous tree-reduction that cloned every matrix at each
    /// level, this implementation:
    /// 1. Computes the *union* sparsity pattern across all input matrices.
    /// 2. Allocates **one** result matrix with that pattern (values zeroed).
    /// 3. Folds each input matrix into the result via `spadd_csr_prealloc`
    ///    which writes directly into the pre-allocated buffer — zero additional
    ///    matrix allocations.
    ///
    /// For the typical call-pipeline case (≤8 base-count layers) this reduces
    /// peak transient memory from O(n) matrix copies to exactly 1 matrix.
    pub fn parallel_sum_matrices(matrices: &[&CsrMatrix<u32>]) -> Result<CsrMatrix<u32>> {
        if matrices.is_empty() {
            return Err(RedicatError::EmptyData("No matrices to sum".to_string()));
        }

        if matrices.len() == 1 {
            return Ok(matrices[0].clone());
        }

        // Verify all matrices have the same dimensions
        let (nrows, ncols) = (matrices[0].nrows(), matrices[0].ncols());
        for matrix in matrices.iter().skip(1) {
            if matrix.nrows() != nrows || matrix.ncols() != ncols {
                return Err(RedicatError::DimensionMismatch {
                    expected: format!("{}×{}", nrows, ncols),
                    actual: format!("{}×{}", matrix.nrows(), matrix.ncols()),
                });
            }
        }

        // Matching patterns need no union construction or sparse scatter.
        // Keep ordinary u32 addition (including debug overflow checks), input
        // order, and every explicitly stored zero exactly as in spadd.
        if matrices.len() <= 8
            && matrices.iter().skip(1).all(|m| m.pattern() == matrices[0].pattern())
        {
            let sum_at = |i: usize| {
                let mut value = 0u32;
                for matrix in matrices {
                    value += matrix.values()[i];
                }
                value
            };
            let nnz = matrices[0].nnz();
            let values = if nnz >= 32_768 {
                (0..nnz).into_par_iter().map(sum_at).collect()
            } else {
                (0..nnz).map(sum_at).collect()
            };
            return CsrMatrix::try_from_pattern_and_values(matrices[0].pattern().clone(), values)
                .map_err(|e| RedicatError::SparseMatrix(format!("Failed to create result matrix: {:?}", e)));
        }

        // Compute union sparsity pattern by folding spadd_pattern across all inputs.
        let mut union_pattern = matrices[0].pattern().clone();
        for matrix in matrices.iter().skip(1) {
            union_pattern =
                nalgebra_sparse::ops::serial::spadd_pattern(&union_pattern, matrix.pattern());
        }

        // Allocate the single result matrix with the union pattern, all zeros.
        let nnz = union_pattern.nnz();
        let mut result =
            CsrMatrix::try_from_pattern_and_values(union_pattern, vec![0u32; nnz]).map_err(
                |e| RedicatError::SparseMatrix(format!("Failed to create result matrix: {:?}", e)),
            )?;

        // Fold each input into the result in-place.
        for matrix in matrices {
            spadd_csr_prealloc(1u32, &mut result, 1u32, Op::NoOp(*matrix)).map_err(|e| {
                RedicatError::SparseMatrix(format!("Sparse addition failed: {:?}", e))
            })?;
        }

        Ok(result)
    }

    /// Optimized column filtering using sparsity pattern operations
    pub fn filter_columns_u32(
        matrix: &CsrMatrix<u32>,
        keep_indices: &[usize],
    ) -> Result<CsrMatrix<u32>> {
        ColumnSelection::new(matrix.ncols(), keep_indices).filter(matrix)
    }

    /// Optimized row sums using native CSR structure access
    pub fn compute_row_sums(matrix: &CsrMatrix<u32>) -> Vec<u32> {
        (0..matrix.nrows())
            .into_par_iter()
            .map(|row_idx| {
                let row = matrix.row(row_idx);
                row.values()
                    .iter()
                    .fold(0u64, |acc, &val| acc.saturating_add(val as u64))
                    .min(u32::MAX as u64) as u32
            })
            .collect()
    }

    /// Row sums restricted to the columns flagged by `mask`
    pub fn compute_masked_row_sums(matrix: &CsrMatrix<u32>, mask: &[bool]) -> Vec<u32> {
        let mask_len = mask.len();
        if matrix.ncols() != mask_len {
            return vec![0; matrix.nrows()];
        }

        (0..matrix.nrows())
            .into_par_iter()
            .map(|row_idx| {
                let row = matrix.row(row_idx);
                row.col_indices()
                    .iter()
                    .zip(row.values())
                    .fold(0u64, |acc, (&col_idx, &val)| {
                        if mask[col_idx] {
                            acc.saturating_add(val as u64)
                        } else {
                            acc
                        }
                    })
                    .min(u32::MAX as u64) as u32
            })
            .collect()
    }

    /// Column sums partitioned by nonzero entries, with a bounded number of
    /// dense scratch arrays and no allocation of row-index chunks.
    pub fn compute_col_sums(matrix: &CsrMatrix<u32>) -> Vec<u32> {
        let ncols = matrix.ncols();
        let (_, columns, values) = matrix.csr_data();
        if values.is_empty() {
            return vec![0; ncols];
        }
        let partitions = col_sum_partitions(ncols, values.len(), rayon::current_num_threads());
        let chunk_size = (values.len() - 1) / partitions + 1;

        columns
            .par_chunks(chunk_size)
            .zip(values.par_chunks(chunk_size))
            .map(|(cols, vals)| {
                let mut local_sums = vec![0u64; ncols];
                for (&col_idx, &val) in cols.iter().zip(vals) {
                    local_sums[col_idx] = local_sums[col_idx].saturating_add(val as u64);
                }
                local_sums
            })
            .reduce_with(|mut acc, local| {
                for (i, val) in local.into_iter().enumerate() {
                    acc[i] = acc[i].saturating_add(val);
                }
                acc
            })
            .unwrap()
            .into_iter()
            .map(|sum| (sum.min(u32::MAX as u64)) as u32)
            .collect()
    }

    /// Element-wise multiplication using optimized two-pointer algorithm for sparse matrices
    ///
    /// This implementation uses a sorted two-pointer merge algorithm which is significantly
    /// faster than HashMap-based intersection for sparse matrices. CSR format guarantees
    /// column indices are already sorted within each row, allowing O(nnz_a + nnz_b) complexity
    /// instead of O(nnz_a * log(nnz_b)) with HashMap lookups.
    pub fn element_wise_multiply(a: &CsrMatrix<u32>, b: &CsrMatrix<u8>) -> Result<CsrMatrix<u32>> {
        if a.nrows() != b.nrows() || a.ncols() != b.ncols() {
            return Err(RedicatError::DimensionMismatch {
                expected: format!("{}×{}", a.nrows(), a.ncols()),
                actual: format!("{}×{}", b.nrows(), b.ncols()),
            });
        }

        // Use parallel processing with two-pointer algorithm for element-wise multiplication
        // SmallVec optimizes for typical sparse row sizes (most rows have < 32 non-zero elements)
        let triplets: Vec<(usize, usize, u32)> = (0..a.nrows())
            .into_par_iter()
            .flat_map(|row_idx| {
                let a_row = a.row(row_idx);
                let b_row = b.row(row_idx);

                let a_cols = a_row.col_indices();
                let a_vals = a_row.values();
                let b_cols = b_row.col_indices();
                let b_vals = b_row.values();

                // Two-pointer algorithm for sorted sparse row intersection
                // CSR format guarantees column indices are sorted, so we can use merge-like algorithm
                let mut result: SmallVec<[(usize, usize, u32); 32]> = SmallVec::new();
                let mut a_idx = 0;
                let mut b_idx = 0;

                while a_idx < a_cols.len() && b_idx < b_cols.len() {
                    let a_col = a_cols[a_idx];
                    let b_col = b_cols[b_idx];

                    match a_col.cmp(&b_col) {
                        std::cmp::Ordering::Equal => {
                            // Column indices match - this is an intersection point
                            if b_vals[b_idx] > 0 {
                                result.push((row_idx, a_col, a_vals[a_idx]));
                            }
                            a_idx += 1;
                            b_idx += 1;
                        }
                        std::cmp::Ordering::Less => {
                            // a has a column that b doesn't have yet
                            a_idx += 1;
                        }
                        std::cmp::Ordering::Greater => {
                            // b has a column that a doesn't have yet
                            b_idx += 1;
                        }
                    }
                }

                // Convert SmallVec to Vec for flat_map compatibility
                result.into_vec()
            })
            .collect();

        Self::from_triplets_u32(a.nrows(), a.ncols(), triplets)
    }

    /// Transpose operation using nalgebra_sparse native transpose
    pub fn transpose_u32(matrix: &CsrMatrix<u32>) -> CsrMatrix<u32> {
        matrix.transpose()
    }

    /// Matrix-vector multiplication using native spmv operation
    pub fn matrix_vector_multiply(matrix: &CsrMatrix<u32>, vector: &[u32]) -> Result<Vec<u32>> {
        if matrix.ncols() != vector.len() {
            return Err(RedicatError::DimensionMismatch {
                expected: format!("vector length = {}", matrix.ncols()),
                actual: format!("vector length = {}", vector.len()),
            });
        }

        let mut result = vec![0u64; matrix.nrows()];

        // Use parallel processing for matrix-vector multiplication
        result
            .par_iter_mut()
            .enumerate()
            .for_each(|(row_idx, result_val)| {
                let row = matrix.row(row_idx);
                *result_val = row.col_indices().iter().zip(row.values()).fold(
                    0u64,
                    |acc, (&col_idx, &mat_val)| {
                        acc.saturating_add((mat_val as u64) * (vector[col_idx] as u64))
                    },
                );
            });

        Ok(result
            .into_iter()
            .map(|val| (val.min(u32::MAX as u64)) as u32)
            .collect())
    }

    /// Get matrix density statistics
    pub fn get_density_stats(matrix: &CsrMatrix<u32>) -> (f64, usize, usize) {
        let total_elements = matrix.nrows() * matrix.ncols();
        let nnz = matrix.nnz();
        let density = if total_elements > 0 {
            nnz as f64 / total_elements as f64
        } else {
            0.0
        };
        (density, nnz, total_elements)
    }

    /// Serialize a CsrMatrix<u32> to a file in a compact binary format.
    ///
    /// Layout: [nrows: u64][ncols: u64][nnz: u64]
    ///         [row_offsets: (nrows+1) × u64]
    ///         [col_indices: nnz × u64]
    ///         [values: nnz × u32]
    ///
    /// All integers are written in **little-endian** byte order.
    pub fn spill_to_file(matrix: &CsrMatrix<u32>, path: &Path) -> Result<()> {
        let mut file = BufWriter::with_capacity(
            1 << 20,
            std::fs::File::create(path).map_err(RedicatError::Io)?,
        );
        let (row_offsets, col_indices, values) = matrix.csr_data();
        let nrows = matrix.nrows() as u64;
        let ncols = matrix.ncols() as u64;
        let nnz = matrix.nnz() as u64;

        file.write_all(&nrows.to_le_bytes()).map_err(RedicatError::Io)?;
        file.write_all(&ncols.to_le_bytes()).map_err(RedicatError::Io)?;
        file.write_all(&nnz.to_le_bytes()).map_err(RedicatError::Io)?;

        for &offset in row_offsets {
            file.write_all(&(offset as u64).to_le_bytes()).map_err(RedicatError::Io)?;
        }
        for &col in col_indices {
            file.write_all(&(col as u64).to_le_bytes()).map_err(RedicatError::Io)?;
        }
        // Encode bounded blocks, preserving the little-endian file format
        // without an unsafe native-endian cast or a matrix-sized byte buffer.
        let mut value_bytes = [0u8; 64 * 1024];
        for chunk in values.chunks(value_bytes.len() / 4) {
            for (bytes, value) in value_bytes.chunks_exact_mut(4).zip(chunk) {
                bytes.copy_from_slice(&value.to_le_bytes());
            }
            file.write_all(&value_bytes[..chunk.len() * 4]).map_err(RedicatError::Io)?;
        }
        file.flush().map_err(RedicatError::Io)?;
        Ok(())
    }

    /// Deserialize a CsrMatrix<u32> from a file written by [`spill_to_file`].
    pub fn load_from_file(path: &Path) -> Result<CsrMatrix<u32>> {
        let mut file = BufReader::with_capacity(
            1 << 20,
            std::fs::File::open(path).map_err(RedicatError::Io)?,
        );

        let mut buf8 = [0u8; 8];
        let read_u64 = |f: &mut BufReader<std::fs::File>, b: &mut [u8; 8]| -> Result<u64> {
            f.read_exact(b).map_err(RedicatError::Io)?;
            Ok(u64::from_le_bytes(*b))
        };

        let nrows = read_u64(&mut file, &mut buf8)? as usize;
        let ncols = read_u64(&mut file, &mut buf8)? as usize;
        let nnz = read_u64(&mut file, &mut buf8)? as usize;

        let mut row_offsets = Vec::with_capacity(nrows + 1);
        for _ in 0..=nrows {
            row_offsets.push(read_u64(&mut file, &mut buf8)? as usize);
        }

        let mut col_indices = Vec::with_capacity(nnz);
        for _ in 0..nnz {
            col_indices.push(read_u64(&mut file, &mut buf8)? as usize);
        }

        let mut values = Vec::with_capacity(nnz);
        let mut value_bytes = [0u8; 64 * 1024];
        while values.len() < nnz {
            let byte_len = (nnz - values.len()).min(value_bytes.len() / 4) * 4;
            file.read_exact(&mut value_bytes[..byte_len]).map_err(RedicatError::Io)?;
            values.extend(value_bytes[..byte_len].chunks_exact(4).map(|chunk| {
                u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
            }));
        }

        CsrMatrix::try_from_csr_data(nrows, ncols, row_offsets, col_indices, values).map_err(
            |e| RedicatError::SparseMatrix(format!("Failed to load spilled matrix: {:?}", e)),
        )
    }

    /// Estimate the in-memory byte footprint of a CsrMatrix<u32>.
    pub fn estimate_csr_bytes(matrix: &CsrMatrix<u32>) -> usize {
        let (row_offsets, col_indices, values) = matrix.csr_data();
        row_offsets.len() * std::mem::size_of::<usize>()
            + col_indices.len() * std::mem::size_of::<usize>()
            + values.len() * std::mem::size_of::<u32>()
    }
}

/// Trait extension for additional sparse matrix operations
pub trait SparseMatrixExt<T> {
    fn apply_threshold(&self, threshold: T) -> CsrMatrix<T>
    where
        T: Copy + PartialOrd + Default + nalgebra::Scalar;
}

impl SparseMatrixExt<u32> for CsrMatrix<u32> {
    /// Apply threshold to sparse matrix values
    fn apply_threshold(&self, threshold: u32) -> CsrMatrix<u32> {
        let triplets: Vec<(usize, usize, u32)> = self
            .triplet_iter()
            .filter_map(|(row, col, &val)| {
                if val >= threshold {
                    Some((row, col, val))
                } else {
                    None
                }
            })
            .collect();

        SparseOps::from_triplets_u32(self.nrows(), self.ncols(), triplets)
            .unwrap_or_else(|_| CsrMatrix::zeros(self.nrows(), self.ncols()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn legacy_sum(matrices: &[&CsrMatrix<u32>]) -> CsrMatrix<u32> {
        let mut pattern = matrices[0].pattern().clone();
        for matrix in &matrices[1..] {
            pattern = nalgebra_sparse::ops::serial::spadd_pattern(&pattern, matrix.pattern());
        }
        let nnz = pattern.nnz();
        let mut result = CsrMatrix::try_from_pattern_and_values(pattern, vec![0; nnz]).unwrap();
        for matrix in matrices {
            spadd_csr_prealloc(1, &mut result, 1, Op::NoOp(*matrix)).unwrap();
        }
        result
    }

    #[test]
    fn matching_patterns_preserve_explicit_zeros_and_input_order() {
        for layers in [2, 4, 8, 9] {
            let inputs: Vec<_> = (0..layers).map(|i| CsrMatrix::try_from_csr_data(
                3, 4, vec![0, 2, 2, 3], vec![0, 3, 1], vec![i, 0, 7],
            ).unwrap()).collect();
            let refs: Vec<_> = inputs.iter().collect();
            assert_eq!(SparseOps::parallel_sum_matrices(&refs).unwrap(), legacy_sum(&refs));
            assert_eq!(SparseOps::parallel_sum_matrices(&refs).unwrap().nnz(), 3);
        }
    }

    #[test]
    fn shared_pattern_parallel_threshold_matches_native() {
        for nnz in [32_767, 32_768, 32_769] {
            let inputs: Vec<_> = (0..2).map(|layer| CsrMatrix::try_from_csr_data(
                1, nnz, vec![0, nnz], (0..nnz).collect(),
                (0..nnz).map(|i| (i % 17) as u32 + layer).collect(),
            ).unwrap()).collect();
            let refs: Vec<_> = inputs.iter().collect();
            assert_eq!(SparseOps::parallel_sum_matrices(&refs).unwrap(), legacy_sum(&refs));
        }
    }

    #[test]
    fn matching_pattern_overflow_matches_native_profile_semantics() {
        let a = CsrMatrix::try_from_csr_data(1, 1, vec![0, 1], vec![0], vec![u32::MAX]).unwrap();
        let b = CsrMatrix::try_from_csr_data(1, 1, vec![0, 1], vec![0], vec![1]).unwrap();
        let expected = std::panic::catch_unwind(|| legacy_sum(&[&a, &b]));
        let actual = std::panic::catch_unwind(|| SparseOps::parallel_sum_matrices(&[&a, &b]).unwrap());
        assert_eq!(expected.is_err(), actual.is_err());
        if let (Ok(expected), Ok(actual)) = (expected, actual) {
            assert_eq!(expected, actual);
            assert_eq!(actual.nnz(), 1);
        }
    }

    #[test]
    fn different_patterns_and_owned_addition_match_native() {
        // Includes identical columns with different row offsets, a difference
        // only in the last column, disjoint patterns and different nnz.
        let patterns = [
            (vec![0, 2, 2, 3], vec![0, 2, 1]),
            (vec![0, 1, 2, 3], vec![0, 2, 1]),
            (vec![0, 2, 2, 3], vec![0, 2, 3]),
            (vec![0, 0, 2, 3], vec![1, 3, 2]),
            (vec![0, 1, 1, 2], vec![0, 3]),
            (vec![0, 0, 0, 0], vec![]),
        ];
        for (a_offsets, a_columns) in &patterns {
            for (b_offsets, b_columns) in &patterns {
                let a = CsrMatrix::try_from_csr_data(3, 4, a_offsets.clone(),
                    a_columns.clone(), vec![0; a_columns.len()]).unwrap();
                let b = CsrMatrix::try_from_csr_data(3, 4, b_offsets.clone(),
                    b_columns.clone(), vec![7; b_columns.len()]).unwrap();
                let expected = legacy_sum(&[&a, &b]);
                assert_eq!(SparseOps::add_matrices(&a, &b).unwrap(), expected);
                for threads in [1, 4] {
                    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
                    pool.install(|| {
                        for layers in [2, 4, 8, 9] {
                            let inputs: Vec<_> = (0..layers).map(|i| if i % 2 == 0 { &a } else { &b }).collect();
                            assert_eq!(SparseOps::parallel_sum_matrices(&inputs).unwrap(), legacy_sum(&inputs));
                        }
                    });
                }
            }
        }
    }

    proptest::proptest! {
        #[test]
        fn shared_pattern_sum_matches_native(values in proptest::collection::vec(0u32..100_000, 1..80)) {
            let inputs: Vec<_> = (0..8).map(|layer| CsrMatrix::try_from_csr_data(
                1, values.len(), vec![0, values.len()], (0..values.len()).collect(),
                values.iter().map(|v| v * layer).collect(),
            ).unwrap()).collect();
            let refs: Vec<_> = inputs.iter().collect();
            proptest::prop_assert_eq!(SparseOps::parallel_sum_matrices(&refs).unwrap(), legacy_sum(&refs));
        }
    }

    fn matrix_value(matrix: &CsrMatrix<u32>, row: usize, col: usize) -> u32 {
        let row_view = matrix.row(row);
        row_view
            .col_indices()
            .iter()
            .zip(row_view.values())
            .find_map(|(&col_idx, &value)| (col_idx == col).then_some(value))
            .unwrap_or(0)
    }

    #[test]
    fn test_parallel_sum_two_matrices() {
        let m1 = SparseOps::from_triplets_u32(3, 3, vec![
            (0, 0, 1), (0, 1, 2),
            (1, 1, 3), (1, 2, 4),
            (2, 0, 5), (2, 2, 6),
        ]).unwrap();

        let m2 = SparseOps::from_triplets_u32(3, 3, vec![
            (0, 0, 10), (0, 2, 20),
            (1, 1, 30),
            (2, 1, 40), (2, 2, 50),
        ]).unwrap();

        let result = SparseOps::parallel_sum_matrices(&[&m1, &m2]).unwrap();

        assert_eq!(matrix_value(&result, 0, 0), 11);  // 1 + 10
        assert_eq!(matrix_value(&result, 0, 1), 2);   // 2 + 0
        assert_eq!(matrix_value(&result, 0, 2), 20);  // 0 + 20
        assert_eq!(matrix_value(&result, 1, 1), 33);  // 3 + 30
        assert_eq!(matrix_value(&result, 1, 2), 4);   // 4 + 0
        assert_eq!(matrix_value(&result, 2, 0), 5);   // 5 + 0
        assert_eq!(matrix_value(&result, 2, 1), 40);  // 0 + 40
        assert_eq!(matrix_value(&result, 2, 2), 56);  // 6 + 50
    }

    #[test]
    fn test_parallel_sum_multiple_matrices() {
        let m1 = SparseOps::from_triplets_u32(2, 2, vec![(0, 0, 1), (1, 1, 2)]).unwrap();
        let m2 = SparseOps::from_triplets_u32(2, 2, vec![(0, 0, 3), (0, 1, 4)]).unwrap();
        let m3 = SparseOps::from_triplets_u32(2, 2, vec![(1, 0, 5), (1, 1, 6)]).unwrap();
        let m4 = SparseOps::from_triplets_u32(2, 2, vec![(0, 1, 7), (1, 0, 8)]).unwrap();

        let result = SparseOps::parallel_sum_matrices(&[&m1, &m2, &m3, &m4]).unwrap();

        assert_eq!(matrix_value(&result, 0, 0), 4);   // 1 + 3
        assert_eq!(matrix_value(&result, 0, 1), 11);  // 4 + 7
        assert_eq!(matrix_value(&result, 1, 0), 13);  // 5 + 8
        assert_eq!(matrix_value(&result, 1, 1), 8);   // 2 + 6
    }

    #[test]
    fn test_parallel_sum_eight_matrices() {
        // Test with 8 matrices to verify the tree reduction works correctly
        let matrices: Vec<CsrMatrix<u32>> = (0..8)
            .map(|i| {
                SparseOps::from_triplets_u32(2, 2, vec![
                    (0, 0, i + 1),
                    (1, 1, i + 1),
                ]).unwrap()
            })
            .collect();

        let matrix_refs: Vec<&CsrMatrix<u32>> = matrices.iter().collect();
        let result = SparseOps::parallel_sum_matrices(&matrix_refs).unwrap();

        // Sum should be 1+2+3+4+5+6+7+8 = 36
        assert_eq!(matrix_value(&result, 0, 0), 36);
        assert_eq!(matrix_value(&result, 1, 1), 36);
        assert_eq!(matrix_value(&result, 0, 1), 0);
        assert_eq!(matrix_value(&result, 1, 0), 0);
    }

    // ===== New comprehensive tests added before refactoring =====

    #[test]
    fn test_from_triplets_empty_input() {
        let m = SparseOps::from_triplets_u32(5, 5, vec![]).unwrap();
        assert_eq!(m.nrows(), 5);
        assert_eq!(m.ncols(), 5);
        assert_eq!(m.nnz(), 0);
    }

    #[test]
    fn test_from_triplets_zero_dimensions() {
        let m = SparseOps::from_triplets_u32(0, 0, vec![]).unwrap();
        assert_eq!(m.nrows(), 0);
        assert_eq!(m.ncols(), 0);
    }

    #[test]
    fn test_from_triplets_out_of_bounds() {
        let result = SparseOps::from_triplets_u32(2, 2, vec![(3, 0, 1)]);
        assert!(result.is_err());
    }

    #[test]
    fn test_from_triplets_duplicate_entries_summed() {
        // COO format sums duplicate entries
        let m = SparseOps::from_triplets_u32(2, 2, vec![(0, 0, 3), (0, 0, 7)]).unwrap();
        assert_eq!(matrix_value(&m, 0, 0), 10);
    }

    #[test]
    fn test_add_matrices_dimension_mismatch() {
        let a = SparseOps::from_triplets_u32(2, 3, vec![(0, 0, 1)]).unwrap();
        let b = SparseOps::from_triplets_u32(3, 2, vec![(0, 0, 1)]).unwrap();
        assert!(SparseOps::add_matrices(&a, &b).is_err());
    }

    #[test]
    fn test_add_matrices_one_empty() {
        let a = SparseOps::from_triplets_u32(3, 3, vec![(0, 0, 5), (2, 2, 10)]).unwrap();
        let b = CsrMatrix::<u32>::zeros(3, 3);
        let result = SparseOps::add_matrices(&a, &b).unwrap();
        assert_eq!(matrix_value(&result, 0, 0), 5);
        assert_eq!(matrix_value(&result, 2, 2), 10);
        assert_eq!(result.nnz(), 2);
    }

    #[test]
    fn test_filter_columns_keeps_correct_subset() {
        let m = SparseOps::from_triplets_u32(2, 4, vec![
            (0, 0, 1), (0, 1, 2), (0, 2, 3), (0, 3, 4),
            (1, 0, 5), (1, 1, 6), (1, 2, 7), (1, 3, 8),
        ]).unwrap();

        let filtered = SparseOps::filter_columns_u32(&m, &[1, 3]).unwrap();
        assert_eq!(filtered.nrows(), 2);
        assert_eq!(filtered.ncols(), 2);
        assert_eq!(matrix_value(&filtered, 0, 0), 2); // old col 1 -> new col 0
        assert_eq!(matrix_value(&filtered, 0, 1), 4); // old col 3 -> new col 1
        assert_eq!(matrix_value(&filtered, 1, 0), 6);
        assert_eq!(matrix_value(&filtered, 1, 1), 8);
    }

    #[test]
    fn test_filter_columns_empty_keep() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![(0, 0, 1)]).unwrap();
        let filtered = SparseOps::filter_columns_u32(&m, &[]).unwrap();
        assert_eq!(filtered.ncols(), 0);
        assert_eq!(filtered.nnz(), 0);
    }

    #[test]
    fn test_filter_columns_preserves_sparsity() {
        // A 100x100 matrix with only a few nonzeros
        let m = SparseOps::from_triplets_u32(100, 100, vec![
            (0, 10, 1), (50, 50, 2), (99, 99, 3),
        ]).unwrap();
        let keep: Vec<usize> = (0..50).collect();
        let filtered = SparseOps::filter_columns_u32(&m, &keep).unwrap();
        assert_eq!(filtered.ncols(), 50);
        // Only (0, 10, 1) should survive (col 10 maps to new col 10)
        assert_eq!(filtered.nnz(), 1);
        assert_eq!(matrix_value(&filtered, 0, 10), 1);
    }

    #[test]
    fn shared_column_selection_preserves_legacy_edge_cases() {
        let matrix = CsrMatrix::try_from_csr_data(
            2, 4, vec![0, 3, 4], vec![0, 2, 3, 1], vec![0u32, u32::MAX, 7, 9],
        ).unwrap();
        for keep in [vec![], vec![0, 2], vec![0, 0, 2], vec![0, 2, 100], vec![3, 0]] {
            // Independent copy of the old hash-map path, including unsorted
            // selection errors, last-wins duplicates and absent columns.
            let map: FxHashMap<_, _> = keep.iter().enumerate().map(|(i, &c)| (c, i)).collect();
            let mut offsets = vec![0];
            let (mut cols, mut vals) = (Vec::new(), Vec::new());
            for row in matrix.row_iter() {
                for (&col, &value) in row.col_indices().iter().zip(row.values()) {
                    if let Some(&new) = map.get(&col) { cols.push(new); vals.push(value); }
                }
                offsets.push(cols.len());
            }
            let old = CsrMatrix::try_from_csr_data(2, keep.len(), offsets, cols, vals);
            let selection = ColumnSelection::new(4, &keep);
            let new = selection.filter(&matrix);
            assert_eq!(new.is_ok(), old.is_ok());
            if let (Ok(new), Ok(old)) = (new, old) { assert_eq!(new, old); }
            let sparse_selection = ColumnSelection { mapping: ColumnMapping::Sparse(map), ncols: keep.len() };
            assert_eq!(selection.filter(&matrix).ok(), sparse_selection.filter(&matrix).ok());
        }
        assert!(matches!(ColumnSelection::new(4, &[0, 2]).mapping, ColumnMapping::Dense(_)));
        assert!(matches!(ColumnSelection::new(1_000_000_000, &[1]).mapping, ColumnMapping::Sparse(_)));
    }

    proptest::proptest! {
        #[test]
        fn shared_column_selection_matches_independent_rows(
            entries in proptest::collection::vec((0usize..8, 0usize..64, 0u32..1000), 0..300),
            mask in proptest::collection::vec(proptest::bool::ANY, 64),
        ) {
            let matrix = SparseOps::from_triplets_u32(8, 64, entries).unwrap();
            let keep: Vec<_> = mask.iter().enumerate().filter_map(|(idx, &yes)| yes.then_some(idx)).collect();
            let selection = ColumnSelection::new(64, &keep);
            let actual = selection.filter(&matrix).unwrap();
            for row in 0..8 {
                for (col, &source) in keep.iter().enumerate() {
                    proptest::prop_assert_eq!(matrix_value(&actual, row, col), matrix_value(&matrix, row, source));
                }
            }
        }
    }

    #[test]
    fn test_compute_row_sums_basic() {
        let m = SparseOps::from_triplets_u32(3, 3, vec![
            (0, 0, 1), (0, 1, 2), (0, 2, 3),
            (1, 1, 10),
            (2, 0, 5), (2, 2, 5),
        ]).unwrap();
        assert_eq!(SparseOps::compute_row_sums(&m), vec![6, 10, 10]);
    }

    #[test]
    fn test_compute_row_sums_empty_matrix() {
        let m = CsrMatrix::<u32>::zeros(3, 4);
        assert_eq!(SparseOps::compute_row_sums(&m), vec![0, 0, 0]);
    }

    #[test]
    fn test_compute_col_sums_basic() {
        let m = SparseOps::from_triplets_u32(3, 3, vec![
            (0, 0, 1), (1, 0, 2), (2, 0, 3),
            (0, 2, 10), (1, 2, 20),
        ]).unwrap();
        assert_eq!(SparseOps::compute_col_sums(&m), vec![6, 0, 30]);
    }

    #[test]
    fn test_compute_col_sums_empty() {
        let m = CsrMatrix::<u32>::zeros(2, 5);
        assert_eq!(SparseOps::compute_col_sums(&m), vec![0, 0, 0, 0, 0]);
    }

    #[test]
    fn test_col_sum_partitions_respect_memory_and_work_limits() {
        assert_eq!(col_sum_partitions(1_000_000, 10_000_000, 64), 8);
        assert_eq!(col_sum_partitions(10_000_000, 10_000_000, 64), 1);
        assert_eq!(col_sum_partitions(100, 10, 64), 1);
        assert_eq!(col_sum_partitions(100, 10_000_000, 4), 4);
        assert_eq!(col_sum_partitions(0, 0, 0), 1);
    }

    #[test]
    fn test_compute_col_sums_parallel_matches_serial_with_saturation() {
        // A single long row used to prevent parallelism; partitioning nnz also
        // handles skewed rows. Include explicit zeros and overflowing totals.
        let ncols = 70_000;
        let columns: Vec<_> = (0..ncols).chain(0..ncols).collect();
        let values: Vec<_> = (0..columns.len()).map(|idx| {
            if idx % ncols == 3 { u32::MAX } else { (idx % 11) as u32 }
        }).collect();
        let mut expected = vec![0u32; ncols];
        for (&col, &value) in columns.iter().zip(&values) {
            expected[col] = expected[col].saturating_add(value);
        }
        let matrix = CsrMatrix::try_from_csr_data(3, ncols,
            vec![0, ncols, ncols, ncols * 2], columns, values).unwrap();
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            assert_eq!(pool.install(|| SparseOps::compute_col_sums(&matrix)), expected);
        }
    }

    #[test]
    fn test_compute_masked_row_sums_basic() {
        let m = SparseOps::from_triplets_u32(2, 4, vec![
            (0, 0, 10), (0, 1, 20), (0, 2, 30), (0, 3, 40),
            (1, 0, 1),  (1, 1, 2),  (1, 2, 3),  (1, 3, 4),
        ]).unwrap();
        let mask = vec![true, false, true, false];
        let sums = SparseOps::compute_masked_row_sums(&m, &mask);
        assert_eq!(sums, vec![40, 4]); // row0: 10+30, row1: 1+3
    }

    #[test]
    fn test_compute_masked_row_sums_all_false() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![(0, 0, 99)]).unwrap();
        let mask = vec![false, false, false];
        assert_eq!(SparseOps::compute_masked_row_sums(&m, &mask), vec![0, 0]);
    }

    #[test]
    fn test_compute_masked_row_sums_wrong_length() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![(0, 0, 1)]).unwrap();
        let mask = vec![true, false]; // wrong length
        // Should return zeros gracefully
        assert_eq!(SparseOps::compute_masked_row_sums(&m, &mask), vec![0, 0]);
    }

    #[test]
    fn test_element_wise_multiply_basic() {
        let a = SparseOps::from_triplets_u32(2, 2, vec![
            (0, 0, 10), (0, 1, 20), (1, 0, 30), (1, 1, 40),
        ]).unwrap();
        let b = SparseOps::from_triplets(2, 2, vec![
            (0, 0, 1), (0, 1, 0), (1, 1, 1),
        ]).unwrap();
        let result = SparseOps::element_wise_multiply(&a, &b).unwrap();
        assert_eq!(matrix_value(&result, 0, 0), 10);
        assert_eq!(matrix_value(&result, 0, 1), 0); // b has 0 at (0,1)
        assert_eq!(matrix_value(&result, 1, 0), 0); // b has no entry at (1,0)
        assert_eq!(matrix_value(&result, 1, 1), 40);
    }

    #[test]
    fn test_element_wise_multiply_dimension_mismatch() {
        let a = SparseOps::from_triplets_u32(2, 3, vec![]).unwrap();
        let b = SparseOps::from_triplets(3, 2, vec![]).unwrap();
        assert!(SparseOps::element_wise_multiply(&a, &b).is_err());
    }

    #[test]
    fn test_transpose_basic() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![
            (0, 0, 1), (0, 2, 2), (1, 1, 3),
        ]).unwrap();
        let t = SparseOps::transpose_u32(&m);
        assert_eq!(t.nrows(), 3);
        assert_eq!(t.ncols(), 2);
        assert_eq!(matrix_value(&t, 0, 0), 1);
        assert_eq!(matrix_value(&t, 2, 0), 2);
        assert_eq!(matrix_value(&t, 1, 1), 3);
    }

    #[test]
    fn test_matrix_vector_multiply() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![
            (0, 0, 1), (0, 1, 2), (0, 2, 3),
            (1, 0, 4), (1, 1, 5), (1, 2, 6),
        ]).unwrap();
        let v = vec![1, 10, 100];
        let result = SparseOps::matrix_vector_multiply(&m, &v).unwrap();
        assert_eq!(result, vec![321, 654]);
    }

    #[test]
    fn test_matrix_vector_multiply_dimension_mismatch() {
        let m = SparseOps::from_triplets_u32(2, 3, vec![]).unwrap();
        assert!(SparseOps::matrix_vector_multiply(&m, &[1, 2]).is_err());
    }

    #[test]
    fn test_density_stats() {
        let m = SparseOps::from_triplets_u32(10, 10, vec![
            (0, 0, 1), (5, 5, 2), (9, 9, 3),
        ]).unwrap();
        let (density, nnz, total) = SparseOps::get_density_stats(&m);
        assert_eq!(nnz, 3);
        assert_eq!(total, 100);
        assert!((density - 0.03).abs() < 1e-10);
    }

    #[test]
    fn test_apply_threshold() {
        let m = SparseOps::from_triplets_u32(3, 3, vec![
            (0, 0, 1), (0, 1, 5), (1, 1, 10), (2, 2, 3),
        ]).unwrap();
        let filtered = m.apply_threshold(5);
        assert_eq!(matrix_value(&filtered, 0, 0), 0); // 1 < 5
        assert_eq!(matrix_value(&filtered, 0, 1), 5); // 5 >= 5
        assert_eq!(matrix_value(&filtered, 1, 1), 10); // 10 >= 5
        assert_eq!(matrix_value(&filtered, 2, 2), 0); // 3 < 5
    }

    // ===== End of new comprehensive tests =====

    #[test]
    fn test_parallel_sum_single_matrix() {
        let m = SparseOps::from_triplets_u32(2, 2, vec![(0, 0, 42), (1, 1, 24)]).unwrap();
        let result = SparseOps::parallel_sum_matrices(&[&m]).unwrap();

        assert_eq!(matrix_value(&result, 0, 0), 42);
        assert_eq!(matrix_value(&result, 1, 1), 24);
    }

    #[test]
    fn test_parallel_sum_preserves_sparsity() {
        // Create sparse matrices with only a few non-zero elements
        let m1 = SparseOps::from_triplets_u32(100, 100, vec![
            (0, 0, 1), (10, 10, 2), (50, 50, 3)
        ]).unwrap();

        let m2 = SparseOps::from_triplets_u32(100, 100, vec![
            (0, 0, 10), (20, 20, 20), (50, 50, 30)
        ]).unwrap();

        let result = SparseOps::parallel_sum_matrices(&[&m1, &m2]).unwrap();

        // Should maintain sparsity - only 5 non-zero elements
        assert!(result.nnz() <= 6);
        assert_eq!(matrix_value(&result, 0, 0), 11);
        assert_eq!(matrix_value(&result, 10, 10), 2);
        assert_eq!(matrix_value(&result, 20, 20), 20);
        assert_eq!(matrix_value(&result, 50, 50), 33);
    }

    #[test]
    fn test_parallel_sum_dimension_mismatch() {
        let m1 = SparseOps::from_triplets_u32(2, 2, vec![(0, 0, 1)]).unwrap();
        let m2 = SparseOps::from_triplets_u32(3, 3, vec![(0, 0, 1)]).unwrap();

        let result = SparseOps::parallel_sum_matrices(&[&m1, &m2]);
        assert!(result.is_err());
    }

    #[test]
    fn test_parallel_sum_empty_list() {
        let result = SparseOps::parallel_sum_matrices(&[]);
        assert!(result.is_err());
    }

    #[test]
    fn test_parallel_sum_large_scale() {
        // Test with a more realistic scenario: 8 matrices of size 1000x1000
        // with 1% density each
        let n_matrices = 8;
        let size = 1000;
        let density = 0.01;
        let n_nonzeros = (size as f64 * size as f64 * density) as usize;

        let matrices: Vec<CsrMatrix<u32>> = (0..n_matrices)
            .map(|matrix_idx| {
                let triplets: Vec<(usize, usize, u32)> = (0..n_nonzeros)
                    .map(|i| {
                        let row = (i * 7 + matrix_idx * 13) % size;
                        let col = (i * 11 + matrix_idx * 17) % size;
                        (row, col, 1)
                    })
                    .collect();
                SparseOps::from_triplets_u32(size, size, triplets).unwrap()
            })
            .collect();

        let matrix_refs: Vec<&CsrMatrix<u32>> = matrices.iter().collect();
        let result = SparseOps::parallel_sum_matrices(&matrix_refs).unwrap();

        // Verify dimensions
        assert_eq!(result.nrows(), size);
        assert_eq!(result.ncols(), size);

        // Verify sparsity is maintained (result should still be sparse)
        let density_result = result.nnz() as f64 / (size * size) as f64;
        assert!(density_result < 0.1, "Result should maintain sparsity");
    }

    // ===== Spill / Load tests =====

    #[test]
    fn test_spill_and_load_roundtrip() {
        let m = SparseOps::from_triplets_u32(3, 4, vec![
            (0, 0, 1), (0, 3, 42),
            (1, 1, 100),
            (2, 2, 7), (2, 3, 99),
        ]).unwrap();

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("matrix.bin");

        SparseOps::spill_to_file(&m, &path).unwrap();
        let loaded = SparseOps::load_from_file(&path).unwrap();

        assert_eq!(loaded.nrows(), 3);
        assert_eq!(loaded.ncols(), 4);
        assert_eq!(loaded.nnz(), 5);
        assert_eq!(matrix_value(&loaded, 0, 0), 1);
        assert_eq!(matrix_value(&loaded, 0, 3), 42);
        assert_eq!(matrix_value(&loaded, 1, 1), 100);
        assert_eq!(matrix_value(&loaded, 2, 2), 7);
        assert_eq!(matrix_value(&loaded, 2, 3), 99);
    }

    #[test]
    fn test_spill_and_load_empty_matrix() {
        let m = CsrMatrix::<u32>::zeros(5, 10);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("empty.bin");

        SparseOps::spill_to_file(&m, &path).unwrap();
        let loaded = SparseOps::load_from_file(&path).unwrap();

        assert_eq!(loaded.nrows(), 5);
        assert_eq!(loaded.ncols(), 10);
        assert_eq!(loaded.nnz(), 0);
    }

    #[test]
    fn test_spill_and_load_large_values() {
        let m = SparseOps::from_triplets_u32(1, 2, vec![
            (0, 0, u32::MAX), (0, 1, u32::MAX - 1),
        ]).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("large.bin");

        SparseOps::spill_to_file(&m, &path).unwrap();
        let loaded = SparseOps::load_from_file(&path).unwrap();

        assert_eq!(matrix_value(&loaded, 0, 0), u32::MAX);
        assert_eq!(matrix_value(&loaded, 0, 1), u32::MAX - 1);
    }

    #[test]
    fn test_spill_and_load_across_buffer_boundaries() {
        let nrows = 100_000;
        let matrix = CsrMatrix::try_from_csr_data(nrows, 1,
            (0..=nrows).collect(), vec![0; nrows],
            (0..nrows).map(|idx| idx as u32 * 31).collect()).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("large.csr");
        SparseOps::spill_to_file(&matrix, &path).unwrap();
        assert_eq!(SparseOps::load_from_file(&path).unwrap(), matrix);
    }

    #[test]
    fn test_spill_binary_format_matches_legacy_layout() {
        let matrix = CsrMatrix::try_from_csr_data(
            2, 3, vec![0, 2, 3], vec![0, 2, 1], vec![1, u32::MAX, 17],
        ).unwrap();
        // Previous layout: three u64 header fields, u64 CSR offsets/indices,
        // then u32 values. Buffered I/O must not alter any on-disk bytes.
        let mut legacy_bytes = Vec::new();
        for value in [2u64, 3, 3, 0, 2, 3, 0, 2, 1] {
            legacy_bytes.extend_from_slice(&value.to_le_bytes());
        }
        for value in [1u32, u32::MAX, 17] {
            legacy_bytes.extend_from_slice(&value.to_le_bytes());
        }
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("buffered.csr");
        SparseOps::spill_to_file(&matrix, &path).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), legacy_bytes);
        let legacy_path = directory.path().join("legacy.csr");
        std::fs::write(&legacy_path, legacy_bytes).unwrap();
        assert_eq!(SparseOps::load_from_file(&legacy_path).unwrap(), matrix);
    }

    #[test]
    fn test_estimate_csr_bytes_nonzero() {
        let m = SparseOps::from_triplets_u32(10, 10, vec![
            (0, 0, 1), (5, 5, 2), (9, 9, 3),
        ]).unwrap();
        let bytes = SparseOps::estimate_csr_bytes(&m);
        // At least: 11 row_offsets * 8 + 3 col_indices * 8 + 3 values * 4 = 88 + 24 + 12 = 124
        assert!(bytes >= 100, "Expected >= 100 bytes, got {}", bytes);
    }
}
