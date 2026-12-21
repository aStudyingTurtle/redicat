//! RNA editing analysis optimized with nalgebra_sparse native operations
//!
//! This module provides the core analysis functions for RNA editing detection
//! and quantification in single-cell data. The analysis is performed in a
//! strand-aware manner to properly handle editing events on both positive
//! and negative DNA strands.

use super::anndata_ops::AnnDataContainer;
use super::base_matrix::*;
use super::{EditingType, ReferenceGenome};
use crate::core::error::{RedicatError, Result};
use crate::core::sparse::SparseOps;
use log::info;
use nalgebra_sparse::CsrMatrix;
use polars::prelude::*;
use rayon::prelude::*;
use std::collections::HashSet;
use std::sync::Arc;

/// Optimized ref/alt matrix calculation using vectorized sparse operations
///
/// This function calculates reference and alternate allele count matrices for
/// the specified RNA editing type in a strand-aware manner. The strand-aware
/// processing ensures that editing events are correctly identified and
/// quantified regardless of which DNA strand they originate from.
///
/// The function performs the following steps:
/// 1. Filters genomic sites to only those relevant for the specified editing type
/// 2. Extracts reference base information for all sites
/// 3. Computes reference, alternate, and other base count matrices using
///    strand-aware logic that considers both positive and negative strand
///    editing events, collapsing complementary strands before assignment
/// 4. Sets the computed matrices as layers in the AnnData container
/// 5. Calculates observation-level statistics
///
/// # Arguments
///
/// * `adata` - The AnnDataContainer with base count matrices
/// * `editing_type` - The editing type to analyze (e.g., AG, CT, etc.)
///
/// # Returns
///
/// Updated AnnDataContainer with ref/alt matrices and observation statistics
pub fn calculate_ref_alt_matrices(
    mut adata: AnnDataContainer,
    editing_type: &EditingType,
) -> Result<AnnDataContainer> {
    info!(
        "Calculating strand-aware ref/alt matrices for editing type: {:?}",
        editing_type
    );

    // Filter sites by editing type using strand-aware logic
    adata = filter_by_editing_type_strand_aware(adata, editing_type)?;

    if adata.n_vars == 0 {
        return Err(RedicatError::EmptyData(
            "No sites remain after strand-aware editing type filtering".to_string(),
        ));
    }

    // Extract reference sequence information
    let ref_bases = extract_reference_bases(&adata.var)?;

    // Calculate editing matrices using highly optimized vectorized operations
    // with strand-aware base assignment.
    // Base layers (A0/A1/T0/T1/G0/G1/C0/C1) are consumed inside
    // collect_strand_aware_base_layers via remove(), freeing memory immediately.
    let (ref_matrix, alt_matrix, others_matrix) =
        compute_editing_matrices_vectorized(&mut adata, &ref_bases, editing_type)?;

    // Set matrices
    // Set main matrix X as f64 version of alt matrix
    // Release any previous X before allocating its replacement, and move alt
    // into the layer store rather than cloning the complete sparse matrix.
    adata.x = None;
    adata.x = Some(convert_u32_to_f64_csr(&alt_matrix));
    adata.layers.insert("ref".to_string(), ref_matrix);
    adata.layers.insert("alt".to_string(), alt_matrix);
    adata.layers.insert("others".to_string(), others_matrix);

    // Calculate observation-level statistics using vectorized operations
    adata = calculate_observation_sums_vectorized(adata)?;

    info!("Strand-aware ref/alt matrices calculated using vectorized operations");
    Ok(adata)
}

/// Build the three final matrices with two row-wise passes over the base layers:
/// count output entries, then fill exactly allocated CSR buffers. Sorted rows
/// are merged directly, avoiding twelve masked contribution matrices and the
/// subsequent sparse additions.
fn compute_editing_matrices_vectorized(
    adata: &mut AnnDataContainer,
    ref_bases: &[char],
    editing_type: &EditingType,
) -> Result<(CsrMatrix<u32>, CsrMatrix<u32>, CsrMatrix<u32>)> {
    info!("Computing editing matrices with fused row-wise sparse operations");

    // Collect strand-collapsed base layers
    let base_matrices = collect_strand_aware_base_layers(adata)?;

    if base_matrices.is_empty() {
        return Err(RedicatError::DataProcessing(
            "No base matrices found for editing calculation".to_string(),
        ));
    }

    let n_rows = adata.n_obs;
    let n_cols = adata.n_vars;
    if ref_bases.len() != n_cols
        || base_matrices
            .iter()
            .any(|(_, matrix)| matrix.nrows() != n_rows || matrix.ncols() != n_cols)
    {
        return Err(RedicatError::DataProcessing(
            "Base matrices and reference bases must match AnnData dimensions".to_string(),
        ));
    }

    let alt_bases: Vec<char> = ref_bases
        .iter()
        .map(|&base| editing_type.get_alt_base_for_ref(base))
        .collect();
    // One compact category per (base, site), not three full boolean masks.
    let categories: Vec<Vec<u8>> = base_matrices
        .iter()
        .map(|(base, _)| {
            ref_bases
                .iter()
                .zip(&alt_bases)
                .map(|(reference, alternate)| {
                    if base == reference {
                        0
                    } else if base == alternate {
                        1
                    } else {
                        2
                    }
                })
                .collect()
        })
        .collect();

    let counts: Vec<[usize; 3]> = (0..n_rows)
        .into_par_iter()
        .map(|row| {
            let mut counts = [0; 3];
            visit_editing_row(&base_matrices, &categories, row, |category, _, _| {
                counts[category] += 1;
            });
            counts
        })
        .collect();
    let mut offsets: [Vec<usize>; 3] = std::array::from_fn(|_| {
        let mut offsets = Vec::with_capacity(n_rows + 1);
        offsets.push(0);
        offsets
    });
    for row_counts in &counts {
        for category in 0..3 {
            let next = offsets[category].last().unwrap() + row_counts[category];
            offsets[category].push(next);
        }
    }
    let [ref_offsets, alt_offsets, others_offsets] = offsets;
    let mut ref_columns = vec![0; *ref_offsets.last().unwrap()];
    let mut alt_columns = vec![0; *alt_offsets.last().unwrap()];
    let mut others_columns = vec![0; *others_offsets.last().unwrap()];
    let mut ref_values = vec![0; ref_columns.len()];
    let mut alt_values = vec![0; alt_columns.len()];
    let mut others_values = vec![0; others_columns.len()];

    // Split buffers into disjoint row slices before sharing them with Rayon.
    // This needs O(n_rows) slice descriptors, but no per-row heap allocations
    // and no raw-pointer Send/Sync wrappers.
    let mut ref_tail = (ref_columns.as_mut_slice(), ref_values.as_mut_slice());
    let mut alt_tail = (alt_columns.as_mut_slice(), alt_values.as_mut_slice());
    let mut others_tail = (others_columns.as_mut_slice(), others_values.as_mut_slice());
    let output_rows: Vec<_> = counts
        .iter()
        .map(|count| {
            [
                take_editing_row(&mut ref_tail, count[0]),
                take_editing_row(&mut alt_tail, count[1]),
                take_editing_row(&mut others_tail, count[2]),
            ]
        })
        .collect();
    output_rows
        .into_par_iter()
        .enumerate()
        .for_each(|(row, mut outputs)| {
            let mut written = [0; 3];
            visit_editing_row(&base_matrices, &categories, row, |category, col, value| {
                let idx = written[category];
                outputs[category].0[idx] = col;
                outputs[category].1[idx] = value;
                written[category] += 1;
            });
            debug_assert_eq!(written, counts[row]);
        });

    let build = |offsets, columns, values| {
        CsrMatrix::try_from_csr_data(n_rows, n_cols, offsets, columns, values).map_err(|err| {
            RedicatError::SparseMatrix(format!("Failed to build editing matrix: {}", err))
        })
    };
    let ref_matrix = build(ref_offsets, ref_columns, ref_values)?;
    let alt_matrix = build(alt_offsets, alt_columns, alt_values)?;
    let others_matrix = build(others_offsets, others_columns, others_values)?;

    info!(
        "Completed optimized editing matrix computation: ref_nnz={}, alt_nnz={}, others_nnz={}",
        ref_matrix.nnz(),
        alt_matrix.nnz(),
        others_matrix.nnz()
    );

    Ok((ref_matrix, alt_matrix, others_matrix))
}

fn take_editing_row<'a>(
    tail: &mut (&'a mut [usize], &'a mut [u32]),
    len: usize,
) -> (&'a mut [usize], &'a mut [u32]) {
    let (columns, remaining_columns) = std::mem::take(&mut tail.0).split_at_mut(len);
    let (values, remaining_values) = std::mem::take(&mut tail.1).split_at_mut(len);
    *tail = (remaining_columns, remaining_values);
    (columns, values)
}

/// Merge up to four sorted base rows, classifying and summing each column.
/// The fixed-size cursors avoid allocating temporary vectors per cell.
fn visit_editing_row(
    matrices: &[(char, CsrMatrix<u32>)],
    categories: &[Vec<u8>],
    row: usize,
    mut emit: impl FnMut(usize, usize, u32),
) {
    let mut columns: [&[usize]; 4] = [&[]; 4];
    let mut values: [&[u32]; 4] = [&[]; 4];
    let mut cursors = [0; 4];
    for (idx, (_, matrix)) in matrices.iter().enumerate() {
        let (offsets, cols, vals) = matrix.csr_data();
        columns[idx] = &cols[offsets[row]..offsets[row + 1]];
        values[idx] = &vals[offsets[row]..offsets[row + 1]];
    }
    while let Some(col) = (0..matrices.len())
        .filter_map(|idx| columns[idx].get(cursors[idx]).copied())
        .min()
    {
        let mut sums = [0u32; 3];
        let mut present = [false; 3];
        for idx in 0..matrices.len() {
            if columns[idx].get(cursors[idx]) == Some(&col) {
                let value = values[idx][cursors[idx]];
                if value > 0 {
                    let category = categories[idx][col] as usize;
                    sums[category] += value;
                    present[category] = true;
                }
                cursors[idx] += 1;
            }
        }
        for category in 0..3 {
            if present[category] {
                emit(category, col, sums[category]);
            }
        }
    }
}

/// Collect strand-aware base matrices by collapsing positive (*1) and negative (*0) layers.
/// Takes ownership of the layers from adata, freeing the original matrices immediately.
fn collect_strand_aware_base_layers(
    adata: &mut AnnDataContainer,
) -> Result<Vec<(char, CsrMatrix<u32>)>> {
    let mut combined_layers = Vec::with_capacity(4);

    for &base in &['A', 'T', 'G', 'C'] {
        let pos_layer = format!("{}1", base);
        let neg_layer = format!("{}0", base);

        let pos = adata.layers.remove(&pos_layer);
        let neg = adata.layers.remove(&neg_layer);

        match (pos, neg) {
            (None, None) => continue,
            (Some(matrix), None) | (None, Some(matrix)) => {
                combined_layers.push((base, matrix))
            }
            (Some(pos_matrix), Some(neg_matrix)) => {
                let summed = SparseOps::add_matrices(&pos_matrix, &neg_matrix)?;
                combined_layers.push((base, summed));
            }
        }
    }

    Ok(combined_layers)
}

/// Vectorized observation-level sum calculation
fn calculate_observation_sums_vectorized(mut adata: AnnDataContainer) -> Result<AnnDataContainer> {
    info!("Calculating observation-level sums using vectorized operations");

    let combined_mask = combined_filter_mask(&adata.var)?;
    let passing_site_count = combined_mask.iter().filter(|&&flag| flag).count();
    info!(
        "{} sites contribute to observation-level metrics",
        passing_site_count
    );

    // Use parallel processing for all layer sum calculations
    let layer_sums: Vec<(String, Vec<u32>)> = ["ref", "alt", "others"]
        .par_iter()
        .filter_map(|&layer_name| {
            adata.layers.get(layer_name).map(|matrix| {
                if passing_site_count == 0 {
                    (layer_name.to_string(), vec![0; adata.n_obs])
                } else {
                    (
                        layer_name.to_string(),
                        SparseOps::compute_masked_row_sums(matrix, &combined_mask),
                    )
                }
            })
        })
        .collect();

    if !layer_sums.is_empty() {
        for (layer_name, _) in &layer_sums {
            let _ = adata.obs.drop_in_place(layer_name);
        }
        let columns: Vec<Column> = layer_sums
            .into_iter()
            .map(|(layer_name, sums)| Series::new(layer_name.into(), sums).into_column())
            .collect();
        adata.obs.hstack_mut(&columns)?;
    }

    info!("Vectorized observation-level sums calculated");
    Ok(adata)
}

fn combined_filter_mask(var_df: &DataFrame) -> Result<Vec<bool>> {
    let editing_mask = bool_mask_from_column(var_df, "is_editing_site")?;
    let filter_pass_mask = bool_mask_from_column(var_df, "filter_pass")?;

    if editing_mask.len() != filter_pass_mask.len() {
        return Err(RedicatError::DataProcessing(
            "Mismatched mask lengths for editing site filters".to_string(),
        ));
    }

    Ok(editing_mask
        .into_par_iter()
        .zip(filter_pass_mask.into_par_iter())
        .map(|(is_editing, filter_pass)| is_editing && filter_pass)
        .collect())
}

fn bool_mask_from_column(var_df: &DataFrame, column: &str) -> Result<Vec<bool>> {
    let series = var_df.column(column).map_err(|e| {
        RedicatError::DataProcessing(format!(
            "Expected column '{}' for filtering but it was missing: {}",
            column, e
        ))
    })?;

    let bool_chunked = series.bool().map_err(|_| {
        RedicatError::DataProcessing(format!(
            "Expected boolean column '{}' for filtering",
            column
        ))
    })?;

    Ok(bool_chunked
        .into_iter()
        .map(|value| value.unwrap_or(false))
        .collect())
}

// Keep the other helper functions with DataFrame mutation fixes

pub fn annotate_variants_pipeline(
    adata: AnnDataContainer,
    editing_sites: Arc<HashSet<String>>,
    reference: Arc<ReferenceGenome>,
    editing_type: &EditingType,
    max_other_threshold: f32,
    min_edited_threshold: f32,
    min_ref_threshold: f32,
    min_coverage: u32,
) -> Result<AnnDataContainer> {
    info!("Starting variant annotation pipeline...");

    let mut adata = adata;
    adata = mark_editing_sites(adata, &editing_sites)?;
    drop(editing_sites);
    adata = filter_sites_by_coverage(adata, min_coverage)?;
    adata = count_base_levels(adata)?;
    adata = add_reference_bases(adata, reference)?;
    adata = apply_mismatch_filtering(
        adata,
        editing_type,
        max_other_threshold,
        min_edited_threshold,
        min_ref_threshold,
        min_coverage,
    )?;

    info!("Variant annotation completed");
    Ok(adata)
}

pub fn calculate_scei(mut adata: AnnDataContainer) -> Result<AnnDataContainer> {
    info!("Calculating single-cell Editing Index (scEI)...");

    let scei_expr = col("alt").cast(DataType::Float32)
        / (col("ref").cast(DataType::Float32) + col("alt").cast(DataType::Float32));

    let scei_series = adata
        .obs
        .clone()
        .lazy()
        .with_columns([scei_expr.fill_null(0.0).alias("scEI")])
        .collect()?
        .column("scEI")?
        .clone();

    // Fixed DataFrame mutation
    let _ = adata.obs.drop_in_place("scEI");
    // Both names are reserved generated columns, including on mode switches.
    let _ = adata.obs.drop_in_place("CEI");
    adata.obs.hstack_mut(&[scei_series.into_column()])?;
    info!("scEI calculated");
    Ok(adata)
}

/// Compatibility entry point with the pre-0.4.3 output column.
#[deprecated(since = "0.4.3", note = "Use calculate_scei; this alias will be removed in 0.4.4")]
pub fn calculate_cei(adata: AnnDataContainer) -> Result<AnnDataContainer> {
    let mut adata = calculate_scei(adata)?;
    adata.obs.rename("scEI", "CEI".into())?;
    Ok(adata)
}

pub fn calculate_site_mismatch_stats(
    mut adata: AnnDataContainer,
    ref_base: char,
    alt_base: char,
) -> Result<AnnDataContainer> {
    info!(
        "Calculating site-level mismatch stats for {}>{} using efficient sparse column sums",
        ref_base, alt_base
    );

    // Extract column sums directly from the ref/alt/others sparse matrices
    let ref_layer = adata
        .layers
        .get("ref")
        .ok_or_else(|| RedicatError::DataProcessing("Missing 'ref' layer".to_string()))?;
    let alt_layer = adata
        .layers
        .get("alt")
        .ok_or_else(|| RedicatError::DataProcessing("Missing 'alt' layer".to_string()))?;
    let others_layer = adata
        .layers
        .get("others")
        .ok_or_else(|| RedicatError::DataProcessing("Missing 'others' layer".to_string()))?;

    // Use optimized sparse column sum operations
    let ref_counts = SparseOps::compute_col_sums(ref_layer);
    let alt_counts = SparseOps::compute_col_sums(alt_layer);
    let others_counts = SparseOps::compute_col_sums(others_layer);

    // Add columns to var DataFrame
    let ref_col_name = format!("{}{}_ref", ref_base, alt_base);
    let alt_col_name = format!("{}{}_alt", ref_base, alt_base);
    let others_col_name = format!("{}{}_others", ref_base, alt_base);

    let mismatch_columns: Vec<Column> = vec![
        Series::new(ref_col_name.into(), ref_counts).into_column(),
        Series::new(alt_col_name.into(), alt_counts).into_column(),
        Series::new(others_col_name.into(), others_counts).into_column(),
    ];
    adata.var.hstack_mut(&mismatch_columns)?;

    info!("Site-level mismatch stats calculated using efficient sparse column sums");
    Ok(adata)
}

// Helper functions with DataFrame mutation fixes

/// Filter sites by editing type using strand-aware logic
///
/// This function filters genomic sites to only those that are relevant for the
/// specified editing type, taking into account strand-aware processing. The
/// strand-aware filtering considers that the same editing event can be observed
/// from either DNA strand due to complementary base pairing.
///
/// For example, A>G editing on the positive strand appears as T>C editing on the
/// negative strand. This function uses the editing type's strand-aware reference
/// base definitions to identify all potentially relevant sites.
///
/// # Arguments
///
/// * `adata` - The AnnDataContainer containing genomic site information
/// * `editing_type` - The editing type to filter for
///
/// # Returns
///
/// Filtered AnnDataContainer containing only sites relevant for the editing type
fn filter_by_editing_type_strand_aware(
    adata: AnnDataContainer,
    editing_type: &EditingType,
) -> Result<AnnDataContainer> {
    info!(
        "Filtering sites by strand-aware editing type: {:?}",
        editing_type
    );

    // Get the set of reference bases that are valid for this editing type
    // on either DNA strand
    let allowed_ref_bases = editing_type.get_strand_aware_ref_bases();

    let ref_col = adata.var.column("ref")?;
    let filter_mask: Vec<bool> = ref_col
        .str()?
        .par_iter()
        .map(|opt_str| {
            opt_str
                .and_then(|s| s.chars().next())
                .map(|c| {
                    let base = c.to_ascii_uppercase();
                    allowed_ref_bases.contains(&base)
                })
                .unwrap_or(false)
        })
        .collect();

    let kept_count = filter_mask.par_iter().filter(|&&x| x).count();
    info!(
        "Keeping {} sites after strand-aware editing type filtering",
        kept_count
    );

    apply_site_filter(adata, &filter_mask)
}

fn extract_reference_bases(var_df: &DataFrame) -> Result<Vec<char>> {
    let ref_col = var_df.column("ref")?;
    let ref_bases: Vec<char> = ref_col
        .str()?
        .par_iter()
        .map(|opt_str| {
            opt_str
                .and_then(|s| s.chars().next())
                .map(|c| c.to_ascii_uppercase())
                .unwrap_or('N')
        })
        .collect();

    Ok(ref_bases)
}

fn convert_u32_to_f64_csr(matrix: &CsrMatrix<u32>) -> CsrMatrix<f64> {
    let (row_offsets, col_indices, values) = matrix.csr_data();
    let values_f64: Vec<f64> = values.par_iter().map(|&x| x as f64).collect();

    CsrMatrix::try_from_csr_data(
        matrix.nrows(),
        matrix.ncols(),
        row_offsets.to_vec(),
        col_indices.to_vec(),
        values_f64,
    )
    .expect("Failed to convert u32 to f64 CSR matrix")
}

fn mark_editing_sites(
    mut adata: AnnDataContainer,
    editing_sites: &HashSet<String>,
) -> Result<AnnDataContainer> {
    info!("Marking known editing sites...");

    let is_editing_site: Vec<bool> = adata
        .var_names
        .par_iter()
        .map(|name| editing_sites.contains(name))
        .collect();

    let marked_count = is_editing_site.par_iter().filter(|&&x| x).count();
    info!(
        "Marked {} editing sites out of {}",
        marked_count, adata.n_vars
    );

    let filter_column = Series::new("is_editing_site".into(), is_editing_site).into_column();
    adata.var.hstack_mut(&[filter_column])?;

    Ok(adata)
}

fn add_reference_bases(
    mut adata: AnnDataContainer,
    reference: Arc<ReferenceGenome>,
) -> Result<AnnDataContainer> {
    info!("Adding reference bases...");

    // Use batched fetch: groups positions by chromosome, fetches each region once
    let ref_bases_chars = reference.get_multiple_refs_batched(&adata.var_names)?;
    let ref_bases: Vec<String> = ref_bases_chars.iter().map(|c| c.to_string()).collect();

    let n_count = ref_bases_chars.par_iter().filter(|&&c| c == 'N').count();
    info!(
        "Retrieved {} valid reference bases, {} unknown",
        ref_bases.len() - n_count,
        n_count
    );

    let ref_column = Series::new("ref".into(), ref_bases).into_column();
    adata.var.hstack_mut(&[ref_column])?;

    Ok(adata)
}

#[derive(Debug, Clone)]
struct MismatchClassification {
    label: String,
    filter_pass: bool,
}

impl Default for MismatchClassification {
    fn default() -> Self {
        Self {
            label: "-".to_string(),
            filter_pass: false,
        }
    }
}

fn apply_mismatch_filtering(
    mut adata: AnnDataContainer,
    editing_type: &EditingType,
    max_other_threshold: f32,
    min_edited_threshold: f32,
    min_ref_threshold: f32,
    min_coverage: u32,
) -> Result<AnnDataContainer> {
    info!("Applying mismatch filtering...");

    // Pre-extract column data as primitive slices to avoid per-element DataFrame
    // access inside the hot parallel loop. This converts O(n_vars * cols) dynamic
    // lookups into direct indexed access.
    let coverage_slice = extract_u32_column(&adata.var, "Coverage")?;
    let ref_strings = extract_str_column(&adata.var, "ref")?;
    let a_slice = extract_u32_column(&adata.var, "A")?;
    let t_slice = extract_u32_column(&adata.var, "T")?;
    let g_slice = extract_u32_column(&adata.var, "G")?;
    let c_slice = extract_u32_column(&adata.var, "C")?;

    let classifications: Vec<MismatchClassification> = (0..adata.n_vars)
        .into_par_iter()
        .map(|site_idx| {
            classify_mismatch_fast(
                site_idx,
                &coverage_slice,
                &ref_strings,
                &a_slice,
                &t_slice,
                &g_slice,
                &c_slice,
                editing_type,
                max_other_threshold,
                min_edited_threshold,
                min_ref_threshold,
                min_coverage,
            )
        })
        .collect();

    let valid_count = classifications
        .par_iter()
        .filter(|classification| classification.filter_pass)
        .count();
    info!(
        "Found {} valid mismatches out of {} sites",
        valid_count, adata.n_vars
    );

    let mismatch_labels: Vec<String> = classifications.iter().map(|c| c.label.clone()).collect();
    let filter_pass_values: Vec<bool> = classifications.iter().map(|c| c.filter_pass).collect();

    // Drop existing columns if present to avoid duplicate names
    let _ = adata.var.drop_in_place("Mismatch");
    let _ = adata.var.drop_in_place("filter_pass");

    let mismatch_column = Series::new("Mismatch".into(), mismatch_labels).into_column();
    let filter_pass_column = Series::new("filter_pass".into(), filter_pass_values).into_column();
    adata
        .var
        .hstack_mut(&[mismatch_column, filter_pass_column])?;

    Ok(adata)
}

/// Extract a u32 column from DataFrame as a Vec for O(1) indexed access
fn extract_u32_column(df: &DataFrame, col_name: &str) -> Result<Vec<u32>> {
    let col = df.column(col_name).map_err(|e| {
        RedicatError::DataProcessing(format!("Missing column '{}': {}", col_name, e))
    })?;
    Ok(col
        .u32()
        .map(|ca| ca.into_iter().map(|v| v.unwrap_or(0)).collect())
        .or_else(|_| {
            col.i32().map(|ca| {
                ca.into_iter()
                    .map(|v| v.unwrap_or(0).max(0) as u32)
                    .collect()
            })
        })
        .or_else(|_| {
            col.u64().map(|ca| {
                ca.into_iter()
                    .map(|v| v.unwrap_or(0).min(u32::MAX as u64) as u32)
                    .collect()
            })
        })
        .or_else(|_| {
            col.i64().map(|ca| {
                ca.into_iter()
                    .map(|v| v.unwrap_or(0).max(0).min(u32::MAX as i64) as u32)
                    .collect()
            })
        })
        .unwrap_or_else(|_| vec![0u32; df.height()]))
}

/// Extract a string column from DataFrame as a Vec for O(1) indexed access
fn extract_str_column(df: &DataFrame, col_name: &str) -> Result<Vec<String>> {
    let col = df.column(col_name).map_err(|e| {
        RedicatError::DataProcessing(format!("Missing column '{}': {}", col_name, e))
    })?;
    let str_ca = col.str().map_err(|_| {
        RedicatError::DataProcessing(format!("Column '{}' is not a string type", col_name))
    })?;
    Ok(str_ca
        .into_iter()
        .map(|v| v.unwrap_or("N").to_string())
        .collect())
}

/// Fast mismatch classification using pre-extracted column slices.
/// Avoids per-element DataFrame dynamic lookup inside the parallel hot loop.
fn classify_mismatch_fast(
    site_idx: usize,
    coverage_slice: &[u32],
    ref_strings: &[String],
    a_slice: &[u32],
    t_slice: &[u32],
    g_slice: &[u32],
    c_slice: &[u32],
    editing_type: &EditingType,
    max_other_threshold: f32,
    min_edited_threshold: f32,
    min_ref_threshold: f32,
    min_coverage: u32,
) -> MismatchClassification {
    let mut classification = MismatchClassification::default();

    let coverage = coverage_slice[site_idx] as f32;
    let ref_base_str = &ref_strings[site_idx];

    if ref_base_str == "N" || coverage < min_coverage as f32 || coverage < 1.0 {
        return classification;
    }

    let ref_char = ref_base_str.chars().next().unwrap().to_ascii_uppercase();
    let expected_alt = editing_type.get_alt_base_for_ref(ref_char);
    if expected_alt == 'N' {
        return classification;
    }

    // Calculate thresholds
    let other_max = (max_other_threshold * coverage).ceil().max(2.0) as u32;
    let edited_min = (min_edited_threshold * coverage).ceil().max(1.0) as u32;
    let ref_min = (min_ref_threshold * coverage).ceil().max(1.0) as u32;

    // Direct indexed access for base counts — no HashMap allocation
    let base_count = |base: char| -> u32 {
        match base {
            'A' => a_slice[site_idx],
            'T' => t_slice[site_idx],
            'G' => g_slice[site_idx],
            'C' => c_slice[site_idx],
            _ => 0,
        }
    };

    let ref_count = base_count(ref_char);
    if ref_count < ref_min {
        return classification;
    }

    let alt_count = base_count(expected_alt);
    if alt_count < edited_min {
        return classification;
    }

    let others_count: u32 = ['A', 'T', 'G', 'C']
        .iter()
        .filter(|&&b| b != ref_char && b != expected_alt)
        .map(|&b| base_count(b))
        .sum();

    if others_count > other_max {
        return classification;
    }

    classification.filter_pass = true;
    classification.label = format!("{}{}", ref_char, expected_alt);
    classification
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::sparse::SparseOps;
    use std::collections::HashMap;

    // Keep a simple mask-based reference implementation in tests only. It
    // checks the fused implementation against the previous counting rules.
    fn apply_column_mask(matrix: &CsrMatrix<u32>, mask: &[bool]) -> CsrMatrix<u32> {
        let triplets = matrix.triplet_iter().filter_map(|(row, col, &value)| {
            (mask.get(col).copied().unwrap_or(false) && value > 0)
                .then_some((row, col, value))
        }).collect();
        SparseOps::from_triplets_u32(matrix.nrows(), matrix.ncols(), triplets).unwrap()
    }

    fn build_onehot_masks(
        ref_bases: &[char], editing_type: &EditingType, n_vars: usize,
    ) -> (HashMap<char, Vec<bool>>, HashMap<char, Vec<bool>>, HashMap<char, Vec<bool>>) {
        let mut reference = HashMap::new();
        let mut alternate = HashMap::new();
        let mut others = HashMap::new();
        for base in ['A', 'T', 'G', 'C'] {
            let mut ref_mask = vec![false; n_vars];
            let mut alt_mask = vec![false; n_vars];
            let mut others_mask = vec![false; n_vars];
            for (col, &ref_base) in ref_bases.iter().enumerate() {
                let alt_base = editing_type.get_alt_base_for_ref(ref_base);
                ref_mask[col] = base == ref_base;
                alt_mask[col] = base == alt_base;
                others_mask[col] = base != ref_base && base != alt_base;
            }
            reference.insert(base, ref_mask);
            alternate.insert(base, alt_mask);
            others.insert(base, others_mask);
        }
        (reference, alternate, others)
    }

    #[test]
    fn fused_editing_matrices_match_mask_reference_for_all_types() {
        for n_rows in [0, 1, 7] {
            for n_cols in [0, 5, 13] {
                for layout in 0..4 {
                    let mut input = AnnDataContainer::new(n_rows, n_cols);
                    let ref_bases: Vec<char> = (0..n_cols)
                        .map(|col| ['A', 'T', 'G', 'C', 'N'][col % 5]).collect();
                    for (base_idx, base) in ['A', 'T', 'G', 'C'].iter().enumerate() {
                        for strand in 0..2 {
                            // Exercise missing layers, one strand, and both strands.
                            if (base_idx + strand + layout) % 4 == 0 { continue; }
                            let triplets: Vec<_> = (0..n_rows).flat_map(|row| {
                                (0..n_cols).filter_map(move |col| {
                                    // Keep empty rows, disjoint patterns, overlap, and explicit zeros.
                                    (row % 4 != 2 && (row + col + base_idx + strand) % 3 != 0)
                                        .then_some((row, col, ((row * 3 + col + base_idx + strand) % 11) as u32))
                                })
                            }).collect();
                            input.layers.insert(format!("{}{}", base, strand),
                                csr_from_triplets(n_rows, n_cols, &triplets));
                        }
                    }
                    for editing_type in EditingType::all_types() {
                        let mut reference_input = input.clone();
                        let bases = collect_strand_aware_base_layers(&mut reference_input).unwrap();
                        let (refs, alts, others) = build_onehot_masks(&ref_bases, &editing_type, n_cols);
                        let expected: Vec<_> = [&refs, &alts, &others].iter().map(|masks| {
                            let contributions: Vec<_> = bases.iter().map(|(base, matrix)| {
                                apply_column_mask(matrix, &masks[base])
                            }).collect();
                            SparseOps::parallel_sum_matrices(&contributions.iter().collect::<Vec<_>>()).unwrap()
                        }).collect();
                        let (reference, alternate, others) = compute_editing_matrices_vectorized(
                            &mut input.clone(), &ref_bases, &editing_type,
                        ).unwrap();
                        assert_eq!([reference, alternate, others].as_slice(), expected.as_slice(),
                            "type={:?}, shape={}x{}, layout={}", editing_type, n_rows, n_cols, layout);
                    }
                }
            }
        }
    }

    proptest::proptest! {
        #[test]
        fn fused_editing_matrices_match_dense_counts(
            n_rows in 1usize..8,
            n_cols in 1usize..20,
            type_idx in 0usize..6,
            seeds in proptest::collection::vec(0u32..200, 8),
        ) {
            let editing_type = EditingType::all_types()[type_idx].clone();
            let ref_bases: Vec<char> = (0..n_cols)
                .map(|col| ['A', 'T', 'G', 'C', 'N'][(col + seeds[0] as usize) % 5])
                .collect();
            let mut input = AnnDataContainer::new(n_rows, n_cols);
            let mut expected = vec![[0u32; 3]; n_rows * n_cols];
            for (base_idx, base) in ['A', 'T', 'G', 'C'].iter().enumerate() {
                for strand in 0..2 {
                    let seed = seeds[base_idx * 2 + strand];
                    // Always retain one layer, but vary the remaining layers.
                    if seed % 3 == 0 && (base_idx != 0 || strand != 1) {
                        continue;
                    }
                    let mut triplets = Vec::new();
                    for row in 0..n_rows {
                        for col in 0..n_cols {
                            let value = (seed + row as u32 * 5 + col as u32 * 7) % 17;
                            if value % 4 == 0 { continue; }
                            triplets.push((row, col, value));
                            let category = if *base == ref_bases[col] {
                                0
                            } else if *base == editing_type.get_alt_base_for_ref(ref_bases[col]) {
                                1
                            } else {
                                2
                            };
                            expected[row * n_cols + col][category] += value;
                        }
                    }
                    input.layers.insert(format!("{}{}", base, strand),
                        csr_from_triplets(n_rows, n_cols, &triplets));
                }
            }
            let (reference, alternate, others) = compute_editing_matrices_vectorized(
                &mut input, &ref_bases, &editing_type,
            ).unwrap();
            for (category, matrix) in [&reference, &alternate, &others].iter().enumerate() {
                proptest::prop_assert_eq!(matrix.nnz(),
                    expected.iter().filter(|counts| counts[category] > 0).count());
                for row in 0..n_rows {
                    for col in 0..n_cols {
                        proptest::prop_assert_eq!(matrix_value(matrix, row, col),
                            expected[row * n_cols + col][category]);
                    }
                }
            }
        }
    }

    fn csr_from_triplets(
        n_rows: usize,
        n_cols: usize,
        triplets: &[(usize, usize, u32)],
    ) -> CsrMatrix<u32> {
        SparseOps::from_triplets_u32(n_rows, n_cols, triplets.to_vec())
            .expect("Failed to build CSR matrix for test")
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

    fn build_adata(ref_base: &str, layers: Vec<(&str, CsrMatrix<u32>)>) -> AnnDataContainer {
        let mut adata = AnnDataContainer::new(1, 1);
        adata.obs_names = vec!["cell_0".into()];
        adata.var_names = vec!["chr1:1".into()];
        adata.obs = DataFrame::new(vec![
            Series::new("obs_names".into(), &["cell_0"]).into_column()
        ])
        .expect("Failed to build obs dataframe for test");
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &[ref_base]).into_column(),
            Series::new("is_editing_site".into(), &[true]).into_column(),
            Series::new("filter_pass".into(), &[true]).into_column(),
        ])
        .expect("Failed to build var dataframe for test");
        for (name, matrix) in layers {
            adata.layers.insert(name.to_string(), matrix);
        }
        adata
    }

    #[test]
    fn strand_layers_are_summed_prior_to_assignment() {
        let a1 = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let a0 = csr_from_triplets(1, 1, &[(0, 0, 3)]);
        let g1 = csr_from_triplets(1, 1, &[(0, 0, 4)]);
        let g0 = csr_from_triplets(1, 1, &[(0, 0, 5)]);

        let adata = build_adata("A", vec![("A1", a1), ("A0", a0), ("G1", g1), ("G0", g0)]);

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 5);
        assert_eq!(matrix_value(alt_layer, 0, 0), 9);
        assert_eq!(others_layer.nnz(), 0);

        let x_matrix = result.x.expect("missing X matrix");
        assert_eq!(x_matrix.nrows(), 1);
        assert_eq!(x_matrix.ncols(), 1);
        assert_eq!(x_matrix.csr_data().2[0], 9f64);
    }

    #[test]
    fn negative_only_layers_are_handled() {
        let a0 = csr_from_triplets(1, 1, &[(0, 0, 7)]);

        let adata = build_adata("A", vec![("A0", a0)]);

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 7);
        assert_eq!(alt_layer.nnz(), 0);
    }

    #[test]
    fn observation_sums_respect_filter_pass_mask() {
        let mut adata = AnnDataContainer::new(2, 2);
        adata.obs_names = vec!["cell0".into(), "cell1".into()];
        adata.var_names = vec!["chr1:1".into(), "chr1:2".into()];
        adata.obs = DataFrame::new(vec![
            Series::new("obs_names".into(), &["cell0", "cell1"]).into_column()
        ])
        .expect("Failed to build obs dataframe for test");
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1", "chr1:2"]).into_column(),
            Series::new("ref".into(), &["A", "A"]).into_column(),
            Series::new("is_editing_site".into(), &[true, true]).into_column(),
            Series::new("filter_pass".into(), &[true, false]).into_column(),
        ])
        .expect("Failed to build var dataframe for test");

        let ref_triplets = vec![(0, 0, 8), (0, 1, 5), (1, 0, 4), (1, 1, 6)];
        let alt_triplets = vec![(0, 0, 2), (0, 1, 5), (1, 0, 1), (1, 1, 3)];
        let others_triplets: Vec<(usize, usize, u32)> = Vec::new();

        adata
            .layers
            .insert("ref".into(), csr_from_triplets(2, 2, &ref_triplets));
        adata
            .layers
            .insert("alt".into(), csr_from_triplets(2, 2, &alt_triplets));
        adata
            .layers
            .insert("others".into(), csr_from_triplets(2, 2, &others_triplets));

        let adata = calculate_observation_sums_vectorized(adata)
            .expect("observation sums calculation failed");

        let ref_values = adata
            .obs
            .column("ref")
            .expect("missing ref column")
            .u32()
            .expect("ref column not u32");
        let alt_values = adata
            .obs
            .column("alt")
            .expect("missing alt column")
            .u32()
            .expect("alt column not u32");

        assert_eq!(ref_values.get(0), Some(8));
        assert_eq!(ref_values.get(1), Some(4));
        assert_eq!(alt_values.get(0), Some(2));
        assert_eq!(alt_values.get(1), Some(1));

        let adata = calculate_scei(adata).expect("scEI calculation failed");
        let scei_col = adata.obs.column("scEI").expect("missing scEI column");
        let scei_values: Vec<f32> = scei_col
            .f32()
            .expect("scEI column not float")
            .into_iter()
            .map(|value| value.unwrap_or(0.0))
            .collect();
        assert!((scei_values[0] - 0.2).abs() < f32::EPSILON);
        assert!((scei_values[1] - 0.2).abs() < f32::EPSILON);
    }

    #[test]
    fn complementary_ref_alt_mapping_for_ag() {
        let mut adata = AnnDataContainer::new(1, 1);
        adata.var_names = vec!["chr1:1".into()];
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["T"]).into_column(),
            Series::new("Coverage".into(), &[10u32]).into_column(),
            Series::new("A".into(), &[1u32]).into_column(),
            Series::new("G".into(), &[0u32]).into_column(),
            Series::new("T".into(), &[6u32]).into_column(),
            Series::new("C".into(), &[4u32]).into_column(),
        ])
        .expect("Failed to construct var dataframe for test");

        let adata = apply_mismatch_filtering(adata, &EditingType::AG, 0.4, 0.2, 0.5, 5)
            .expect("mismatch filtering failed");

        let filter_pass = adata
            .var
            .column("filter_pass")
            .expect("missing filter_pass column")
            .bool()
            .expect("filter_pass not boolean")
            .into_iter()
            .map(|value| value.unwrap_or(false))
            .collect::<Vec<bool>>();
        assert_eq!(filter_pass, vec![true]);

        let mismatch = adata
            .var
            .column("Mismatch")
            .expect("missing mismatch column")
            .str()
            .expect("Mismatch column not utf8")
            .into_iter()
            .map(|value| value.unwrap_or(""))
            .collect::<Vec<&str>>();
        assert_eq!(mismatch, vec!["TC"]);
    }

    #[test]
    fn mismatch_filter_rejects_unexpected_alt_base() {
        let mut adata = AnnDataContainer::new(1, 1);
        adata.var_names = vec!["chr1:1".into()];
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["A"]).into_column(),
            Series::new("Coverage".into(), &[20u32]).into_column(),
            Series::new("A".into(), &[12u32]).into_column(),
            Series::new("G".into(), &[0u32]).into_column(),
            Series::new("T".into(), &[0u32]).into_column(),
            Series::new("C".into(), &[8u32]).into_column(),
        ])
        .expect("Failed to construct var dataframe for test");

        let adata = apply_mismatch_filtering(adata, &EditingType::AG, 0.6, 0.1, 0.4, 5)
            .expect("mismatch filtering failed");

        let filter_pass = adata
            .var
            .column("filter_pass")
            .expect("missing filter_pass column")
            .bool()
            .expect("filter_pass not boolean")
            .into_iter()
            .map(|value| value.unwrap_or(false))
            .collect::<Vec<bool>>();
        assert_eq!(filter_pass, vec![false]);

        let mismatch = adata
            .var
            .column("Mismatch")
            .expect("missing mismatch column")
            .str()
            .expect("Mismatch column not utf8")
            .into_iter()
            .map(|value| value.unwrap_or(""))
            .collect::<Vec<&str>>();
        assert_eq!(mismatch, vec!["-"]);
    }

    #[test]
    fn filter_pass_column_reflects_thresholds() {
        let mut adata = AnnDataContainer::new(1, 2);
        adata.var_names = vec!["chr1:1".into(), "chr1:2".into()];
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1", "chr1:2"]).into_column(),
            Series::new("ref".into(), &["A", "A"]).into_column(),
            Series::new("Coverage".into(), &[20u32, 20u32]).into_column(),
            Series::new("A".into(), &[15u32, 19u32]).into_column(),
            Series::new("G".into(), &[5u32, 1u32]).into_column(),
            Series::new("T".into(), &[0u32, 0u32]).into_column(),
            Series::new("C".into(), &[0u32, 0u32]).into_column(),
        ])
        .expect("Failed to construct var dataframe for test");

        let adata = apply_mismatch_filtering(adata, &EditingType::AG, 0.1, 0.2, 0.5, 10)
            .expect("mismatch filtering failed");

        let filter_pass = adata
            .var
            .column("filter_pass")
            .expect("missing filter_pass column")
            .bool()
            .expect("filter_pass not boolean")
            .into_iter()
            .map(|value| value.unwrap_or(false))
            .collect::<Vec<bool>>();
        assert_eq!(filter_pass, vec![true, false]);

        let mismatch = adata
            .var
            .column("Mismatch")
            .expect("missing mismatch column")
            .str()
            .expect("Mismatch column not utf8")
            .into_iter()
            .map(|value| value.unwrap_or(""))
            .collect::<Vec<&str>>();
        assert_eq!(mismatch, vec!["AG", "-"]);
    }

    // NEW COMPREHENSIVE TESTS FOR CORRECTED REF/ALT/OBS LOGIC

    #[test]
    fn test_ag_editing_ref_a_correct_assignment() {
        // Test AG editing with ref_base = A
        // ref layer should be A counts, alt layer should be G counts, obs should be T+C counts
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 100)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 10)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);

        let adata = build_adata(
            "A",
            vec![
                ("A1", a_matrix),
                ("G1", g_matrix),
                ("T1", t_matrix),
                ("C1", c_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 100, "ref should be A count");
        assert_eq!(matrix_value(alt_layer, 0, 0), 10, "alt should be G count");
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            5,
            "obs should be T+C count"
        );
    }

    #[test]
    fn test_ag_editing_ref_t_correct_assignment() {
        // Test AG editing with ref_base = T (complementary case)
        // ref layer should be T counts, alt layer should be C counts, obs should be A+G counts
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 100)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 10)]);

        let adata = build_adata(
            "T",
            vec![
                ("A1", a_matrix),
                ("G1", g_matrix),
                ("T1", t_matrix),
                ("C1", c_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(
            matrix_value(ref_layer, 0, 0),
            100,
            "ref should be T count (not A!)"
        );
        assert_eq!(
            matrix_value(alt_layer, 0, 0),
            10,
            "alt should be C count (not G!)"
        );
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            5,
            "obs should be A+G count"
        );
    }

    #[test]
    fn test_ac_editing_ref_a_correct_assignment() {
        // Test AC editing with ref_base = A
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 80)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 15)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);

        let adata = build_adata(
            "A",
            vec![
                ("A1", a_matrix),
                ("C1", c_matrix),
                ("T1", t_matrix),
                ("G1", g_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AC)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 80, "ref should be A count");
        assert_eq!(matrix_value(alt_layer, 0, 0), 15, "alt should be C count");
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            5,
            "obs should be T+G count"
        );
    }

    #[test]
    fn test_ac_editing_ref_t_correct_assignment() {
        // Test AC editing with ref_base = T (complementary case)
        // alt should be G (complement of C)
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 80)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 15)]);

        let adata = build_adata(
            "T",
            vec![
                ("A1", a_matrix),
                ("C1", c_matrix),
                ("T1", t_matrix),
                ("G1", g_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AC)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 80, "ref should be T count");
        assert_eq!(
            matrix_value(alt_layer, 0, 0),
            15,
            "alt should be G count (complement of C)"
        );
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            5,
            "obs should be A+C count"
        );
    }

    #[test]
    fn test_ct_editing_ref_c_correct_assignment() {
        // Test CT editing with ref_base = C
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 90)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 8)]);
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);

        let adata = build_adata(
            "C",
            vec![
                ("C1", c_matrix),
                ("T1", t_matrix),
                ("A1", a_matrix),
                ("G1", g_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::CT)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 90, "ref should be C count");
        assert_eq!(matrix_value(alt_layer, 0, 0), 8, "alt should be T count");
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            2,
            "obs should be A+G count"
        );
    }

    #[test]
    fn test_ct_editing_ref_g_correct_assignment() {
        // Test CT editing with ref_base = G (complementary case)
        // alt should be A (complement of T)
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 8)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 90)]);

        let adata = build_adata(
            "G",
            vec![
                ("C1", c_matrix),
                ("T1", t_matrix),
                ("A1", a_matrix),
                ("G1", g_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::CT)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 90, "ref should be G count");
        assert_eq!(
            matrix_value(alt_layer, 0, 0),
            8,
            "alt should be A count (complement of T)"
        );
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            2,
            "obs should be C+T count"
        );
    }

    #[test]
    fn test_ca_editing_ref_c_correct_assignment() {
        // Test CA editing with ref_base = C
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 85)]);
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 12)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);

        let adata = build_adata(
            "C",
            vec![
                ("C1", c_matrix),
                ("A1", a_matrix),
                ("T1", t_matrix),
                ("G1", g_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::CA)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        assert_eq!(matrix_value(ref_layer, 0, 0), 85, "ref should be C count");
        assert_eq!(matrix_value(alt_layer, 0, 0), 12, "alt should be A count");
        assert_eq!(
            matrix_value(others_layer, 0, 0),
            3,
            "obs should be T+G count"
        );
    }

    #[test]
    fn test_multi_site_different_ref_bases() {
        // Test with multiple sites having different ref bases in same dataset
        let a_matrix = csr_from_triplets(1, 3, &[(0, 0, 100), (0, 1, 2), (0, 2, 90)]);
        let g_matrix = csr_from_triplets(1, 3, &[(0, 0, 10), (0, 1, 3), (0, 2, 1)]);
        let t_matrix = csr_from_triplets(1, 3, &[(0, 0, 2), (0, 1, 100), (0, 2, 8)]);
        let c_matrix = csr_from_triplets(1, 3, &[(0, 0, 3), (0, 1, 10), (0, 2, 1)]);

        let mut adata = AnnDataContainer::new(1, 3);
        adata.obs_names = vec!["cell_0".into()];
        adata.var_names = vec!["chr1:1".into(), "chr1:2".into(), "chr1:3".into()];
        adata.obs = DataFrame::new(vec![
            Series::new("obs_names".into(), &["cell_0"]).into_column()
        ])
        .expect("Failed to build obs");
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1", "chr1:2", "chr1:3"]).into_column(),
            Series::new("ref".into(), &["A", "T", "C"]).into_column(), // Mixed ref bases
            Series::new("is_editing_site".into(), &[true, true, false]).into_column(),
            Series::new("filter_pass".into(), &[true, true, false]).into_column(),
        ])
        .expect("Failed to build var");

        adata.layers.insert("A1".to_string(), a_matrix);
        adata.layers.insert("G1".to_string(), g_matrix);
        adata.layers.insert("T1".to_string(), t_matrix);
        adata.layers.insert("C1".to_string(), c_matrix);

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");
        let others_layer = result.layers.get("others").expect("missing others layer");

        // Site 0: ref=A, so ref_count=A=100, alt_count=G=10, obs=T+C=5
        assert_eq!(matrix_value(ref_layer, 0, 0), 100);
        assert_eq!(matrix_value(alt_layer, 0, 0), 10);
        assert_eq!(matrix_value(others_layer, 0, 0), 5);

        // Site 1: ref=T, so ref_count=T=100, alt_count=C=10, obs=A+G=5
        assert_eq!(matrix_value(ref_layer, 0, 1), 100);
        assert_eq!(matrix_value(alt_layer, 0, 1), 10);
        assert_eq!(matrix_value(others_layer, 0, 1), 5);

        // Site 2: ref=C, should be filtered out by editing type AG, but if present:
        // For AG editing, C is not a valid ref base, so get_alt_base_for_ref returns 'N'
        // The logic should skip this site (no triplets added)
        assert_eq!(matrix_value(ref_layer, 0, 2), 0);
        assert_eq!(matrix_value(alt_layer, 0, 2), 0);
        assert_eq!(matrix_value(others_layer, 0, 2), 0);
    }

    #[test]
    fn test_mask_based_optimization_sparse_efficiency() {
        // Test that the mask-based approach maintains sparsity
        // Create a dataset with many zeros to test sparse efficiency
        let mut triplets_a = vec![];
        let mut triplets_g = vec![];
        let mut triplets_t = vec![];
        let mut triplets_c = vec![];

        // Only 10% of cells have non-zero values at each position
        for cell_idx in 0..100 {
            if cell_idx % 10 == 0 {
                triplets_a.push((cell_idx, 0, 50));
                triplets_g.push((cell_idx, 0, 5));
            }
            if cell_idx % 10 == 1 {
                triplets_t.push((cell_idx, 1, 50));
                triplets_c.push((cell_idx, 1, 5));
            }
        }

        let a_matrix = csr_from_triplets(100, 2, &triplets_a);
        let g_matrix = csr_from_triplets(100, 2, &triplets_g);
        let t_matrix = csr_from_triplets(100, 2, &triplets_t);
        let c_matrix = csr_from_triplets(100, 2, &triplets_c);

        let mut adata = AnnDataContainer::new(100, 2);
        adata.obs_names = (0..100).map(|i| format!("cell_{}", i)).collect();
        adata.var_names = vec!["chr1:1".into(), "chr1:2".into()];
        adata.obs = DataFrame::new(vec![Series::new(
            "obs_names".into(),
            adata.obs_names.clone(),
        )
        .into_column()])
        .expect("Failed to build obs");
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1", "chr1:2"]).into_column(),
            Series::new("ref".into(), &["A", "T"]).into_column(),
            Series::new("is_editing_site".into(), &[true, true]).into_column(),
            Series::new("filter_pass".into(), &[true, true]).into_column(),
        ])
        .expect("Failed to build var");

        adata.layers.insert("A1".to_string(), a_matrix);
        adata.layers.insert("G1".to_string(), g_matrix);
        adata.layers.insert("T1".to_string(), t_matrix);
        adata.layers.insert("C1".to_string(), c_matrix);

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG)
            .expect("ref/alt matrix calculation failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");

        // Verify sparsity is maintained
        let total_elements = 100 * 2;
        let ref_nnz = ref_layer.nnz();
        let alt_nnz = alt_layer.nnz();

        assert!(ref_nnz < total_elements / 5, "ref matrix should be sparse");
        assert!(alt_nnz < total_elements / 5, "alt matrix should be sparse");

        // Verify correctness for specific cells
        // Cell 0 should have ref=50, alt=5 at position 0
        assert_eq!(matrix_value(ref_layer, 0, 0), 50);
        assert_eq!(matrix_value(alt_layer, 0, 0), 5);

        // Cell 1 should have ref=50, alt=5 at position 1
        assert_eq!(matrix_value(ref_layer, 1, 1), 50);
        assert_eq!(matrix_value(alt_layer, 1, 1), 5);
    }

    #[test]
    fn test_all_six_editing_types_with_mask_optimization() {
        // Comprehensive test for all 6 editing types with proper base count setup

        // AG editing with ref=A: A=100(ref), G=10(alt), T=2+C=3=5(obs)
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 100)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 10)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);

        let adata = build_adata(
            "A",
            vec![
                ("A1", a_matrix.clone()),
                ("G1", g_matrix.clone()),
                ("T1", t_matrix.clone()),
                ("C1", c_matrix.clone()),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG).expect("AG/A failed");
        assert_eq!(matrix_value(result.layers.get("ref").unwrap(), 0, 0), 100);
        assert_eq!(matrix_value(result.layers.get("alt").unwrap(), 0, 0), 10);
        assert_eq!(matrix_value(result.layers.get("others").unwrap(), 0, 0), 5);

        // AG editing with ref=T: T=100(ref), C=10(alt), A=2+G=3=5(obs)
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 2)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 3)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 100)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 10)]);

        let adata = build_adata(
            "T",
            vec![
                ("A1", a_matrix),
                ("G1", g_matrix),
                ("T1", t_matrix),
                ("C1", c_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::AG).expect("AG/T failed");
        assert_eq!(matrix_value(result.layers.get("ref").unwrap(), 0, 0), 100);
        assert_eq!(matrix_value(result.layers.get("alt").unwrap(), 0, 0), 10);
        assert_eq!(matrix_value(result.layers.get("others").unwrap(), 0, 0), 5);

        // CT editing with ref=C: C=90(ref), T=8(alt), A=1+G=1=2(obs)
        let a_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);
        let g_matrix = csr_from_triplets(1, 1, &[(0, 0, 1)]);
        let t_matrix = csr_from_triplets(1, 1, &[(0, 0, 8)]);
        let c_matrix = csr_from_triplets(1, 1, &[(0, 0, 90)]);

        let adata = build_adata(
            "C",
            vec![
                ("A1", a_matrix),
                ("G1", g_matrix),
                ("T1", t_matrix),
                ("C1", c_matrix),
            ],
        );

        let result = calculate_ref_alt_matrices(adata, &EditingType::CT).expect("CT/C failed");
        assert_eq!(matrix_value(result.layers.get("ref").unwrap(), 0, 0), 90);
        assert_eq!(matrix_value(result.layers.get("alt").unwrap(), 0, 0), 8);
        assert_eq!(matrix_value(result.layers.get("others").unwrap(), 0, 0), 2);
    }

    // ===== New comprehensive tests added before refactoring =====

    // --- apply_column_mask ---

    #[test]
    fn test_apply_column_mask_all_true() {
        let m = csr_from_triplets(2, 3, &[(0, 0, 1), (0, 1, 2), (0, 2, 3), (1, 0, 4), (1, 2, 5)]);
        let mask = vec![true, true, true];
        let result = apply_column_mask(&m, &mask);
        assert_eq!(result.nnz(), m.nnz());
        assert_eq!(matrix_value(&result, 0, 0), 1);
        assert_eq!(matrix_value(&result, 0, 1), 2);
        assert_eq!(matrix_value(&result, 0, 2), 3);
        assert_eq!(matrix_value(&result, 1, 0), 4);
        assert_eq!(matrix_value(&result, 1, 2), 5);
    }

    #[test]
    fn test_apply_column_mask_all_false() {
        let m = csr_from_triplets(2, 3, &[(0, 0, 1), (0, 1, 2), (1, 2, 3)]);
        let mask = vec![false, false, false];
        let result = apply_column_mask(&m, &mask);
        assert_eq!(result.nnz(), 0);
    }

    #[test]
    fn test_apply_column_mask_selective() {
        let m = csr_from_triplets(2, 4, &[
            (0, 0, 10), (0, 1, 20), (0, 2, 30), (0, 3, 40),
            (1, 0, 50), (1, 1, 60), (1, 2, 70), (1, 3, 80),
        ]);
        let mask = vec![true, false, false, true];
        let result = apply_column_mask(&m, &mask);
        assert_eq!(matrix_value(&result, 0, 0), 10);
        assert_eq!(matrix_value(&result, 0, 1), 0);  // masked out
        assert_eq!(matrix_value(&result, 0, 2), 0);  // masked out
        assert_eq!(matrix_value(&result, 0, 3), 40);
        assert_eq!(matrix_value(&result, 1, 0), 50);
        assert_eq!(matrix_value(&result, 1, 3), 80);
    }

    #[test]
    fn test_apply_column_mask_on_empty_matrix() {
        let m = CsrMatrix::<u32>::zeros(3, 3);
        let mask = vec![true, true, true];
        let result = apply_column_mask(&m, &mask);
        assert_eq!(result.nnz(), 0);
        assert_eq!(result.nrows(), 3);
        assert_eq!(result.ncols(), 3);
    }

    // --- build_onehot_masks ---

    #[test]
    fn test_build_onehot_masks_ag_ref_a() {
        let ref_bases = vec!['A'];
        let (ref_masks, alt_masks, others_masks) = build_onehot_masks(&ref_bases, &EditingType::AG, 1);
        // ref base = A, alt base = G for AG editing
        assert_eq!(ref_masks[&'A'], vec![true]);
        assert_eq!(ref_masks[&'G'], vec![false]);
        assert_eq!(alt_masks[&'G'], vec![true]);
        assert_eq!(alt_masks[&'A'], vec![false]);
        // Others: T and C
        assert_eq!(others_masks[&'T'], vec![true]);
        assert_eq!(others_masks[&'C'], vec![true]);
        assert_eq!(others_masks[&'A'], vec![false]);
        assert_eq!(others_masks[&'G'], vec![false]);
    }

    #[test]
    fn test_build_onehot_masks_ag_ref_t() {
        let ref_bases = vec!['T'];
        let (ref_masks, alt_masks, others_masks) = build_onehot_masks(&ref_bases, &EditingType::AG, 1);
        // For AG editing with ref=T, alt=C (complementary)
        assert_eq!(ref_masks[&'T'], vec![true]);
        assert_eq!(alt_masks[&'C'], vec![true]);
        assert_eq!(others_masks[&'A'], vec![true]);
        assert_eq!(others_masks[&'G'], vec![true]);
    }

    #[test]
    fn test_build_onehot_masks_ct_ref_c() {
        let ref_bases = vec!['C'];
        let (ref_masks, alt_masks, others_masks) = build_onehot_masks(&ref_bases, &EditingType::CT, 1);
        assert_eq!(ref_masks[&'C'], vec![true]);
        assert_eq!(alt_masks[&'T'], vec![true]);
        assert_eq!(others_masks[&'A'], vec![true]);
        assert_eq!(others_masks[&'G'], vec![true]);
    }

    #[test]
    fn test_build_onehot_masks_mixed_ref_bases() {
        let ref_bases = vec!['A', 'T', 'A'];
        let (ref_masks, alt_masks, _) = build_onehot_masks(&ref_bases, &EditingType::AG, 3);
        assert_eq!(ref_masks[&'A'], vec![true, false, true]);
        assert_eq!(ref_masks[&'T'], vec![false, true, false]);
        assert_eq!(alt_masks[&'G'], vec![true, false, true]);
        assert_eq!(alt_masks[&'C'], vec![false, true, false]);
    }

    #[test]
    fn test_build_onehot_masks_unknown_ref_base() {
        // N ref base: get_alt_base_for_ref returns 'N', so no alt mask set
        let ref_bases = vec!['N'];
        let (ref_masks, alt_masks, others_masks) = build_onehot_masks(&ref_bases, &EditingType::AG, 1);
        // N is not in bases [A,T,G,C], so no ref mask set
        assert_eq!(ref_masks[&'A'], vec![false]);
        assert_eq!(ref_masks[&'T'], vec![false]);
        // alt_base is 'N' so no alt mask set  
        assert_eq!(alt_masks[&'A'], vec![false]);
        assert_eq!(alt_masks[&'G'], vec![false]);
        // All 4 bases are others (since none is ref or alt=N)
        assert_eq!(others_masks[&'A'], vec![true]);
        assert_eq!(others_masks[&'T'], vec![true]);
        assert_eq!(others_masks[&'G'], vec![true]);
        assert_eq!(others_masks[&'C'], vec![true]);
    }

    // --- classify_mismatch_fast edge cases ---

    /// Helper: build slices from a single-row DataFrame and call classify_mismatch_fast
    fn classify_from_df(
        var_df: &DataFrame,
        editing_type: &EditingType,
        max_other: f32,
        min_edited: f32,
        min_ref: f32,
        min_cov: u32,
    ) -> MismatchClassification {
        let cov = extract_u32_column(var_df, "Coverage").unwrap();
        let refs = extract_str_column(var_df, "ref").unwrap();
        let a = extract_u32_column(var_df, "A").unwrap();
        let t = extract_u32_column(var_df, "T").unwrap();
        let g = extract_u32_column(var_df, "G").unwrap();
        let c = extract_u32_column(var_df, "C").unwrap();
        classify_mismatch_fast(0, &cov, &refs, &a, &t, &g, &c, editing_type, max_other, min_edited, min_ref, min_cov)
    }

    #[test]
    fn test_classify_mismatch_insufficient_coverage() {
        let var_df = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["A"]).into_column(),
            Series::new("Coverage".into(), &[3u32]).into_column(),
            Series::new("A".into(), &[2u32]).into_column(),
            Series::new("G".into(), &[1u32]).into_column(),
            Series::new("T".into(), &[0u32]).into_column(),
            Series::new("C".into(), &[0u32]).into_column(),
        ]).unwrap();
        let result = classify_from_df(&var_df, &EditingType::AG, 0.1, 0.1, 0.1, 5);
        assert!(!result.filter_pass);
        assert_eq!(result.label, "-");
    }

    #[test]
    fn test_classify_mismatch_ref_base_n() {
        let var_df = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["N"]).into_column(),
            Series::new("Coverage".into(), &[100u32]).into_column(),
            Series::new("A".into(), &[50u32]).into_column(),
            Series::new("G".into(), &[50u32]).into_column(),
            Series::new("T".into(), &[0u32]).into_column(),
            Series::new("C".into(), &[0u32]).into_column(),
        ]).unwrap();
        let result = classify_from_df(&var_df, &EditingType::AG, 0.1, 0.1, 0.1, 5);
        assert!(!result.filter_pass);
    }

    #[test]
    fn test_classify_mismatch_passes_all_thresholds() {
        let var_df = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["A"]).into_column(),
            Series::new("Coverage".into(), &[100u32]).into_column(),
            Series::new("A".into(), &[80u32]).into_column(),
            Series::new("G".into(), &[18u32]).into_column(),
            Series::new("T".into(), &[1u32]).into_column(),
            Series::new("C".into(), &[1u32]).into_column(),
        ]).unwrap();
        let result = classify_from_df(&var_df, &EditingType::AG, 0.1, 0.01, 0.01, 5);
        assert!(result.filter_pass);
        assert_eq!(result.label, "AG");
    }

    #[test]
    fn test_classify_mismatch_too_many_others() {
        let var_df = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["A"]).into_column(),
            Series::new("Coverage".into(), &[100u32]).into_column(),
            Series::new("A".into(), &[50u32]).into_column(),
            Series::new("G".into(), &[10u32]).into_column(),
            Series::new("T".into(), &[20u32]).into_column(),
            Series::new("C".into(), &[20u32]).into_column(),
        ]).unwrap();
        // others = T+C = 40, threshold = 0.1 * 100 = 10 => 40 > 10 => fail
        let result = classify_from_df(&var_df, &EditingType::AG, 0.1, 0.01, 0.01, 5);
        assert!(!result.filter_pass);
    }

    // --- extract_u32_column / extract_str_column ---

    #[test]
    fn test_extract_u32_column_basic() {
        let df = DataFrame::new(vec![
            Series::new("Coverage".into(), &[10u32, 20u32, 30u32]).into_column(),
        ]).unwrap();
        let result = extract_u32_column(&df, "Coverage").unwrap();
        assert_eq!(result, vec![10, 20, 30]);
    }

    #[test]
    fn test_extract_u32_column_missing_column() {
        let df = DataFrame::new(vec![
            Series::new("A".into(), &[1u32]).into_column(),
        ]).unwrap();
        assert!(extract_u32_column(&df, "NonExistent").is_err());
    }

    #[test]
    fn test_extract_str_column_basic() {
        let df = DataFrame::new(vec![
            Series::new("ref".into(), &["A", "G", "N"]).into_column(),
        ]).unwrap();
        let result = extract_str_column(&df, "ref").unwrap();
        assert_eq!(result, vec!["A", "G", "N"]);
    }

    #[test]
    fn test_extract_str_column_null_defaults_to_n() {
        let s = Series::new("ref".into(), &[Some("A"), None, Some("C")]);
        let df = DataFrame::new(vec![s.into_column()]).unwrap();
        let result = extract_str_column(&df, "ref").unwrap();
        assert_eq!(result, vec!["A", "N", "C"]);
    }

    // --- collect_strand_aware_base_layers ---

    #[test]
    fn test_collect_strand_aware_base_layers_both_strands() {
        let mut adata = AnnDataContainer::new(2, 2);
        adata.layers.insert("A0".into(), csr_from_triplets(2, 2, &[(0, 0, 3)]));
        adata.layers.insert("A1".into(), csr_from_triplets(2, 2, &[(0, 0, 7)]));
        let layers = collect_strand_aware_base_layers(&mut adata).unwrap();
        assert_eq!(layers.len(), 1); // Only A has layers
        assert_eq!(layers[0].0, 'A');
        assert_eq!(matrix_value(&layers[0].1, 0, 0), 10); // 3 + 7
        // Layers should be removed from adata
        assert!(adata.layers.is_empty());
    }

    #[test]
    fn test_collect_strand_aware_base_layers_single_strand() {
        let mut adata = AnnDataContainer::new(2, 2);
        adata.layers.insert("G1".into(), csr_from_triplets(2, 2, &[(1, 1, 5)]));
        let layers = collect_strand_aware_base_layers(&mut adata).unwrap();
        assert_eq!(layers.len(), 1);
        assert_eq!(layers[0].0, 'G');
        assert_eq!(matrix_value(&layers[0].1, 1, 1), 5);
        assert!(adata.layers.is_empty());
    }

    #[test]
    fn test_collect_strand_aware_base_layers_empty() {
        let mut adata = AnnDataContainer::new(2, 2);
        let layers = collect_strand_aware_base_layers(&mut adata).unwrap();
        assert!(layers.is_empty());
    }

    // --- combined_filter_mask ---

    #[test]
    fn test_combined_filter_mask_both_true() {
        let var_df = DataFrame::new(vec![
            Series::new("is_editing_site".into(), &[true, false, true]).into_column(),
            Series::new("filter_pass".into(), &[true, true, false]).into_column(),
        ]).unwrap();
        let mask = combined_filter_mask(&var_df).unwrap();
        assert_eq!(mask, vec![true, false, false]);
    }

    #[test]
    fn test_combined_filter_mask_missing_column() {
        let var_df = DataFrame::new(vec![
            Series::new("is_editing_site".into(), &[true]).into_column(),
        ]).unwrap();
        assert!(combined_filter_mask(&var_df).is_err());
    }

    // --- scEI calculation ---

    #[test]
    #[allow(deprecated)]
    fn test_scei_legacy_roundtrip_preserves_values_and_labels() {
        let mut adata = AnnDataContainer::new(4, 1);
        adata.obs = DataFrame::new(vec![
            Series::new("obs_names".into(), &["CEI", "scEI", "001", "NA"]).into_column(),
            Series::new("ref".into(), &[Some(3u32), Some(0), None, Some(9)]).into_column(),
            Series::new("alt".into(), &[1u32, 0, 2, 1]).into_column(),
            Series::new("CEI".into(), &[99f32; 4]).into_column(),
            Series::new("scEI".into(), &[98f32; 4]).into_column(),
        ]).unwrap();
        let canonical = calculate_scei(adata).unwrap();
        assert!(canonical.obs.column("CEI").is_err());
        let values = canonical.obs.column("scEI").unwrap().f32().unwrap();
        assert_eq!(values.get(0), Some(0.25));
        assert!(values.get(1).unwrap().is_nan());
        assert_eq!(values.get(2), Some(0.0));
        assert_eq!(values.get(3), Some(0.1));
        let legacy = calculate_cei(canonical.clone()).unwrap();
        assert!(legacy.obs.column("scEI").is_err());
        let roundtrip = calculate_scei(legacy).unwrap();
        assert!(canonical.obs.equals_missing(&roundtrip.obs));
        assert_eq!(roundtrip.obs.column("obs_names").unwrap().str().unwrap().get(0), Some("CEI"));
    }

    #[test]
    fn test_calculate_scei_zero_denominator() {
        let mut adata = AnnDataContainer::new(2, 1);
        adata.obs = DataFrame::new(vec![
            Series::new("obs_names".into(), &["c0", "c1"]).into_column(),
            Series::new("ref".into(), &[0u32, 0u32]).into_column(),
            Series::new("alt".into(), &[0u32, 5u32]).into_column(),
        ]).unwrap();
        let result = calculate_scei(adata).unwrap();
        let scei = result.obs.column("scEI").unwrap().f32().unwrap();
        // 0/(0+0) produces NaN (division by zero), fill_null only catches null not NaN
        assert!(scei.get(0).unwrap().is_nan());
        assert_eq!(scei.get(1), Some(1.0)); // 5/(0+5)=1.0
    }

    // --- calculate_site_mismatch_stats ---

    #[test]
    fn test_calculate_site_mismatch_stats_adds_columns() {
        let mut adata = AnnDataContainer::new(2, 2);
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["s0", "s1"]).into_column(),
        ]).unwrap();
        adata.layers.insert("ref".into(), csr_from_triplets(2, 2, &[(0, 0, 10), (1, 1, 20)]));
        adata.layers.insert("alt".into(), csr_from_triplets(2, 2, &[(0, 0, 3), (1, 1, 7)]));
        adata.layers.insert("others".into(), csr_from_triplets(2, 2, &[(0, 1, 1)]));
        let result = calculate_site_mismatch_stats(adata, 'A', 'G').unwrap();
        assert!(result.var.column("AG_ref").is_ok());
        assert!(result.var.column("AG_alt").is_ok());
        assert!(result.var.column("AG_others").is_ok());
        let ref_col = result.var.column("AG_ref").unwrap().u32().unwrap();
        assert_eq!(ref_col.get(0), Some(10));
        assert_eq!(ref_col.get(1), Some(20));
    }

    // --- mark_editing_sites ---

    #[test]
    fn test_mark_editing_sites_partial_match() {
        let mut adata = AnnDataContainer::new(1, 3);
        adata.var_names = vec!["chr1:100".into(), "chr1:200".into(), "chr1:300".into()];
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), adata.var_names.clone()).into_column(),
        ]).unwrap();
        let mut sites = HashSet::new();
        sites.insert("chr1:100".to_string());
        sites.insert("chr1:300".to_string());
        let result = mark_editing_sites(adata, &sites).unwrap();
        let is_editing = result.var.column("is_editing_site").unwrap().bool().unwrap();
        assert_eq!(is_editing.get(0), Some(true));
        assert_eq!(is_editing.get(1), Some(false));
        assert_eq!(is_editing.get(2), Some(true));
    }

    // --- convert_u32_to_f64_csr ---

    #[test]
    fn test_convert_u32_to_f64_preserves_structure() {
        let m = csr_from_triplets(2, 3, &[(0, 0, 100), (1, 2, 200)]);
        let f64_m = convert_u32_to_f64_csr(&m);
        assert_eq!(f64_m.nrows(), 2);
        assert_eq!(f64_m.ncols(), 3);
        assert_eq!(f64_m.nnz(), 2);
        assert_eq!(f64_m.csr_data().2[0], 100.0);
        assert_eq!(f64_m.csr_data().2[1], 200.0);
    }

    // --- Empty data edge cases ---

    #[test]
    fn test_calculate_ref_alt_matrices_no_base_layers_errors() {
        let mut adata = AnnDataContainer::new(2, 1);
        adata.var_names = vec!["chr1:1".into()];
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), &["chr1:1"]).into_column(),
            Series::new("ref".into(), &["A"]).into_column(),
            Series::new("is_editing_site".into(), &[true]).into_column(),
            Series::new("filter_pass".into(), &[true]).into_column(),
        ]).unwrap();
        // No base layers inserted
        let result = calculate_ref_alt_matrices(adata, &EditingType::AG);
        assert!(result.is_err());
    }

    // ===== End of new comprehensive tests =====

    #[test]
    fn test_large_scale_correctness() {
        // Test with a larger dataset to ensure scalability
        let n_cells = 500;
        let n_sites = 100;

        // Create random sparse data
        let mut triplets_a = vec![];
        let mut triplets_g = vec![];
        let triplets_t = vec![];
        let triplets_c = vec![];

        for site_idx in 0..n_sites {
            for cell_idx in 0..n_cells {
                if (cell_idx + site_idx) % 20 == 0 {
                    triplets_a.push((cell_idx, site_idx, 50));
                    triplets_g.push((cell_idx, site_idx, 5));
                }
            }
        }

        let a_matrix = csr_from_triplets(n_cells, n_sites, &triplets_a);
        let g_matrix = csr_from_triplets(n_cells, n_sites, &triplets_g);
        let t_matrix = csr_from_triplets(n_cells, n_sites, &triplets_t);
        let c_matrix = csr_from_triplets(n_cells, n_sites, &triplets_c);

        let mut adata = AnnDataContainer::new(n_cells, n_sites);
        adata.obs_names = (0..n_cells).map(|i| format!("cell_{}", i)).collect();
        adata.var_names = (0..n_sites).map(|i| format!("chr1:{}", i)).collect();

        adata.obs = DataFrame::new(vec![Series::new(
            "obs_names".into(),
            adata.obs_names.clone(),
        )
        .into_column()])
        .expect("Failed to build obs");

        let ref_bases: Vec<&str> = (0..n_sites).map(|_| "A").collect();
        adata.var = DataFrame::new(vec![
            Series::new("var_names".into(), adata.var_names.clone()).into_column(),
            Series::new("ref".into(), ref_bases).into_column(),
            Series::new("is_editing_site".into(), vec![true; n_sites]).into_column(),
            Series::new("filter_pass".into(), vec![true; n_sites]).into_column(),
        ])
        .expect("Failed to build var");

        adata.layers.insert("A1".to_string(), a_matrix);
        adata.layers.insert("G1".to_string(), g_matrix);
        adata.layers.insert("T1".to_string(), t_matrix);
        adata.layers.insert("C1".to_string(), c_matrix);

        let result =
            calculate_ref_alt_matrices(adata, &EditingType::AG).expect("Large scale test failed");

        let ref_layer = result.layers.get("ref").expect("missing ref layer");
        let alt_layer = result.layers.get("alt").expect("missing alt layer");

        // Verify the matrix dimensions
        assert_eq!(ref_layer.nrows(), n_cells);
        assert_eq!(ref_layer.ncols(), n_sites);
        assert_eq!(alt_layer.nrows(), n_cells);
        assert_eq!(alt_layer.ncols(), n_sites);

        // Verify sparsity is maintained
        let total_elements = n_cells * n_sites;
        assert!(ref_layer.nnz() < total_elements / 10);
        assert!(alt_layer.nnz() < total_elements / 10);
    }
}
