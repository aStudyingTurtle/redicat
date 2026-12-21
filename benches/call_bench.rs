//! Synthetic call-pipeline benchmarks; input cloning is excluded from timing.
//! Run with: cargo bench --bench call_bench

use criterion::{criterion_group, criterion_main, BatchSize, BenchmarkId, Criterion, Throughput};
use polars::prelude::*;
use redicat_lib::call::anndata_ops::AnnDataContainer;
use redicat_lib::call::{calculate_ref_alt_matrices, EditingType};
use redicat_lib::core::sparse::SparseOps;
use std::hint::black_box;

fn synthetic_counts(n_cells: usize, n_sites: usize) -> AnnDataContainer {
    let mut adata = AnnDataContainer::new(n_cells, n_sites);
    let refs: Vec<_> = (0..n_sites).map(|site| if site % 2 == 0 { "A" } else { "T" }).collect();
    adata.var = DataFrame::new(vec![
        Series::new("ref".into(), refs).into_column(),
        Series::new("is_editing_site".into(), vec![true; n_sites]).into_column(),
        Series::new("filter_pass".into(), vec![true; n_sites]).into_column(),
    ]).unwrap();
    for (base_idx, base) in ['A', 'T', 'G', 'C'].iter().enumerate() {
        for strand in 0..2 {
            let triplets = (0..n_cells).flat_map(|cell| {
                (0..100).map(move |idx| (
                    cell,
                    (cell * 7 + idx * 31 + base_idx) % n_sites,
                    ((idx + base_idx + strand) % 7 + 1) as u32,
                ))
            }).collect();
            adata.layers.insert(format!("{}{}", base, strand),
                SparseOps::from_triplets_u32(n_cells, n_sites, triplets).unwrap());
        }
    }
    adata
}

fn bench_call(c: &mut Criterion) {
    let mut group = c.benchmark_group("call_sparse");
    group.sample_size(10);
    for n_cells in [100, 1_000] {
        let input = synthetic_counts(n_cells, 50_000);
        let nnz: usize = input.layers.values().map(|matrix| matrix.nnz()).sum();
        group.throughput(Throughput::Elements(nnz as u64));
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            group.bench_function(BenchmarkId::new(format!("ref_alt_{threads}t"), n_cells), |b| {
                b.iter_batched(|| input.clone(), |adata| {
                    black_box(pool.install(|| calculate_ref_alt_matrices(adata, &EditingType::AG)).unwrap())
                }, BatchSize::LargeInput);
            });
            let matrix = &input.layers["A1"];
            group.throughput(Throughput::Elements(matrix.nnz() as u64));
            group.bench_function(BenchmarkId::new(format!("col_sums_{threads}t"), n_cells), |b| {
                b.iter(|| black_box(pool.install(|| SparseOps::compute_col_sums(black_box(matrix)))));
            });
            group.throughput(Throughput::Elements(nnz as u64));
        }
    }
    group.finish();
}

criterion_group!(benches, bench_call);
criterion_main!(benches);
