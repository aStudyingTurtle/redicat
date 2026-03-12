//! Criterion benchmarks for bam2mtx internals.
//!
//! Run with: `cargo bench --bench bam2mtx_bench`

use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};
use redicat_lib::bam2mtx::barcode::BarcodeProcessor;
use redicat_lib::bam2mtx::processor::{BaseCounts, PositionData, StrandBaseCounts};
use rustc_hash::FxHashMap;
use std::sync::Arc;

/// Build a synthetic batch of PositionData records.
///
/// Produces `n_positions` positions, each with `cells_per_position` active
/// cells drawn round-robin from a whitelist of `n_cells` barcodes.
fn synthetic_batch(
    n_positions: usize,
    n_cells: usize,
    cells_per_position: usize,
) -> (Vec<PositionData>, Arc<BarcodeProcessor>, Arc<Vec<String>>) {
    let barcodes: Vec<String> = (0..n_cells).map(|i| format!("CELL{:06}", i)).collect();
    let barcode_processor = Arc::new(BarcodeProcessor::from_vec(barcodes));
    let contig_names = Arc::new(vec!["chr1".to_string()]);

    let mut data = Vec::with_capacity(n_positions);
    for pos_idx in 0..n_positions {
        let mut counts: FxHashMap<u32, StrandBaseCounts> = FxHashMap::default();
        for c in 0..cells_per_position {
            let cell_id = ((pos_idx * 7 + c * 3) % n_cells) as u32;
            counts.insert(
                cell_id,
                StrandBaseCounts {
                    forward: BaseCounts {
                        a: ((pos_idx + c) % 5) as u32 + 1,
                        t: (c % 3) as u32,
                        g: ((pos_idx + c) % 4) as u32,
                        c: (c % 2) as u32,
                    },
                    reverse: BaseCounts {
                        a: (c % 2) as u32,
                        t: ((pos_idx + c) % 3) as u32,
                        g: 0,
                        c: ((pos_idx + c) % 2) as u32,
                    },
                },
            );
        }
        data.push(PositionData {
            contig_id: 0,
            pos: (pos_idx + 1) as u64,
            counts,
        });
    }

    (data, barcode_processor, contig_names)
}

// ---------------------------------------------------------------------------
// Benchmarks
// ---------------------------------------------------------------------------

use redicat_lib::bam2mtx::anndata_output::{AnnDataConfig, AnnDataConverter};

fn bench_streaming_ingest_and_finalize(c: &mut Criterion) {
    let mut group = c.benchmark_group("streaming_ingest");

    for &n_positions in &[1_000, 10_000, 50_000] {
        let n_cells = 5_000;
        let cells_per_pos = 20;

        let (data, bp, cn) = synthetic_batch(n_positions, n_cells, cells_per_pos);
        let nnz_estimate = n_positions * cells_per_pos * 4; // approx triplets

        group.throughput(Throughput::Elements(nnz_estimate as u64));
        group.bench_with_input(
            BenchmarkId::new("positions", n_positions),
            &data,
            |b, data| {
                b.iter(|| {
                    let config = AnnDataConfig {
                        stranded: true,
                        compression: None,
                        threads: 4,
                        chunk_size: 500,
                        matrix_density: 0.01,
                        batch_size: 500,
                        total_positions: n_positions,
                        triplet_spill_nnz: 100_000,
                    };
                    let _converter = AnnDataConverter::new(
                        config,
                        Arc::clone(&bp),
                        Arc::clone(&cn),
                    );
                    // Use the channel-based streaming API with a sync channel.
                    let (tx, rx) = crossbeam_channel::bounded(4);
                    let bp2 = Arc::clone(&bp);
                    let cn2 = Arc::clone(&cn);
                    let cfg2 = AnnDataConfig {
                        stranded: true,
                        compression: None,
                        threads: 4,
                        chunk_size: 500,
                        matrix_density: 0.01,
                        batch_size: 500,
                        total_positions: n_positions,
                        triplet_spill_nnz: 100_000,
                    };
                    let handle = std::thread::spawn(move || {
                        let conv = AnnDataConverter::new(cfg2, bp2, cn2);
                        let tmp = tempfile::NamedTempFile::new().unwrap();
                        let tmp_path = tmp.path().to_path_buf();
                        let _adata = conv.convert_streaming_channel(rx, &tmp_path).unwrap();
                    });
                    // Feed data
                    for chunk in data.chunks(500) {
                        let _ = tx.send(redicat_lib::bam2mtx::anndata_output::BuilderMsg::Batch(
                            chunk.to_vec(),
                        ));
                    }
                    let _ = tx.send(redicat_lib::bam2mtx::anndata_output::BuilderMsg::Done);
                    drop(tx);
                    handle.join().unwrap();
                });
            },
        );
    }
    group.finish();
}

criterion_group!(benches, bench_streaming_ingest_and_finalize);
criterion_main!(benches);
