//! Criterion benchmarks for bam2mtx internals.
//!
//! Run with: `cargo bench --bench bam2mtx_bench`

use criterion::{criterion_group, criterion_main, BatchSize, BenchmarkId, Criterion, Throughput};
use redicat_lib::bam2mtx::barcode::BarcodeProcessor;
use redicat_lib::bam2mtx::processor::{decode_base, BaseCounts, PositionData, StrandBaseCounts};
use rustc_hash::FxHashMap;
use std::hint::black_box;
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
    group.sample_size(10);

    for &n_positions in &[1_000, 10_000, 50_000] {
        let n_cells = 5_000;
        let cells_per_pos = 20;

        let (data, bp, cn) = synthetic_batch(n_positions, n_cells, cells_per_pos);
        let nnz_estimate = n_positions * cells_per_pos * 4; // approx triplets

        group.throughput(Throughput::Elements(nnz_estimate as u64));
        for (strategy, threshold) in [("in_memory", usize::MAX), ("spill", 100_000)] {
            group.bench_with_input(BenchmarkId::new(strategy, n_positions), &data, |b, data| {
                // Input cloning is setup, not ingestion. The measured work
                // includes the channel, sparse assembly, and H5AD writing.
                b.iter_batched(
                    || data.chunks(500).map(|chunk| chunk.to_vec()).collect::<Vec<_>>(),
                    |batches| {
                        let (tx, rx) = crossbeam_channel::bounded(4);
                        let bp2 = Arc::clone(&bp);
                        let cn2 = Arc::clone(&cn);
                        let cfg2 = AnnDataConfig {
                            stranded: true,
                            compression: None,
                            threads: 4,
                            chunk_size: 500,
                            batch_size: 500,
                            total_positions: n_positions,
                            triplet_spill_nnz: threshold,
                        };
                        let handle = std::thread::spawn(move || {
                            let conv = AnnDataConverter::new(cfg2, bp2, cn2);
                            let tmp = tempfile::NamedTempFile::new().unwrap();
                            let tmp_path = tmp.path().to_path_buf();
                            let _adata = conv.convert_streaming_channel(rx, &tmp_path).unwrap();
                        });
                        for chunk in batches {
                            tx.send(redicat_lib::bam2mtx::anndata_output::BuilderMsg::Batch(chunk))
                                .unwrap();
                        }
                        tx.send(redicat_lib::bam2mtx::anndata_output::BuilderMsg::Done).unwrap();
                        drop(tx);
                        handle.join().unwrap();
                    },
                    BatchSize::LargeInput,
                );
            });
        }
    }
    group.finish();
}

fn bench_base_decoding(c: &mut Criterion) {
    let mut group = c.benchmark_group("base_decoding");
    for read_len in [75, 150, 300] {
        let mut record = rust_htslib::bam::Record::new();
        record.set(b"read", None, &vec![b'A'; read_len], &vec![30; read_len]);
        group.bench_with_input(
            BenchmarkId::new("full_sequence", read_len), &record, |b, record| {
                b.iter(|| black_box(black_box(record).seq().as_bytes()[black_box(read_len / 2)]));
            },
        );
        group.bench_with_input(
            BenchmarkId::new("single_base", read_len), &record, |b, record| {
                b.iter(|| {
                    black_box(decode_base(black_box(record), Some(black_box(read_len / 2))).unwrap())
                });
            },
        );
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_base_decoding,
    bench_streaming_ingest_and_finalize
);
criterion_main!(benches);
