use anyhow::{Context, Result};
use polars::prelude::*;
use rayon::prelude::*;
use std::io::{BufRead, Cursor};
use std::path::Path;

/// Cap the initial allocation; the normal chunk limit is a depth budget, not
/// a number of positions. Buffers grow normally if more positions fit.
const MAX_INITIAL_CHUNK_CAPACITY: usize = 512;

/// Represents a genomic position parsed from the TSV manifest.
#[derive(Debug, Clone)]
pub struct GenomicPosition {
    pub chrom: String,
    pub pos: u64,
    pub depth: u32,
    #[allow(dead_code)] // Retained for manifest fidelity and weight experiments
    pub ins: u32,
    #[allow(dead_code)] // Retained for manifest fidelity and weight experiments
    pub del: u32,
    pub ref_skip: u32,
    pub fail: u32,
    pub near_max_depth: bool,
}

/// Chunk of genomic positions for parallel processing.
#[derive(Debug, Clone)]
pub struct PositionChunk {
    pub positions: Vec<GenomicPosition>,
    pub near_max_depth_count: usize,
}

impl PositionChunk {
    #[inline]
    pub fn len(&self) -> usize {
        self.positions.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }

    #[inline]
    pub fn near_max_depth_count(&self) -> usize {
        self.near_max_depth_count
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum ChunkKind {
    Normal,
    NearMax,
}

/// Read a TSV/TSV.GZ file into a sorted list of [`GenomicPosition`].
pub fn read_positions<P: AsRef<Path>>(tsv_path: P) -> Result<Vec<GenomicPosition>> {
    let path = tsv_path.as_ref();

    // Keep the existing Polars inference and normalization, but never hold
    // a second copy of the entire decompressed manifest.
    let mut input = redicat_lib::core::io::open_text(path)?;
    let mut processed = Vec::new();
    let mut line = Vec::new();
    while input.read_until(b'\n', &mut line)? != 0 {
        if !matches!(line[0], b'#' | b'\n') {
            for &byte in &line {
                match byte {
                    b'\r' | b'\n' => (),
                    b'\t' => processed.push(b','),
                    _ => processed.push(byte),
                }
            }
            processed.push(b'\n');
        }
        line.clear();
    }
    drop(input);

    let thread_budget = num_cpus::get().clamp(1, 64);
    let options = CsvReadOptions::default()
        .with_has_header(true)
        .with_n_threads(Some(thread_budget))
        .with_rechunk(true);

    let dataframe = options
        .into_reader_with_file_handle(Cursor::new(processed))
        .finish()
        .with_context(|| format!("Failed to parse positions from {:?}", path))?;

    let chrom_series = dataframe
        .column("CHR")
        .context("positions file is missing CHR column")?
        .str()
        .context("CHR column must be UTF-8")?;

    let pos_series_owned = dataframe
        .column("POS")
        .context("positions file is missing POS column")?
        .cast(&DataType::UInt64)
        .context("unable to cast POS to UInt64")?
        .clone();
    let pos_series = pos_series_owned
        .u64()
        .context("POS column must be unsigned integer")?;

    let depth_series_owned = dataframe
        .column("DEPTH")
        .context("positions file is missing DEPTH column")?
        .cast(&DataType::UInt32)
        .context("unable to cast DEPTH to UInt32")?
        .clone();
    let depth_series = depth_series_owned
        .u32()
        .context("DEPTH column must be unsigned integer")?;

    let ins_series_owned = dataframe
        .column("INS")
        .context("positions file is missing INS column")?
        .cast(&DataType::UInt32)
        .context("unable to cast INS to UInt32")?
        .clone();
    let ins_series = ins_series_owned
        .u32()
        .context("INS column must be unsigned integer")?;

    let del_series_owned = dataframe
        .column("DEL")
        .context("positions file is missing DEL column")?
        .cast(&DataType::UInt32)
        .context("unable to cast DEL to UInt32")?
        .clone();
    let del_series = del_series_owned
        .u32()
        .context("DEL column must be unsigned integer")?;

    let ref_skip_series_owned = dataframe
        .column("REF_SKIP")
        .context("positions file is missing REF_SKIP column")?
        .cast(&DataType::UInt32)
        .context("unable to cast REF_SKIP to UInt32")?
        .clone();
    let ref_skip_series = ref_skip_series_owned
        .u32()
        .context("REF_SKIP column must be unsigned integer")?;

    let fail_series_owned = dataframe
        .column("FAIL")
        .context("positions file is missing FAIL column")?
        .cast(&DataType::UInt32)
        .context("unable to cast FAIL to UInt32")?
        .clone();
    let fail_series = fail_series_owned
        .u32()
        .context("FAIL column must be unsigned integer")?;

    let near_series_owned = dataframe
        .column("NEAR_MAX_DEPTH")
        .context("positions file is missing NEAR_MAX_DEPTH column")?
        .cast(&DataType::Boolean)
        .context("unable to cast NEAR_MAX_DEPTH to Boolean")?
        .clone();
    let near_series = near_series_owned
        .bool()
        .context("NEAR_MAX_DEPTH column must be boolean")?;

    let mut positions = Vec::with_capacity(dataframe.height());

    for idx in 0..dataframe.height() {
        let Some(chrom) = chrom_series.get(idx) else {
            continue;
        };
        let Some(pos) = pos_series.get(idx) else {
            continue;
        };
        let Some(depth) = depth_series.get(idx) else {
            continue;
        };
        let Some(ins) = ins_series.get(idx) else {
            continue;
        };
        let Some(del) = del_series.get(idx) else {
            continue;
        };
        let Some(ref_skip) = ref_skip_series.get(idx) else {
            continue;
        };
        let Some(fail) = fail_series.get(idx) else {
            continue;
        };
        let near = near_series.get(idx).unwrap_or(false);

        positions.push(GenomicPosition {
            chrom: chrom.to_string(),
            pos,
            depth,
            ins,
            del,
            ref_skip,
            fail,
            near_max_depth: near,
        });
    }

    positions.par_sort_unstable_by(|a, b| match a.chrom.cmp(&b.chrom) {
        std::cmp::Ordering::Equal => a.pos.cmp(&b.pos),
        other => other,
    });

    positions.shrink_to_fit();
    Ok(positions)
}

/// Split positions into contig-aware chunks to preserve locality.
pub fn chunk_positions(
    positions: Vec<GenomicPosition>,
    chunk_size: usize,
    chunk_size_max_depth: usize,
) -> Vec<PositionChunk> {
    if positions.is_empty() {
        return Vec::new();
    }

    let normal_limit = chunk_size.max(1);
    let hotspot_limit = chunk_size_max_depth.max(1);
    let total_positions = positions.len();
    let mut chunks = Vec::new();
    let mut current_chunk: Vec<GenomicPosition> = Vec::new();
    let mut current_chrom: Option<String> = None;
    let mut current_kind = ChunkKind::Normal;
    let mut current_weight: usize = 0;

    let flush_current = |chunks: &mut Vec<PositionChunk>,
                         chunk: &mut Vec<GenomicPosition>,
                         weight: &mut usize,
                         chrom: &mut Option<String>,
                         near_count: &mut usize| {
        if chunk.is_empty() {
            return;
        }
        let near_total = *near_count;
        chunks.push(PositionChunk {
            positions: std::mem::take(chunk),
            near_max_depth_count: near_total,
        });
        *weight = 0;
        *chrom = None;
        *near_count = 0;
    };

    let mut current_near: usize = 0;

    for position in positions.into_iter() {
        let position_kind = if position.near_max_depth {
            ChunkKind::NearMax
        } else {
            ChunkKind::Normal
        };
        // This weight also gives a bounded initial estimate of how many
        // positions will fit. In particular, a two-site hotspot must not
        // reserve the normal chunk's 100,000-position capacity.
        let position_weight = if position_kind == ChunkKind::Normal {
            (position.depth as usize)
                .saturating_add(position.ref_skip as usize)
                .saturating_add(position.fail as usize)
                .max(1)
        } else {
            1
        };

        let contig_changed = current_chrom
            .as_ref()
            .is_some_and(|chrom| chrom != &position.chrom);

        if !current_chunk.is_empty() && (contig_changed || current_kind != position_kind) {
            flush_current(
                &mut chunks,
                &mut current_chunk,
                &mut current_weight,
                &mut current_chrom,
                &mut current_near,
            );
        }

        if current_chunk.is_empty() {
            current_kind = position_kind;
            current_chrom = Some(position.chrom.clone());
            let initial_capacity = match current_kind {
                ChunkKind::Normal => (normal_limit - 1) / position_weight + 1,
                ChunkKind::NearMax => hotspot_limit,
            }
            .min(MAX_INITIAL_CHUNK_CAPACITY)
            .min(total_positions);
            current_chunk.reserve_exact(initial_capacity);
        }

        if position.near_max_depth {
            current_near = current_near.saturating_add(1);
        }

        current_chunk.push(position);

        match current_kind {
            ChunkKind::Normal => {
                current_weight = current_weight.saturating_add(position_weight);
                if current_weight >= normal_limit {
                    flush_current(
                        &mut chunks,
                        &mut current_chunk,
                        &mut current_weight,
                        &mut current_chrom,
                        &mut current_near,
                    );
                }
            }
            ChunkKind::NearMax => {
                if current_chunk.len() >= hotspot_limit {
                    flush_current(
                        &mut chunks,
                        &mut current_chunk,
                        &mut current_weight,
                        &mut current_chrom,
                        &mut current_near,
                    );
                }
            }
        }
    }

    if !current_chunk.is_empty() {
        flush_current(
            &mut chunks,
            &mut current_chunk,
            &mut current_weight,
            &mut current_chrom,
            &mut current_near,
        );
    }

    chunks.shrink_to_fit();
    chunks
}

/// Retain only positions that satisfy the supplied predicate.
pub fn filter_positions_by<F>(positions: Vec<GenomicPosition>, mut keep: F) -> Vec<GenomicPosition>
where
    F: FnMut(&str) -> bool,
{
    positions
        .into_iter()
        .filter(|pos| keep(&pos.chrom))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn manifest_preserves_comments_crlf_order_and_gzip_members() {
        use flate2::{write::GzEncoder, Compression};
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("bulk.tsv.gz");
        let mut data = Vec::new();
        for part in [
            "# info\r\nCHR\tPOS\tDEPTH\tINS\tDEL\tREF_SKIP\tFAIL\tNEAR_MAX_DEPTH\r\nchr1\t9\t8\t0\t0\t0\t1\ttrue\r\n",
            "\n# skip\nchr1\t3\t4\t1\t2\t3\t0\tfalse",
        ] {
            let mut encoder = GzEncoder::new(&mut data, Compression::fast());
            encoder.write_all(part.as_bytes()).unwrap();
            encoder.finish().unwrap();
        }
        std::fs::write(&path, &data).unwrap();
        let positions = read_positions(&path).unwrap();
        assert_eq!(positions.len(), 2);
        let first = &positions[0];
        assert_eq!((first.pos, first.depth, first.ins, first.del, first.ref_skip), (3, 4, 1, 2, 3));
        assert!(!first.near_max_depth);
        assert_eq!((positions[1].pos, positions[1].fail), (9, 1));
        assert!(positions[1].near_max_depth);
        data.pop();
        std::fs::write(&path, data).unwrap();
        assert!(read_positions(&path).is_err());
    }


    #[test]
    fn chunk_positions_allocates_by_position_count_not_depth_budget() {
        let make_position = |pos, near_max_depth| GenomicPosition {
            chrom: "chr1".to_string(),
            pos,
            depth: 100_000,
            ins: 0,
            del: 0,
            ref_skip: 0,
            fail: 0,
            near_max_depth,
        };
        let hotspots = (1..=20).map(|pos| make_position(pos, true)).collect();
        let chunks = chunk_positions(hotspots, 100_000, 2);
        assert_eq!(chunks.len(), 10);
        for chunk in chunks {
            assert_eq!(chunk.len(), 2);
            assert_eq!(chunk.positions.capacity(), 2);
        }

        let normal = (1..=20).map(|pos| make_position(pos, false)).collect();
        let chunks = chunk_positions(normal, 100_000, 2);
        assert_eq!(chunks.len(), 20);
        assert!(chunks.iter().all(|chunk| chunk.positions.capacity() == 1));
    }

    #[test]
    fn chunk_positions_respects_near_max_chunk_size() {
        let positions = vec![
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 1,
                depth: 2,
                ins: 0,
                del: 0,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 2,
                depth: 2,
                ins: 0,
                del: 0,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 3,
                depth: 120,
                ins: 5,
                del: 3,
                ref_skip: 2,
                fail: 1,
                near_max_depth: true,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 4,
                depth: 95,
                ins: 4,
                del: 2,
                ref_skip: 1,
                fail: 2,
                near_max_depth: true,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 5,
                depth: 88,
                ins: 3,
                del: 1,
                ref_skip: 0,
                fail: 1,
                near_max_depth: true,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 6,
                depth: 1,
                ins: 0,
                del: 0,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 7,
                depth: 2,
                ins: 0,
                del: 0,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
        ];

        let chunks = chunk_positions(positions, 4, 2);

        for chunk in &chunks {
            let computed_near = chunk.positions.iter().filter(|p| p.near_max_depth).count();
            assert_eq!(chunk.near_max_depth_count(), computed_near);
            if chunk.positions.iter().any(|p| p.near_max_depth) {
                assert!(chunk.positions.len() <= 2);
                assert!(chunk
                    .positions
                    .iter()
                    .all(|position| position.near_max_depth));
                assert_eq!(chunk.near_max_depth_count(), chunk.positions.len());
            } else {
                let total_weight: usize = chunk
                    .positions
                    .iter()
                    .map(|p| (p.depth + p.ref_skip + p.fail) as usize)
                    .sum();
                assert!(total_weight <= 4);
                assert_eq!(chunk.near_max_depth_count(), 0);
            }
        }
    }

    #[test]
    fn chunk_positions_accumulates_depth_weight() {
        let positions = vec![
            GenomicPosition {
                chrom: "chr2".to_string(),
                pos: 10,
                depth: 5,
                ins: 1,
                del: 0,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr2".to_string(),
                pos: 11,
                depth: 3,
                ins: 0,
                del: 1,
                ref_skip: 0,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr2".to_string(),
                pos: 12,
                depth: 4,
                ins: 0,
                del: 0,
                ref_skip: 1,
                fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr2".to_string(),
                pos: 13,
                depth: 6,
                ins: 0,
                del: 0,
                ref_skip: 0,
                fail: 1,
                near_max_depth: false,
            },
        ];

        let chunks = chunk_positions(positions, 10, 2);
        assert_eq!(chunks.len(), 2);
        assert_eq!(chunks[0].positions.len(), 3); // First three positions: weight 5 + 3 + 5 = 13
        assert_eq!(chunks[1].positions.len(), 1); // Final position: weight 7
        assert_eq!(chunks[0].near_max_depth_count(), 0);
        assert_eq!(chunks[1].near_max_depth_count(), 0);

        let first_weights: usize = chunks[0]
            .positions
            .iter()
            .map(|p| (p.depth + p.ref_skip + p.fail) as usize)
            .sum();
        assert_eq!(first_weights, 13);
        let second_weights: usize = chunks[1]
            .positions
            .iter()
            .map(|p| (p.depth + p.ref_skip + p.fail) as usize)
            .sum();
        assert_eq!(second_weights, 7);
    }

    #[test]
    fn chunk_positions_weights_use_depth_skip_fail_only() {
        // Verify that only DEPTH + REF_SKIP + FAIL contribute to the normal chunk budget
        let positions = vec![
            GenomicPosition {
                chrom: "chr3".to_string(),
                pos: 100,
                depth: 10,
                ins: 2,
                del: 3,
                ref_skip: 1,
                fail: 4,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr3".to_string(),
                pos: 101,
                depth: 15,
                ins: 1,
                del: 1,
                ref_skip: 2,
                fail: 1,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr3".to_string(),
                pos: 102,
                depth: 8,
                ins: 5,
                del: 5,
                ref_skip: 0,
                fail: 2,
                near_max_depth: false,
            },
        ];

        let chunks = chunk_positions(positions.clone(), 30, 2);
        assert_eq!(chunks.len(), 2);
        assert_eq!(chunks[0].positions.len(), 2);
        assert_eq!(chunks[1].positions.len(), 1);

        let expected_first = (positions[0].depth
            + positions[0].ref_skip
            + positions[0].fail
            + positions[1].depth
            + positions[1].ref_skip
            + positions[1].fail) as usize;
        let first_chunk_weight: usize = chunks[0]
            .positions
            .iter()
            .map(|p| (p.depth + p.ref_skip + p.fail) as usize)
            .sum();
        assert_eq!(first_chunk_weight, expected_first);

        let expected_third =
            (positions[2].depth + positions[2].ref_skip + positions[2].fail) as usize;
        let last_chunk_weight: usize = chunks[1]
            .positions
            .iter()
            .map(|p| (p.depth + p.ref_skip + p.fail) as usize)
            .sum();
        assert_eq!(last_chunk_weight, expected_third);

        let legacy_weight = (positions[2].depth
            + positions[2].ins
            + positions[2].del
            + positions[2].ref_skip
            + positions[2].fail) as usize;
        assert_ne!(last_chunk_weight, legacy_weight);
    }

    // =========================================================================
    // Pre-refactor regression tests
    // =========================================================================

    /// Verify empty input produces no chunks.
    #[test]
    fn chunk_positions_empty_input() {
        let chunks = chunk_positions(Vec::new(), 100, 2);
        assert!(chunks.is_empty());
    }

    /// Verify single position produces exactly one chunk.
    #[test]
    fn chunk_positions_single_position() {
        let positions = vec![GenomicPosition {
            chrom: "chr1".to_string(),
            pos: 100,
            depth: 50,
            ins: 0, del: 0, ref_skip: 0, fail: 0,
            near_max_depth: false,
        }];
        let chunks = chunk_positions(positions, 10, 2);
        assert_eq!(chunks.len(), 1);
        assert_eq!(chunks[0].positions.len(), 1);
        assert_eq!(chunks[0].near_max_depth_count(), 0);
    }

    /// Verify contig boundaries force chunk splits.
    #[test]
    fn chunk_positions_splits_on_contig_boundary() {
        let positions = vec![
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 100, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr2".to_string(),
                pos: 200, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
        ];
        // Even though weight is small, contig change forces split
        let chunks = chunk_positions(positions, 1_000_000, 2);
        assert_eq!(chunks.len(), 2);
        assert_eq!(chunks[0].positions[0].chrom, "chr1");
        assert_eq!(chunks[1].positions[0].chrom, "chr2");
    }

    /// Verify mixed normal + near_max_depth positions are separated.
    #[test]
    fn chunk_positions_separates_normal_and_near_max() {
        let positions = vec![
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 1, depth: 10, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 2, depth: 1000, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: true,
            },
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 3, depth: 5, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
        ];
        let chunks = chunk_positions(positions, 1_000_000, 2);
        // Should be 3 chunks: normal, near_max, normal
        assert_eq!(chunks.len(), 3);
        assert!(!chunks[0].positions[0].near_max_depth);
        assert!(chunks[1].positions[0].near_max_depth);
        assert!(!chunks[2].positions[0].near_max_depth);
    }

    /// Verify filter_positions_by correctly filters.
    #[test]
    fn filter_positions_by_retains_matching() {
        let positions = vec![
            GenomicPosition {
                chrom: "chr1".to_string(),
                pos: 1, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chrUn".to_string(),
                pos: 2, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
            GenomicPosition {
                chrom: "chr22".to_string(),
                pos: 3, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                near_max_depth: false,
            },
        ];
        let filtered = filter_positions_by(positions, |c| c.starts_with("chr") && !c.contains("Un"));
        assert_eq!(filtered.len(), 2);
        assert_eq!(filtered[0].chrom, "chr1");
        assert_eq!(filtered[1].chrom, "chr22");
    }

    /// Verify PositionChunk helper methods.
    #[test]
    fn position_chunk_helpers() {
        let chunk = PositionChunk {
            positions: vec![
                GenomicPosition {
                    chrom: "chr1".to_string(),
                    pos: 1, depth: 1, ins: 0, del: 0, ref_skip: 0, fail: 0,
                    near_max_depth: true,
                },
            ],
            near_max_depth_count: 1,
        };
        assert_eq!(chunk.len(), 1);
        assert!(!chunk.is_empty());
        assert_eq!(chunk.near_max_depth_count(), 1);

        let empty = PositionChunk { positions: Vec::new(), near_max_depth_count: 0 };
        assert!(empty.is_empty());
    }
}
