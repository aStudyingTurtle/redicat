//! Resolve the whitelist before annotation. BED never slices the count matrix.
use super::args::CallArgs;
use flate2::{write::GzEncoder, Compression};
use redicat_lib::call::{load_rediportal_parallel, RedicatError, Result};
use redicat_lib::core::io::open_text;
use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufWriter, Read, Write};
use std::path::Path;
use tempfile::NamedTempFile;

type Regions = HashMap<String, Vec<(u64, u64)>>;

struct Bed {
    regions: Regions,
    include: bool,
}

impl Bed {
    fn read(path: &str, include: bool) -> Result<Self> {
        let mut regions = Regions::new();
        let mut reader = open_text(path)?;
        let mut line = String::new();
        let mut number = 0;
        let mut width = None;
        while reader.read_line(&mut line)? != 0 {
            number += 1;
            let row = line.trim_end_matches(['\r', '\n']);
            let mut fields = row.strip_suffix('\t').unwrap_or(row).split('\t');
            let chr = fields.next().unwrap_or_default();
            if !row.is_empty()
                && !row.starts_with('#')
                && !matches!(
                    row.split_ascii_whitespace().next(),
                    Some("track" | "browser")
                )
            {
                let invalid = || {
                    RedicatError::InvalidInput(format!(
                        "{}:{}: expected BED chromosome and 0 <= start <= end",
                        path, number
                    ))
                };
                // BEDTools infers the format from the first data row and
                // enforces its field count even for unused BED annotation fields.
                let mut coordinate = || {
                    fields
                        .next()
                        .filter(|v| width.is_some() || !v.starts_with('+'))
                        .and_then(|v| v.parse::<u64>().ok())
                        .ok_or_else(invalid)
                };
                let (mut start, mut end) = (coordinate()?, coordinate()?);
                if chr.is_empty() || start > end || end > i64::MAX as u64 {
                    return Err(invalid());
                }
                let found = 3 + fields.count();
                let expected = *width.get_or_insert(found);
                if found != expected {
                    return Err(RedicatError::InvalidInput(format!(
                        "{}:{}: expected {} BED fields, found {}",
                        path, number, expected, found
                    )));
                }
                // BEDTools expands an insertion at x to [x-1,x+1).
                if start == end {
                    start = start.saturating_sub(1);
                    end += 1;
                }
                if let Some(intervals) = regions.get_mut(chr) {
                    intervals.push((start, end));
                } else {
                    regions.insert(chr.to_owned(), vec![(start, end)]);
                }
            }
            line.clear();
        }
        for intervals in regions.values_mut() {
            intervals.sort_unstable();
            intervals.dedup_by(|next, previous| {
                if next.0 <= previous.1 {
                    previous.1 = previous.1.max(next.1);
                    true
                } else {
                    false
                }
            });
        }
        Ok(Self { regions, include })
    }

    fn accepts(&self, chr: &str, pos: u64) -> bool {
        // start <= POS - 1 < end is equivalent to start < POS <= end.
        let hit = self.regions.get(chr).is_some_and(|intervals| {
            let i = intervals.partition_point(|&(start, _)| start < pos);
            i > 0 && pos <= intervals[i - 1].1
        });
        hit == self.include
    }
}

fn position(chr: &str, value: &str) -> Option<u64> {
    let pos = value.parse::<i64>().ok()?;
    (!chr.is_empty() && pos > 0).then_some(pos as u64)
}

// csv skips blank records. The Python reader skips leading blank lines only.
// Track the first and last line boundaries without buffering the whole file.
struct TsvInput<R> {
    inner: R,
    leading: u64,
    started: bool,
    terminated: bool,
}

impl<R: Read> Read for TsvInput<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if !self.started {
            for byte in &buf[..n] {
                match byte {
                    b'\n' => self.leading += 1,
                    b'\r' => (),
                    _ => {
                        self.started = true;
                        break;
                    }
                }
            }
        }
        if n != 0 {
            self.terminated = buf[n - 1] == b'\n';
        }
        Ok(n)
    }
}

fn filter_tsv(path: &str, bed: &Bed, args: &CallArgs) -> Result<HashSet<String>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .flexible(true)
        .from_reader(TsvInput {
            inner: open_text(path)?,
            leading: 0,
            started: false,
            terminated: false,
        });
    let parse_error = |err| RedicatError::Parse(format!("{}: {}", path, err));
    let header = reader.headers().map_err(parse_error)?;
    let width = header.len();
    let mut embedded_lines = header.as_slice().matches('\n').count() as u64;
    let column = |name: &str| {
        header
            .iter()
            .position(|field| field == name)
            .ok_or_else(|| {
                RedicatError::InvalidInput(format!("{}: missing column '{}'", path, name))
            })
    };
    let (c, p) = (column(&args.chr_col)?, column(&args.pos_col)?);
    let mut sites = HashSet::new();
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row).map_err(parse_error)? {
        embedded_lines += row.as_slice().matches('\n').count() as u64;
        let chr = row.get(c).unwrap_or_default();
        let value = row.get(p).unwrap_or_default().trim_start_matches(' ');
        let pos = position(chr, value).ok_or_else(|| {
            RedicatError::InvalidInput(format!(
                "{}:{}: expected a nonempty chromosome and a positive integer position",
                path,
                row.position().map_or(0, csv::Position::line)
            ))
        })?;
        // The reference reader rejects extra fields when all columns
        // are selected, but can skip unselected payload columns.
        if width == 2 && row.len() > width {
            return Err(RedicatError::InvalidInput(format!(
                "{}:{}: unexpected extra TSV fields",
                path,
                row.position().map_or(0, csv::Position::line)
            )));
        }
        if bed.accepts(chr, pos) {
            sites.insert(format!("{}:{}", chr, pos));
        }
    }
    // CSV counts LF inside quoted fields, and reports a 1-based line at EOF.
    let lines = reader.get_ref();
    let physical = reader.position().line() - u64::from(lines.terminated);
    if physical > lines.leading + reader.position().record() + embedded_lines {
        return Err(RedicatError::InvalidInput(format!(
            "{}: blank TSV data row",
            path
        )));
    }
    Ok(sites)
}

fn filter_h5ad(names: &[String], bed: &Bed) -> Result<HashSet<String>> {
    let mut sites = HashSet::new();
    for name in names {
        let invalid = || {
            RedicatError::InvalidInput(format!(
                "Invalid H5AD site '{}': expected CHR:POS with 1-based POS",
                name
            ))
        };
        let (chr, value) = name.rsplit_once(':').ok_or_else(invalid)?;
        let pos = position(chr, value).ok_or_else(invalid)?;
        if bed.accepts(chr, pos) {
            sites.insert(name.clone());
        }
    }
    Ok(sites)
}

pub(super) fn load(args: &CallArgs, names: &[String]) -> Result<HashSet<String>> {
    let tsv = args.site_white_list.as_deref();
    let sites = if let Some(path) = args.include_bed.as_ref().or(args.exclude_bed.as_ref()) {
        let bed = Bed::read(path, args.include_bed.is_some())?;
        match tsv {
            Some(path) => filter_tsv(path, &bed, args)?,
            None => filter_h5ad(names, &bed)?,
        }
    } else {
        load_rediportal_parallel(tsv.ok_or_else(|| {
            RedicatError::InvalidInput("A whitelist is required without BED".into())
        })?)?
    };

    if let Some(path) = &args.output_site_list {
        export(Path::new(path), &sites, &args.chr_col, &args.pos_col)?;
    }
    if sites.is_empty() {
        return Err(RedicatError::EmptyData(
            "No valid editing sites remain after BED filtering".into(),
        ));
    }
    log::info!("Selected {} unique candidate sites", sites.len());
    Ok(sites)
}

fn export(path: &Path, sites: &HashSet<String>, chr_col: &str, pos_col: &str) -> Result<()> {
    // Sort borrowed chromosome names and numeric positions only on demand.
    let mut rows = Vec::with_capacity(sites.len());
    for site in sites {
        let (chr, value) = site
            .rsplit_once(':')
            .ok_or_else(|| RedicatError::Parse(site.clone()))?;
        let pos = value
            .parse::<u64>()
            .map_err(|_| RedicatError::Parse(site.clone()))?;
        // POS is numeric only for sorting. Legacy TSV and H5AD-only
        // selections use the exact site key, so 001 and 1 can differ.
        rows.push((chr, pos, value));
    }
    rows.sort_unstable();
    let destination = if path.exists() {
        path.canonicalize()?
    } else {
        path.to_owned()
    };
    let parent = destination.parent().unwrap_or(Path::new("."));
    let mut tmp = NamedTempFile::new_in(parent)?;
    if destination.exists() {
        let current = std::fs::OpenOptions::new().write(true).open(&destination)?;
        tmp.as_file()
            .set_permissions(current.metadata()?.permissions())?;
    }
    {
        let mut out = BufWriter::new(&mut tmp);
        let write_rows = |writer: &mut dyn Write| -> std::io::Result<()> {
            writeln!(writer, "{}\t{}", chr_col, pos_col)?;
            for (chr, _, value) in rows {
                writeln!(writer, "{}\t{}", chr, value)?;
            }
            Ok(())
        };
        if path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            let mut gz = GzEncoder::new(&mut out, Compression::default());
            write_rows(&mut gz)?;
            gz.finish()?;
        } else {
            write_rows(&mut out)?;
        }
        out.flush()?;
    }
    tmp.persist(destination).map_err(|e| e.error)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::io::Read;
    use structopt::StructOpt;
    use tempfile::tempdir;

    fn parse(extra: &[&str]) -> std::result::Result<CallArgs, structopt::clap::Error> {
        let mut argv = vec![
            "call", "--input", "a.h5ad", "--fa", "ref.fa", "--output", "b.h5ad",
        ];
        argv.extend_from_slice(extra);
        CallArgs::from_iter_safe(argv)
    }

    #[test]
    fn requires_candidates_and_rejects_conflicting_modes() {
        assert!(parse(&[]).is_err());
        assert!(parse(&["--include-bed", "a", "--exclude-bed", "b"]).is_err());
        assert!(parse(&["--site-white-list", "s", "--exclude-bed", "b"]).is_ok());
        assert!(parse(&["--exclude-bed", "b"]).is_ok());
    }

    #[test]
    fn exported_whitelist_round_trips_exact_site_keys() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("saved.tsv");
        let keys = HashSet::from(["chr1:01".into(), "chr1:1".into(), "chr1:002".into()]);
        export(&path, &keys, "CHR", "POS").unwrap();
        assert_eq!(
            load_rediportal_parallel(path.to_str().unwrap()).unwrap(),
            keys
        );
        assert_eq!(
            fs::read_to_string(&path).unwrap(),
            "CHR\tPOS\nchr1\t01\nchr1\t1\nchr1\t002\n"
        );
    }

    #[test]
    fn bed_rejects_inconsistent_fields_and_missing_gzip_data() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("regions.bed");
        for bad in [
            "chr1\t0\t1\nchr2\t2\t3\tname\n",
            "chr1\t0\t1\tname\nchr2\t2\t3\n",
            "chr1\t+1\t2\n",
        ] {
            fs::write(&path, bad).unwrap();
            assert!(Bed::read(path.to_str().unwrap(), false).is_err());
        }
        fs::write(&path, "").unwrap();
        assert!(Bed::read(path.to_str().unwrap(), false)
            .unwrap()
            .accepts("chr1", 1));
        let gz = dir.path().join("regions.bed.gz");
        fs::write(&gz, "").unwrap();
        assert!(Bed::read(gz.to_str().unwrap(), false).is_err());
        let valid = GzEncoder::new(Vec::new(), Compression::fast())
            .finish()
            .unwrap();
        fs::write(&gz, valid).unwrap();
        assert!(Bed::read(gz.to_str().unwrap(), false)
            .unwrap()
            .accepts("chr1", 1));
    }

    #[test]
    fn filtered_tsv_validates_rows_without_rejecting_quoted_payloads() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("input.tsv");
        let args = parse(&["--exclude-bed", "a"]).unwrap();
        let bed = Bed {
            regions: Regions::new(),
            include: false,
        };
        let check = |s: &str| {
            fs::write(&path, s).unwrap();
            filter_tsv(path.to_str().unwrap(), &bed, &args)
        };
        for text in [
            "\nCHR\tPOS\nchr1\t 2",
            "CHR\tPOS\r\nchr1\t2\r\n",
            "CHR\tPOS\tpayload\nchr1\t2\t\"a\n\nb\"\n",
            "CHR\tPOS\tpayload\nchr1\t2\n",
        ] {
            assert_eq!(check(text).unwrap(), HashSet::from(["chr1:2".into()]));
        }
        for text in [
            "CHR\tPOS\nchr1\t1\n\nchr1\t2\n",
            "CHR\tPOS\nchr1\t1\n\n",
            "CHR\tPOS\r\n\r\nchr1\t2",
            "CHR\tPOS\nchr1\t2\t3\n",
        ] {
            assert!(check(text).is_err(), "{:?}", text);
        }
    }

    #[test]
    fn bed_only_matches_bedtools_boundaries_and_exact_names() {
        let dir = tempdir().unwrap();
        let bed = dir.path().join("a.bed");
        fs::write(
            &bed,
            "track name=x\n# header\nbrowser position chr1:1-10\n\
            chr1\t6\t8\nchr1\t2\t4\nchr1\t3\t7\nchr1\t2\t4\n\
            01\t2\t2\nchrZ\t0\t0\n",
        )
        .unwrap();
        let names: Vec<_> = [
            "chr1:2", "chr1:3", "chr1:5", "chr1:8", "chr1:9", "01:1", "01:2", "01:3", "01:4",
            "1:2", "chrZ:1", "chrZ:2", "chr2:1",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        let include = parse(&["--include-bed", bed.to_str().unwrap()]).unwrap();
        let exclude = parse(&["--exclude-bed", bed.to_str().unwrap()]).unwrap();
        let hits = load(&include, &names).unwrap();
        let other = load(&exclude, &names).unwrap();
        let expected = ["chr1:3", "chr1:5", "chr1:8", "01:2", "01:3", "chrZ:1"];
        for name in &names {
            assert_eq!(
                hits.contains(name),
                expected.contains(&name.as_str()),
                "{}",
                name
            );
            assert_ne!(hits.contains(name), other.contains(name));
        }
        assert!(load(&include, &["chr1:0".into()]).is_err());
        fs::write(&bed, "chr1\t9\t1\n").unwrap();
        assert!(load(&include, &names).is_err());
    }

    #[test]
    fn custom_columns_export_sorted_unique_and_preserve_absent_sites() {
        let dir = tempdir().unwrap();
        let bed = dir.path().join("a.bed");
        let tsv = dir.path().join("sites.tsv");
        let output = dir.path().join("out.tsv.gz");
        fs::write(&bed, "chr2\t0\t10\nchr10\t0\t8\n").unwrap();
        fs::write(
            &tsv,
            "\u{feff}id\tp\tc\nx\t10\tchr2\ny\t02\tchr2\nz\t5\tchr10\nd\t2\tchr2\nx\t11\tchr2\n",
        )
        .unwrap();
        let args = parse(&[
            "--site-white-list",
            tsv.to_str().unwrap(),
            "--include-bed",
            bed.to_str().unwrap(),
            "--chr-col",
            "c",
            "--pos-col",
            "p",
            "--output-site-list",
            output.to_str().unwrap(),
        ])
        .unwrap();
        let sites = load(&args, &["chr2:2".into()]).unwrap();
        assert_eq!(sites.len(), 3);
        let read = || {
            let mut data = String::new();
            open_text(&output)
                .unwrap()
                .read_to_string(&mut data)
                .unwrap();
            data
        };
        assert!(fs::read(&output).unwrap().starts_with(&[31, 139]));
        assert_eq!(read(), "c\tp\nchr10\t5\nchr2\t2\nchr2\t10\n");
        for bad in [
            "c\tx\nchr2\t1\n",
            "c\tp\nchr2\t0\n",
            "c\tp\n\t3\n",
            "c\tp\nchr2\tbad\n",
        ] {
            fs::write(&tsv, bad).unwrap();
            assert!(load(&args, &[]).is_err());
            assert!(read().contains("chr2\t10"));
        }
        fs::write(&tsv, "c\tp\nchr3\t7\n").unwrap();
        assert!(matches!(load(&args, &[]), Err(RedicatError::EmptyData(_))));
        assert_eq!(read(), "c\tp\n");
    }
}
