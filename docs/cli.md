# From chr22.bam to two editing profiles

> Build one hg38 matrix from test/chr22.bam and test/barcodes.tsv.gz. Measure A-to-I editing in Dfam repeats after excluding common gnomAD variants. For C-to-U editing, exclude the same variants from the full candidate list. Export both site lists and verify the cell counts.

This walkthrough uses REDiCAT 0.4.3 on macOS or Linux. Run the blocks in order from the checkout, using a fresh `work/` directory. The two calls start from the same candidates. Each writes its own results.

## Install

If you already have the source, skip the clone. Check that your revision includes `src/commands/call/sites.rs`, `skills/redicat/` and `scripts/install.sh`.

```bash
git clone https://github.com/aStudyingTurtle/redicat.git
cd redicat
```

Check for an existing executable with `command -v redicat`. If the version and BED options below are available, skip compilation. Building from source needs Rust, Cargo, a C/C++ toolchain, CMake, pkg-config and libclang. The walkthrough also uses samtools, curl and gzip.

On macOS, install missing tools with Xcode Command Line Tools and Homebrew. If prompted, finish the Command Line Tools installation before continuing.

```bash
xcode-select -p || xcode-select --install
brew install cmake pkgconf llvm samtools
export LIBCLANG_PATH="$(brew --prefix llvm)/lib"
```

On Debian or Ubuntu, the equivalent packages are available through apt.

```bash
sudo apt-get update
sudo apt-get install build-essential cmake pkg-config clang libclang-dev \
  libssl-dev zlib1g-dev libbz2-dev liblzma-dev perl curl git gzip samtools
```

If Cargo and Rust are missing, use the [Rust installer](https://rust-lang.org/tools/install/). Check for an existing installation under `~/.cargo/bin` first.

```bash
curl --proto '=https' --tlsv1.2 -fsS https://sh.rustup.rs -o rustup-init.sh
sh rustup-init.sh -y --profile minimal --default-toolchain stable
. "$HOME/.cargo/env"
```

Install the CLI. Cargo uses the checkout's lockfile. The default install directory is `~/.cargo/bin`. To install the skill at the same time, use `sh scripts/install.sh codex` or `sh scripts/install.sh claude` in place of the Cargo install command.

```bash
rustc --version
cargo --version
cargo install --locked --path .
export PATH="${CARGO_HOME:-$HOME/.cargo}/bin:$PATH"
redicat --version
redicat bulk --help
redicat bam2mtx --help
redicat call --help
```

Check for `--include-bed` and `--exclude-bed`. If another version takes precedence, run `command -v redicat`. To preserve it, use `CARGO_INSTALL_ROOT="$HOME/.local/redicat" sh scripts/install.sh cli` and follow the printed PATH instruction.

## Prepare the example

Supply a coordinate-sorted hg38 BAM restricted to chr22 and a matching list of cell barcodes, one per line. The example files under `test/` are local inputs excluded from Git. A fresh clone does not contain them. If starting from a sorted and indexed whole-genome BAM, extract the example with `samtools view -b -o test/chr22.bam input.bam chr22` after creating `test/`. Use the barcodes from the same library.

```bash
mkdir -p work
samtools quickcheck -v test/chr22.bam
gzip -t test/barcodes.tsv.gz
samtools index -@ 4 test/chr22.bam
samtools idxstats test/chr22.bam | awk '$3 > 0'
```

Skip indexing if a current BAI already exists. The example has mapped reads only on chr22. Check that the BAM uses cell and UMI tags (defaults `CB` and `UB`) and that its MAPQ values support the default cutoff of 255. Use the original alignment reference when available. For this hg38 example, fetch the [UCSC chromosome sequence](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz).

```bash
curl -fLsS --retry 2 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz \
  -o work/chr22.fa.gz
gzip -t work/chr22.fa.gz
gzip -dc work/chr22.fa.gz > work/chr22.fa
samtools faidx work/chr22.fa
cat work/chr22.fa.fai
```

Check that both indexes list `chr22` with length 50,818,468. Matching lengths alone cannot establish the reference build. For other data, provide an indexed FASTA covering every analyzed contig.

## hg38 regions

### What gnomAD filters out

The [Genome Aggregation Database (gnomAD)](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) reports how often human DNA variants occur in populations. An inherited variant can produce the same mismatch against the reference as an RNA edit. The supplied BED marks common variant intervals from gnomAD v4.1. REDiCAT compares coordinates, so a candidate inside a masked interval is excluded regardless of its allele. Rare or sample-specific DNA variants may remain.

### What Dfam AG measures

[Dfam](https://dfam.org/about) catalogs repetitive DNA families. Many human A-to-I editing sites occur in [Alu repeats](https://pmc.ncbi.nlm.nih.gov/articles/PMC3941102/). Because sequencing [reads inosine as G](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22028664/), REDiCAT uses `ag` to measure A-to-I editing. The supplied Dfam BED contains coordinates only. Use a family-specific BED if you need an Alu-only estimate.

The two calls use the same starting coordinates but answer different questions.

- **Dfam AG** keeps candidates in the supplied repeat BED. The file already excludes the gnomAD common-variant intervals, so one `--include-bed` is sufficient.
- **CT outside common variants** removes the gnomAD intervals from all candidates with `--exclude-bed`. Sites inside and outside repeats can contribute.

For example, a candidate outside both BEDs is eligible for CT only. A candidate inside the Dfam BED is eligible for either analysis at the region-selection step. Each call then applies its own reference-base and mismatch checks.

### Get the BED files

The [region helper](../skills/redicat/scripts/regions.sh) uses GitHub Release tag `regions-hg38-v1`. It verifies local files first and downloads only missing ones. The links below require the release assets to be published. Until then, place the original files under `regions/` with the exact names shown.

| File | Use |
| --- | --- |
| [DFAM_gnomad_exclude.hg38.bed.gz](https://github.com/aStudyingTurtle/redicat/releases/download/regions-hg38-v1/DFAM_gnomad_exclude.hg38.bed.gz) | Include the supplied Dfam intervals for AG |
| [gnomad.v4.1.common_variant.hg38.bed.gz](https://github.com/aStudyingTurtle/redicat/releases/download/regions-hg38-v1/gnomad.v4.1.common_variant.hg38.bed.gz) | Exclude gnomAD v4.1 common variant intervals for CT |

```bash
sh skills/redicat/scripts/regions.sh ag
sh skills/redicat/scripts/regions.sh ct
```

Both commands verify SHA256 and gzip integrity. If a file differs, check its source and build. For your own BED, pass its path directly to `call`.

## Build the matrix once

```bash
redicat bulk test/chr22.bam --output work/bulk.tsv.gz --threads 4
redicat bam2mtx --bam test/chr22.bam --barcodes test/barcodes.tsv.gz \
  --tsv work/bulk.tsv.gz --output work/base.h5ad --threads 4
```

`bulk` pools reads to find candidate positions. `bam2mtx` counts bases by cell and site. Keep the complete base matrix for both calls. If a separate candidate table is unnecessary, `--two-pass` can replace `--tsv work/bulk.tsv.gz` in `bam2mtx`. Then use the BED-only form of `call`.

## Call AG and CT

```bash
redicat call --input work/base.h5ad --fa work/chr22.fa \
  --site-white-list work/bulk.tsv.gz --editingtype ag \
  --include-bed regions/DFAM_gnomad_exclude.hg38.bed.gz \
  --output-site-list work/ag.sites.tsv.gz --output work/ag.h5ad --threads 4

redicat call --input work/base.h5ad --fa work/chr22.fa \
  --site-white-list work/bulk.tsv.gz --editingtype ct \
  --exclude-bed regions/gnomad.v4.1.common_variant.hg38.bed.gz \
  --output-site-list work/ct.sites.tsv.gz --output work/ct.h5ad --threads 4
```

Use `ct` for C-to-U in the Rust CLI. The [Bayesian model](bayesian_model.md#prepare-the-input) accepts `cu` and `ct`.

### Check the results

```bash
for f in work/bulk.tsv.gz work/ag.sites.tsv.gz work/ct.sites.tsv.gz; do
  gzip -t "$f" && gzip -dc "$f" | awk -v file="$f" 'END {print file, NR-1}'
done
wc -l work/base_skipped_sites.txt
ls -lh work/*.h5ad
```

The TSV counts exclude headers. The skipped-site file has one header line. A whitelist describes the selected candidates before coverage and allele checks. In the call H5AD, use the intersection of `var.is_editing_site` and `var.filter_pass` to recover the columns contributing to each cell's totals. Other columns can remain in the matrix.

`X` holds alternate counts. Layers include `ref`, `alt`, `others` and `coverage`. The observed index in `obs.scEI` is `alt / (ref + alt)` from the masked per-cell sums. A zero denominator yields NaN. See [preparing model input](bayesian_model.md#prepare-the-input) for the separate expression data needed by Bayes.

To verify the H5AD files, run the [optional checker](../scripts/check_chr22.py) with Python and AnnData. It compares cell IDs and site membership, sums the sparse layers over contributing columns and recalculates scEI.

```bash
python3.12 -m venv work/check-env
work/check-env/bin/python -m pip install anndata
work/check-env/bin/python scripts/check_chr22.py work
```

In the local chr22 example, `bulk` found 132,137 candidates. The matrix contained 20,183 observed cells and 131,950 sites after 187 depth-capped sites were skipped. These counts depend on the BAM and barcode list.

| Call | Exported sites | Contributing sites | Cells with defined scEI |
| --- | ---: | ---: | ---: |
| Dfam AG | 86,051 | 51,178 | 20,041 |
| CT outside gnomAD common variants | 119,032 | 21,588 | 20,115 |

## BED filtering

Every BED and TSV input accepts plain text or gzip, including BGZF and concatenated gzip members. Match names exactly across files. A BED interval from 0 to 2 covers 1-based positions 1 and 2. Zero-length intervals follow the BEDTools insertion convention and include adjacent bases. Overlap, duplicates and unsorted BED rows are supported. Keep the field count consistent.

| Input to `call` | Candidate source |
| --- | --- |
| `--site-white-list sites.tsv.gz` | Skip the header and match the first two fields literally to H5AD keys such as `chr22:123`. Malformed rows are skipped. |
| TSV and one BED option | Read `CHR` and `POS` by name (override with `--chr-col` and `--pos-col`). Supply nonempty chromosome names and positive 1-based integers. Omit blank data rows. |
| One BED option alone | Select from the 1-based `CHR:POS` names in the input H5AD. |

Use either `--include-bed` or `--exclude-bed`. Optional `--output-site-list` exports a sorted, unique list with a header, compressed if the path ends in `.gz`. TSV plus BED normalizes integer spelling and can export coordinates absent from the matrix. The other modes preserve spelling. An empty BED selection produces a header-only list if requested and an empty-whitelist error.

## Counting and filters

- **Discovery.** `bulk` writes gzip and appends `.gz` if needed. Keep the default 1-based coordinates for downstream commands. Defaults include MAPQ 255, base quality 30, minimum depth 5 and maximum depth 10,000. Candidate mode requires at least two base counts above `max(floor(depth / editing_threshold), 1)` with a separate ambiguous-base limit. `--all` relaxes candidate enrichment. A candidate can still be a genomic variant.
- **Manifest.** `bam2mtx --tsv` expects a header including `CHR POS DEPTH INS DEL REF_SKIP FAIL NEAR_MAX_DEPTH` separated by tabs. Use the original bulk output. A two-column whitelist belongs in `call`. Use indexed BAM for this workflow.
- **Molecules.** At each site, matching calls for a cell and UMI count once. Conflicting calls are dropped. Barcode and UMI tags and whitelist barcodes are trimmed at the first hyphen. Keep libraries separate if barcodes could collide. Missing tags and unmatched barcodes can leave a matrix empty.
- **Orientation.** Unstranded output uses A1, T1, G1 and C1. `--stranded` adds reverse-alignment layers A0, T0, G0 and C0. The reverse flag alone cannot identify transcript orientation. Choose this option according to the library protocol.
- **Depth and quality.** `bam2mtx` defaults to `--min-mapq 255 --min-baseq 30 --max-depth 65536`. If changing the mapping quality cutoff, also check `bulk --mapquality`. Depth-capped matrix sites are recorded in the skipped-site table.
- **Calling.** `call` keeps names starting with `chr` and requires coverage of at least 2 by default. Supported types are `ag`, `ac`, `at`, `ca`, `cg` and `ct`. The mismatch classifier uses forward-layer summaries. Coverage and final allele counts use all available strands. For coverage C, default edited and reference thresholds are each `max(ceil(C × 0.001), 1)`, and the other-base threshold is `max(ceil(C × 0.1), 2)`.
- **Resources.** `call --max-memory-gb` records a budget without enforcing a hard limit. `--dry-run` checks arguments and paths. Use the original Rust H5AD, since re-exporting through Python may introduce unsupported nullable-string index encodings.

## Regression tests

Run `cargo test --locked` for Rust checks and `python3 scripts/test_skill.py -v` for offline installation and region checks. The release fixture test uses local BED files when present. For an end-to-end comparison with the standalone BED filter, build the binary and run `python3 scripts/test_bed_cli.py --binary target/release/redicat` with AnnData, pandas, NumPy, pysam, Polars, pybedtools and BEDTools available.
