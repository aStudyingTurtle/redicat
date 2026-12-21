---
name: redicat
description: Install or run REDiCAT for single-cell RNA editing. Use for candidate discovery, BAM or CRAM to H5AD counts, Dfam A-to-I or gnomAD-masked C-to-U calls, observed scEI, and optional Bayesian scEI estimates and group contrasts.
---

# REDiCAT

Start from the most advanced compatible input the user has. A count matrix can serve multiple regions and editing types. An editing CSV with expression QC can go straight to Bayes.

## Set up the requested component

Use the [REDiCAT repository](https://github.com/aStudyingTurtle/redicat). Keep a checkout for the installer and Python entry point. Reuse an existing checkout, or clone into a new directory with `git clone https://github.com/aStudyingTurtle/redicat.git`. Run setup from its root. Check that the checkout contains `scripts/install.sh` and the requested component. If the public branch lacks them, use a local checkout containing the requested version.

- For a first install, run `sh scripts/install.sh codex` or `sh scripts/install.sh claude` for the active client. These install the CLI and the skill together. Use `cli`, `skill-codex` or `skill-claude` for just one component. On another Agent Skills client, copy the whole `skills/redicat` directory to its skill directory.
- Check `command -v redicat`, `redicat --version` and `redicat call --help`. This workflow needs the BED flags in 0.4.3. Reuse compatible installations. If needed, export the bin directory printed by the installer into PATH for this session. Confirm the installed SKILL.md and scripts/regions.sh exist. If the client has not discovered the skill, start a new session.
- Before compiling, check `cargo --version`, `rustc --version`, a C/C++ toolchain, CMake, pkg-config and libclang. If Cargo is missing, check `$HOME/.cargo/bin` first. Use the [native dependency instructions](https://github.com/aStudyingTurtle/redicat/blob/main/docs/cli.md#install) in the checkout (`docs/cli.md`). On macOS check Xcode Command Line Tools and Homebrew's cmake, pkgconf and llvm. On Debian or Ubuntu check build-essential, cmake, pkg-config, clang, libclang-dev and compression development headers.
- Install Bayes only on request. Look for the checkout's `.venv/bin/python` or a compatible environment with PyMC, ArviZ, JAX and NumPyro. If missing, run `sh scripts/install.sh bayes`. It creates a dedicated Python 3.12 venv with `python3.12 -m venv .venv`, installs the CPU requirements and checks devices. If Python 3.12 is missing and uv is available, use `uv python install 3.12` and `PYTHON="$(uv python find 3.12)" sh scripts/install.sh bayes`. Keep the printed interpreter and script paths. Bayes alone needs no Cargo.

For a missing Rust toolchain, use the [official installer](https://rust-lang.org/tools/install/) in a fresh directory, then retry setup in the checkout.

```bash
curl --proto '=https' --tlsv1.2 -fsS https://sh.rustup.rs -o rustup-init.sh
sh rustup-init.sh -y --profile minimal --default-toolchain stable
. "$HOME/.cargo/env"
cargo --version
```

If Python reports that ensurepip is unavailable, install the matching venv package (for example, `python3.12-venv` on Ubuntu 24.04) and create a fresh environment. Use `REDICAT_VENV` to select a new path without disturbing an existing project.

## Choose the inputs

1. For alignments, check coordinate sorting, index, contig names, genome build, barcode list, and CB/UB tags. Check the aligner's MAPQ scale before accepting 255. Confirm strand handling from the protocol. Preserve sample identity since barcodes are trimmed at the first hyphen.
2. For an existing matrix, verify it came from `bam2mtx`, uses the intended library and has the needed candidate sites. Check that the FASTA has a .fai and matches the alignment and BED. Use separate, unused output paths.
3. For a CSV, skip alignment processing. For a call H5AD, use the per-cell counts and matching expression QC described below.

## Get the hg38 regions

[Dfam](https://dfam.org/about) catalogs repeat families. [gnomAD](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) reports variant frequencies in human populations. The common-variant BED helps screen out DNA variants that could look like RNA editing. It cannot rule out rare or sample-specific variants.

**Dfam AG** means A-to-I editing in the supplied repeat intervals. Sequencing reads inosine as G, so use `--editingtype ag`. The Dfam BED already excludes the supplied gnomAD common-variant intervals. Use `--include-bed` alone for this selection.

**CT outside gnomAD common variants** starts from the full candidate list, including sites outside repeats. Use `--editingtype ct` with `--exclude-bed`. Never reuse the AG whitelist for this example.

Use these only for hg38 with matching chromosome names. The release tag is `regions-hg38-v1`. Run `sh "$SKILL_DIR/scripts/regions.sh" ag regions` or replace `ag` with `ct`. Set SKILL_DIR to the directory containing this file. The helper checks local files first, fetches missing assets, and verifies SHA256 and gzip. If a release asset is unavailable, use a verified local copy or request the file. Do not silently drop a mask.

| Analysis | GitHub Release asset | Selection |
| --- | --- | --- |
| A-to-I (AG) | [DFAM_gnomad_exclude.hg38.bed.gz](https://github.com/aStudyingTurtle/redicat/releases/download/regions-hg38-v1/DFAM_gnomad_exclude.hg38.bed.gz) | Include the supplied Dfam intervals |
| C-to-U (CT) | [gnomad.v4.1.common_variant.hg38.bed.gz](https://github.com/aStudyingTurtle/redicat/releases/download/regions-hg38-v1/gnomad.v4.1.common_variant.hg38.bed.gz) | Exclude gnomAD v4.1 common variants from all candidates |

## Run the requested steps

> Use chr22.bam and the matching barcodes to build one hg38 matrix. Run Dfam AG with the prefiltered repeat BED. Separately, run CT on all candidates outside the gnomAD v4.1 common-variant mask. Export both site lists and report how many sites contributed to scEI.

Use a matching indexed hg38 FASTA. Run only the requested calls.

```bash
mkdir -p work
redicat bulk test/chr22.bam --output work/bulk.tsv.gz --threads 4
redicat bam2mtx --bam test/chr22.bam --barcodes test/barcodes.tsv.gz \
  --tsv work/bulk.tsv.gz --output work/base.h5ad --threads 4

redicat call --input work/base.h5ad --fa work/chr22.fa \
  --site-white-list work/bulk.tsv.gz --editingtype ag \
  --include-bed regions/DFAM_gnomad_exclude.hg38.bed.gz \
  --output-site-list work/ag.sites.tsv.gz --output work/ag.h5ad --threads 4

redicat call --input work/base.h5ad --fa work/chr22.fa \
  --site-white-list work/bulk.tsv.gz --editingtype ct \
  --exclude-bed regions/gnomad.v4.1.common_variant.hg38.bed.gz \
  --output-site-list work/ct.sites.tsv.gz --output work/ct.h5ad --threads 4
```

Use `--editingtype ct` for C-to-U. If only a matrix and BED are available, omit `--site-white-list` to select from matrix coordinates. A TSV alone needs a header with chromosome and 1-based position in the first two columns. TSV plus BED uses named CHR and POS columns. BED intervals are 0-based, half-open. Omit `--output-site-list` unless the selection is needed. See the [CLI guide](https://github.com/aStudyingTurtle/redicat/blob/main/docs/cli.md).

Check the cell axis and count sites with both `is_editing_site` and `filter_pass`. Those sites contribute to observed scEI = alt / (ref + alt). Report cells with zero denominator separately. If no sites contribute, check contigs, build, depth, barcodes and masks before changing thresholds.

## Fit Bayes when requested

For a CPU installation check, generate a CSV with `.venv/bin/python examples/simulate_counts.py > simulated.csv` in the checkout. Use a fresh output directory and the short example in the guide. On macOS, if PyTensor reports `library 'd64' not found`, prefix the model command with `PYTENSOR_FLAGS=cxx=`. Keep simulated results separate from biological data.

Use the [Bayes guide](https://github.com/aStudyingTurtle/redicat/blob/main/docs/bayesian_model.md) for the independent simulated example, CSV preparation and diagnostics. Join ref, alt and others to total_counts, total_counts_mt and total_counts_ribo from expression data by unique cell ID. Never derive expression depth from editing counts. Require at least 20 cells after filtering.

Run the selected Python interpreter with `redicat_bayes.py --input counts.csv --output_dir model --editing_type ag --group cell_type --phase_col none` for grouped AG data without phase. Use `--editing_type cu` for CT. Use `--group none` for an ungrouped fit. Review convergence and predictive checks before interpreting group contrasts. Keep observed scEI, cell posterior estimates and group means distinct. Report versions, inputs, masks, output paths and any failed checks.
