# REDiCAT

<img src="imgs/logo.png" alt="REDiCAT — RNA Editing Cellular Assessment Toolkit" align="right" width="116">

REDiCAT measures RNA editing in single cells. It finds candidate sites in aligned reads, counts bases per cell and reports an observed single-cell editing index (scEI). An optional Bayesian model estimates cell-level editing probabilities and differences between groups.

## Ask your agent

Paste this into Codex or Claude Code with terminal access.

> Install the REDiCAT CLI and skill from https://github.com/aStudyingTurtle/redicat. Follow the repository setup instructions for your client. Check my environment, set up missing build tools and verify the installation. Leave Bayes for later.

The GitHub workflow requires a revision containing `scripts/install.sh`. If you have the code locally, open the checkout and use this prompt instead.

> Install the REDiCAT CLI and skill from this checkout. Use the installer for your client, verify both components and report their paths.

**Measure Dfam AG and C-to-U editing on one matrix**

> Build one hg38 count matrix from test/chr22.bam and test/barcodes.tsv.gz. For A-to-I editing (AG), use the Dfam repeats with common gnomAD variants already removed. For C-to-U editing (CT), start from all candidates and exclude gnomAD v4.1 common variants. Save separate H5AD files and report how many sites contributed to each result.

[Dfam](https://dfam.org/about) catalogs repetitive DNA families. [gnomAD](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) reports human genetic variation. The [two hg38 BED files](docs/cli.md#hg38-regions) let you focus on repeats and reduce the chance of counting inherited variants as RNA editing.

**Start from existing counts**

> Use work/base.h5ad and work/chr22.fa to calculate C-to-U editing outside gnomAD common variants. Use the sites in the matrix. Export the selected sites and count cells with defined scEI.

**Try Bayes independently**

> Set up REDiCAT Bayes in a Python 3.12 virtual environment. Generate the simulated CSV, run the short CPU example and check the posterior tables and diagnostics. Skip the Rust installation.

## Setup for agents and people

From a [source checkout](https://github.com/aStudyingTurtle/redicat) containing [scripts/install.sh](scripts/install.sh), choose the command for your client. The [skill](skills/redicat/SKILL.md) includes input checks, region downloads and analysis instructions.

| Install | Command from the repository root |
| --- | --- |
| CLI and Codex skill | `sh scripts/install.sh codex` |
| CLI and Claude Code skill | `sh scripts/install.sh claude` |
| CLI only | `sh scripts/install.sh cli` |
| Skill only | `sh scripts/install.sh skill-codex` or `sh scripts/install.sh skill-claude` |
| Bayes only | `sh scripts/install.sh bayes` |

Check for an existing `redicat` first. If a build is needed, follow [Rust and native prerequisites](docs/cli.md#install). The installer prints the executable path. Use its PATH instruction if needed, verify `redicat --version` and check that `redicat call --help` lists both BED options. The skill goes in `~/.agents/skills/redicat` for Codex or `~/.claude/skills/redicat` for Claude Code. Start a new session if it does not appear. A locally modified skill is preserved.

## Run it yourself

- [From chr22.bam to two editing profiles](docs/cli.md) covers installation, the reference, [hg38 region files](docs/cli.md#hg38-regions), all three commands and result checks. Supply the BAM and matching barcodes. They are local example inputs outside Git.
- [Fit the Bayesian model](docs/bayesian_model.md) starts with an independent simulated CSV. For real data, [join the call output to expression QC](docs/bayesian_model.md#prepare-the-input) by cell ID.

![REDiCAT workflow from pooled candidate sites through per-cell base counts to editing counts](imgs/redicat.png)

*The three CLI stages share a set of candidate sites. The site counts in the diagram are illustrative. See the [chr22 results](docs/cli.md#check-the-results) for the worked example.*

| Stage | Result |
| --- | --- |
| `redicat bulk` | Candidate sites and pooled base counts in a gzipped TSV |
| `redicat bam2mtx` | Reusable cell-by-site base counts in a sparse H5AD |
| `redicat call` | Site annotations, allele counts and observed scEI for each cell |
| `redicat_bayes.py` | Posterior summaries, group contrasts and model diagnostics |

Observed scEI is `alt / (ref + alt)` over selected sites that pass filtering. A cell with zero denominator has undefined scEI. Compare the [model estimates](docs/bayesian_model.md#what-the-model-estimates) separately.

<p align="center">
  <img src="imgs/redicat-1.png" width="725" alt="How REDiCAT groups per-cell base counts into reference, alternate and other counts">
</p>

## Citation

Wei, T., Li, J., Lei, X., Lin, R., Wu, Q., Zhang, Z., Shuai, S., & Tian, R. (2025). [Multimodal CRISPR screens uncover DDX39B as a global repressor of A-to-I RNA editing](https://doi.org/10.1016/j.celrep.2025.116009). *Cell Reports, 44*(7).
