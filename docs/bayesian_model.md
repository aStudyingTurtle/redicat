# Fit the REDiCAT Bayesian model

> Install REDiCAT Bayes for CPU use. Generate the 64-cell simulated CSV, run the short example and confirm that the output contains one posterior summary per cell and a contrast between A and B.

The [Python program](../redicat_bayes.py) takes a CSV with one row per cell. If you already have the counts and expression quality metrics, you can use Bayes without Rust, alignment files or BED annotations.

## Install

From the repository root, run `sh scripts/install.sh bayes` to create a dedicated Python 3.12 environment, install the pinned CPU dependencies and check the backend. Set `REDICAT_VENV` to use another dedicated path. Reuse an existing compatible interpreter by substituting it for `.venv/bin/python` below.

For manual installation, use these equivalent steps. If Python 3.12 is missing and you have [uv](https://docs.astral.sh/uv/), run `uv python install 3.12` and use `uv venv --python 3.12 --seed .venv` in place of the first line.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-model-validation.txt
.venv/bin/python -m pip check
.venv/bin/python redicat_bayes.py --version
JAX_PLATFORMS=cpu .venv/bin/python -c 'import jax, numpyro, pymc, arviz; print(jax.devices())'
```

Expect a CPU device. The version command alone skips backend imports. For a compatible NVIDIA CUDA 13 host, use the separate [GPU requirements](../requirements-model-validation-gpu.txt) in a fresh environment, omit the CPU override and verify that JAX lists a GPU.

## Run the simulated example

The [generator](../examples/simulate_counts.py) uses a fixed seed for two synthetic groups. All counts, cell IDs and QC values are simulated independently of the chr22 example. Use a fresh output directory because reruns replace managed files.

```bash
mkdir -p work
.venv/bin/python examples/simulate_counts.py > work/simulated.csv
PYTENSOR_FLAGS=cxx= JAX_PLATFORMS=cpu .venv/bin/python redicat_bayes.py \
  --input work/simulated.csv --output_dir work/model \
  --editing_type ag --group cell_type --phase_col none --seed 73 \
  --chains 2 --cores 2 --chain_method_vectorized --tune 32 --draws 32 \
  --cell_posterior_draws 32 --prior_predictive_samples 32 \
  --ppc-max-samples 32 --ppc-plots none --loo-pit-mode none
```

The example disables PyTensor C++ compilation to work around a macOS linker error (`library 'd64' not found`). JAX still runs the NumPyro sampler. On systems with working native compilation, you can omit `PYTENSOR_FLAGS=cxx=`.

Check the outputs with the same interpreter.

```bash
.venv/bin/python - <<'PY'
from pathlib import Path
import pandas as pd

root = Path("work/model")
cells = pd.read_csv(root / "tables/cell_adjusted_scei_posterior.csv")
groups = pd.read_csv(root / "tables/group_contrasts.csv")
assert len(cells) == cells.cell_id.nunique() == 64
assert cells.p_edit_mean.between(0, 1).all()
assert len(groups) == 1 and {groups.group_a[0], groups.group_b[0]} == {"A", "B"}
for name in ("posterior_inference_data.nc", "diagnostics/sampling_diagnostics.csv",
             "diagnostics/ppc_scorecard.csv", "run_config.json", "REPORT.md"):
    assert (root / name).stat().st_size > 0
print(len(cells), "cells,", len(groups), "contrast")
PY
```

The two short chains test execution. Expect warnings about too few samples for reliable convergence estimates. Use longer chains and inspect the diagnostics before drawing conclusions from real data.

## Prepare the input

> Join the Dfam AG counts in work/ag.h5ad to expression QC by cell ID. Stop if identifiers collide or are missing. Fit the model by cell type without a phase term. Report the number of cells retained and any diagnostic warnings.

In the [chr22 example](cli.md#hg38-regions), `work/ag.h5ad` summarizes A-to-I editing in Dfam repeats with gnomAD common variants removed. The CT run uses all candidates outside the gnomAD mask. The two scEI values therefore describe different sets of sites. The Bayes `--editing_type` option selects a prior preset. It cannot change which sites contributed to the input counts.

For real data, export one editing type and region set at a time. Use these CSV fields.

| Field | Source and meaning |
| --- | --- |
| `cell_id` | Unique, nonblank ID. Preserve leading zeros and sample identity. |
| `ref`, `alt`, `others` | Nonnegative integer counts in the call H5AD's `obs` table |
| `total_counts` | Positive expression library size for the same cell |
| `total_counts_mt`, `total_counts_ribo` | Mitochondrial and ribosomal expression totals |
| `cell_type`, `phase`, `batch` | Metadata for the selected model terms |

A chr22 BAM alone cannot supply whole-transcriptome QC. The following export requires the [AG call output](cli.md#call-ag-and-ct) and a matching `expression.h5ad` with QC fields and cell types in `obs`. Use a separate environment with `anndata` as described under [checking the H5AD files](cli.md#check-the-results).

```bash
work/check-env/bin/python - <<'PY'
import anndata as ad

def read_obs(path, columns):
    data = ad.read_h5ad(path, backed="r")
    try:
        return data.obs[columns].copy()
    finally:
        data.file.close()

counts = read_obs("work/ag.h5ad", ["ref", "alt", "others"])
qc = read_obs("expression.h5ad", ["total_counts", "total_counts_mt",
                                 "total_counts_ribo", "cell_type"])
qc.index = qc.index.map(lambda name: str(name).strip().split("-", 1)[0])
if not counts.index.is_unique or not qc.index.is_unique or "" in qc.index:
    raise ValueError("Check sample IDs and barcode suffixes before joining")
joined = counts.join(qc, how="left", validate="one_to_one")
if joined.isna().any().any() or not joined.index.equals(counts.index):
    raise ValueError("Missing or misaligned expression metadata")
joined.to_csv("work/ag.csv", index_label="cell_id")
PY
```

The example mirrors the barcode trimming in `bam2mtx` for one library. If two libraries share barcodes, establish sample identity before merging. For CT, use `work/ct.h5ad`, write `work/ct.csv` and choose `--editing_type cu` (`ct` is an alias).

Run a full fit after validating the input. Choose a new output directory for each run. On affected Macs, prepend `PYTENSOR_FLAGS=cxx=` as in the short example.

```bash
.venv/bin/python redicat_bayes.py --input work/ag.csv --output_dir work/model_ag \
  --editing_type ag --group cell_type --phase_col none --seed 73
```

By default the model expects `cell_type` and `phase`. Set `--group none` for an ungrouped fit and `--phase_col none` when phase is unavailable. Use `--other-batch-random` to enable the batch term with multiple batches.

Check how many cells survive invalid counts, invalid QC and the minimum `ref + alt` depth (default 1). The program needs at least **20 cells** after filtering and any `--max_cells` subsampling. Covariates are standardized on the retained cells.

## What the model estimates

| Result | Interpretation |
| --- | --- |
| Observed scEI from `redicat call` | Observed alt / (ref + alt), undefined when the denominator is zero |
| `tables/cell_adjusted_scei_posterior.csv` | Posterior summaries for each cell's latent editing fraction (`p_edit_*`) and other-base fraction (`p_other_*`) |
| `tables/group_adjusted_scei_summary.csv` | Group editing probability from the fitted group effect |
| `tables/group_contrasts.csv` | Pairwise differences between those group probabilities |
| Tables ending in `_observed_mix.csv` | Average latent editing fractions for the actual cells in each group and their differences |

Cell composition and finite read depth can make the two group summaries differ. Neither estimates a causal effect. Use `run_config.json` to check the effective terms, priors and output settings. The default naming scheme uses scEI. `--output-names legacy` writes the earlier CEI labels.

### Model and priors

For cell i, let y = (ref, alt, others) and n be its sum. The model uses a Dirichlet–multinomial likelihood. The editing probability p is conditional on the base being reference or alternate. The other-base probability is q.

```text
logit(p) = edit intercept + edit group effect
logit(q) = other intercept + other group effect + optional phase and batch effects
           + mt slope × z(mt fraction) + ribosomal slope × z(ribosomal fraction)
log(kappa) = concentration intercept + depth slope × z(log1p(total_counts))
pi = ((1-q)(1-p), (1-q)p, q)
alpha = kappa × pi + dm_alpha_offset
y ~ DirichletMultinomial(n, alpha)
```

Each fraction uses expression library size as its denominator. The z-scores use population standard deviation. Depth affects concentration, while expression fractions affect q. The offset is added to each of the three components. For each fitted draw the program samples θ from Dirichlet(alpha + y). Cell scEI for that draw is θ_alt / (θ_ref + θ_alt).

The presets set Normal priors on logit intercepts centered at the logits of the listed probabilities. Group offsets use zero-sum Normal priors with scale 0.8. Explicit prior flags take precedence. Use `--editing_type none` for parser defaults.

| Prior parameter | ag | cu or ct |
| --- | ---: | ---: |
| Editing probability center, logit SD | 0.08, 1.0 | 0.03, 0.8 |
| Other probability center, logit SD | 0.03, 0.9 | 0.01, 0.7 |
| Log concentration intercept mean, SD | −0.3, 0.7 | 0.2, 0.6 |
| Depth slope mean, SD | 0, 0.25 | 0, 0.20 |
| QC slope mean, SD | 0, 0.25 | 0, 0.25 |
| Phase SD, batch scale | 0.2, 0.5 | 0.2, 0.5 |

## Assess a fit

1. Read `REPORT.md`, `diagnostics/sampling_diagnostics.csv` and `diagnostics/convergence_warnings.csv`. Inspect divergences, R-hat, effective sample size, tree depth and energy diagnostics together. NumPyro NUTS defaults to four chains, 1,000 warmup and 1,000 retained draws per chain, with target acceptance 0.86.
2. Compare prior simulations and posterior predictions with observed counts and editing fractions. The default uses 500 prior samples and up to 200 posterior predictive replicates. `--ppc-mode full` adds stratified and tail checks. Review Pareto-k before using LOO-PIT. `--lite` skips prior predictive, log-likelihood, posterior predictive and LOO-PIT calculations.
3. Inspect the difference, 95% highest density interval, probability of a positive difference and overlap with the region of practical equivalence (ROPE). The default half-width is 0.1 times the pooled within-group posterior SD, with a 0.02 floor and a between-group fallback. For a prespecified interval use `--rope_mode manual --rope_low -0.02 --rope_high 0.02`.
4. `--advi` uses a mean-field approximation. `--run_sensitivity` compares one-at-a-time prior changes using ADVI for both baseline and perturbed fits. It screens settings before detailed recovery and predictive checks. Check failed fits as well as changes in estimates. Sensitivity analysis requires full mode.
