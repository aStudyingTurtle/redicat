#!/usr/bin/env python3
"""
Bayesian hierarchical modeling for single-cell RNA editing counts
using a collapsed Dirichlet-Multinomial (DM) fit with exact post hoc
recovery of latent cell compositions.

This CLI keeps the same DM likelihood as bayes_dm_cli.py, but after fitting
the collapsed model it recovers the cell-level latent compositions implied by
the DM hierarchy for posterior summaries. Concretely, if

    theta_i | alpha_i ~ Dirichlet(alpha_i)
    y_i | theta_i ~ Multinomial(n_i, theta_i)

then y_i marginally follows a Dirichlet-Multinomial distribution. After
fitting the collapsed DM model, this script samples exact posterior draws of
the latent cell composition

    theta_i | y_i, alpha_i ~ Dirichlet(alpha_i + y_i),

and reports cell-level scEI and P(others) summaries from theta_i. This is
statistically coherent and avoids adding a second cell-dispersion layer that
would be partly confounded with the existing DM concentration kappa.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import itertools
import json
import logging
import math
import multiprocessing
import os
import re
import shutil
import sys
import tempfile
import traceback
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

DEFAULT_CHAINS = 4
DEFAULT_PPC_RATE_TOLERANCE = 0.001
PPC_FAIL_BELOW = 0.01
PPC_WARN_BELOW = 0.05
PPC_PRIMARY_METRICS = ("total_count_bias", "fraction_within_tolerance")
_REPORT_TITLE = "# Bayesian RNA Editing Analysis Report (Collapsed Dirichlet-Multinomial + Exact Cell-Composition Recovery)"
__version__ = "0.4.3"

# Only REDICAT-owned schema tokens are translated. Cell IDs, group labels,
# input paths and arbitrary table values must never undergo text replacement.
_LEGACY_SCHEMA = {
    name: name.replace("scei", "cei") for name in (
        "obs_scei", "pred_scei_mean", "scei_residual",
        "rep_scei_mean", "rep_scei_lo_95", "rep_scei_hi_95",
        "scei_delta", "scei_delta_lo_95", "scei_delta_hi_95",
        "obs_scei_nonfinite_prop", "rep_scei_nonfinite_prop",
        "group_mean_scei", "group_scei_contrast", "mean_scei",
        "scei_ge_0p95_prop", "scei_q95", "scei_q99", "top_1pct_scei_mean",
        "obs_mean_scei", "pred_mean_scei", "pred_scei_lo_95", "pred_scei_hi_95",
        "observed_mix_latent_cell_scei_mean", "observed_mix_latent_cell_scei_delta",
        "model_based_standardized_scei_mean", "model_based_standardized_scei_delta",
    )
}
_LEGACY_FILES = {
    name: name.replace("scei", "cei") for name in (
        "cell_adjusted_scei_posterior.csv", "group_adjusted_scei_summary.csv",
        "group_adjusted_scei_summary_observed_mix.csv",
        *(f"{stem}.{ext}" for stem in (
            "cell_adjusted_scei_distribution", "ppc_global_scei_distribution"
        ) for ext in ("png", "pdf")),
    )
}


@dataclass(frozen=True)
class OutputNames:
    """Explicit serialization policy; computation always uses the scEI schema."""

    mode: str = "scei"

    def __post_init__(self) -> None:
        if self.mode not in {"scei", "legacy"}:
            raise ValueError(f"Unknown output naming mode: {self.mode}")

    @classmethod
    def from_args(cls, args: argparse.Namespace) -> "OutputNames":
        return cls(getattr(args, "output_names", "scei"))

    def path(self, path: Path) -> Path:
        return path.with_name(_LEGACY_FILES.get(path.name, path.name)) if self.mode == "legacy" else path

    def token(self, value: str) -> str:
        return _LEGACY_SCHEMA.get(value, value) if self.mode == "legacy" else value

    def text(self, owned_text: str) -> str:
        """For program-authored prose only, never interpolated user text."""
        if self.mode == "scei":
            return owned_text
        result = owned_text.replace("scEI", "CEI")
        for canonical, legacy in _LEGACY_FILES.items():
            result = result.replace(canonical, legacy)
        return result

    def table(self, frame: "pd.DataFrame") -> "pd.DataFrame":
        if self.mode == "scei":
            return frame
        result = frame.rename(columns=_LEGACY_SCHEMA)
        for column in ("statistic", "metric", "estimand"):
            if column in result.columns:
                result[column] = result[column].replace(_LEGACY_SCHEMA)
        return result


def _remove_named_output(directory: Path, canonical: str) -> None:
    for name in {canonical, _LEGACY_FILES.get(canonical, canonical)}:
        (directory / name).unlink(missing_ok=True)


def clean_managed_cell_outputs(tables_dir: Path, figures_dir: Path) -> None:
    _remove_named_output(tables_dir, "cell_adjusted_scei_posterior.csv")
    for stem in ("cell_adjusted_scei_distribution", "cell_p_other_distribution", "cell_edit_vs_p_other"):
        for ext in ("png", "pdf"):
            _remove_named_output(figures_dir, f"{stem}.{ext}")


EDITING_TYPE_PRIOR_PRESETS: Dict[str, Dict[str, float]] = {
    "ag": {
        "prior_edit_mean": 0.08,
        "prior_edit_sd": 1.0,
        "prior_other_mean": 0.03,
        "prior_other_sd": 0.9,
        "eta_other_mt_prior_mean": 0.0,
        "eta_other_mt_prior_sd": 0.25,
        "eta_other_ribo_prior_mean": 0.0,
        "eta_other_ribo_prior_sd": 0.25,
        "eta_phase_prior_sd": 0.2,
        "kappa_log_intercept_prior_mean": -0.3,
        "kappa_log_intercept_prior_sd": 0.7,
        "kappa_log_library_depth_slope_prior_mean": 0.0,
        "kappa_log_library_depth_slope_prior_sd": 0.25,
        "other_batch_prior_sd": 0.5,
    },
    "cu": {
        "prior_edit_mean": 0.03,
        "prior_edit_sd": 0.8,
        "prior_other_mean": 0.01,
        "prior_other_sd": 0.7,
        "eta_other_mt_prior_mean": 0.0,
        "eta_other_mt_prior_sd": 0.25,
        "eta_other_ribo_prior_mean": 0.0,
        "eta_other_ribo_prior_sd": 0.25,
        "eta_phase_prior_sd": 0.2,
        "kappa_log_intercept_prior_mean": 0.2,
        "kappa_log_intercept_prior_sd": 0.6,
        "kappa_log_library_depth_slope_prior_mean": 0.0,
        "kappa_log_library_depth_slope_prior_sd": 0.20,
        "other_batch_prior_sd": 0.5,
    },
}


_TMP_BASE = Path(tempfile.gettempdir()).resolve()
os.environ.setdefault("PYTENSOR_BASE_COMPILEDIR", str(_TMP_BASE / "pytensor_cache"))
os.environ.setdefault("MPLCONFIGDIR", str(_TMP_BASE / "mplconfig"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
Path(os.environ["PYTENSOR_BASE_COMPILEDIR"]).mkdir(parents=True, exist_ok=True)
if "PYTENSOR_FLAGS" not in os.environ:
    os.environ["PYTENSOR_FLAGS"] = f"base_compiledir={_TMP_BASE / 'pytensor_cache'}"
elif (
    "base_compiledir" not in os.environ["PYTENSOR_FLAGS"]
    and "compiledir" not in os.environ["PYTENSOR_FLAGS"]
):
    os.environ["PYTENSOR_FLAGS"] = (
        os.environ["PYTENSOR_FLAGS"].rstrip(",")
        + ("," if os.environ["PYTENSOR_FLAGS"] else "")
        + f"base_compiledir={_TMP_BASE / 'pytensor_cache'}"
    )


import arviz as az
import matplotlib
import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt
import seaborn as sns
import xarray as xr
from scipy import stats
from scipy.special import gammaln


matplotlib.use("Agg")
from matplotlib import pyplot as plt


try:
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
except Exception:  # pragma: no cover
    jax = None
    jnp = None

try:
    import numpyro
except Exception:  # pragma: no cover
    numpyro = None


EPS = 1e-9
DEFAULT_DM_ALPHA_OFFSET = 1e-6


def ensure_required_backends() -> None:
    missing: List[str] = []
    if numpyro is None:
        missing.append("numpyro")
    if jax is None or jnp is None:
        missing.append("jax/jaxlib")
    if missing:
        raise ImportError(
            "Missing required dependencies for this CLI: "
            f"{', '.join(missing)}. "
            "This workflow always uses NumPyro-backed NUTS in PyMC and JAX-based "
            "cell-level posterior recovery. Please install the missing package(s) and rerun."
        )


@dataclass
class EncodedCovariates:
    group_idx: np.ndarray
    batch_idx: np.ndarray
    phase_idx: np.ndarray
    group_labels: List[str]
    batch_labels: List[str]
    phase_labels: List[str]
    has_group: bool
    has_batch: bool
    has_phase: bool


@dataclass
class PosteriorCellSummary:
    draws: np.ndarray
    p_other_draws: np.ndarray
    summary_df: pd.DataFrame


@dataclass
class LooPitDiagnostics:
    name: str
    pointwise_df: pd.DataFrame
    summary_df: pd.DataFrame
    stratified_summary_df: pd.DataFrame


@dataclass
class PosteriorPredictiveCheckResult:
    summary_df: pd.DataFrame
    loo_pit: Optional[LooPitDiagnostics]
    loo_pit_alt_marginal_total: Optional[LooPitDiagnostics] = None
    loo_pit_other_marginal_total: Optional[LooPitDiagnostics] = None
    output_plan: Optional["PpcOutputPlan"] = None
    scorecard: Optional[pd.Series] = None
    invalid_count_log_likelihood: bool = False
    figure_sha256: Optional[Dict[Path, str]] = None


@dataclass(frozen=True)
class PpcOutputPlan:
    ppc_mode: str
    ppc_plots: str
    loo_pit_mode: str
    write_global_summary: bool
    write_phase_summary: bool
    write_phase_plot: bool
    write_full_tables: bool
    write_loo_pointwise: bool
    write_loo_summary_files: bool
    make_basic_plots: bool
    make_full_plots: bool
    ppc_target: str = "same-cell"
    ppc_rate_tolerance: float = DEFAULT_PPC_RATE_TOLERANCE

    def as_dict(self) -> Dict[str, Any]:
        return {
            "ppc_mode": self.ppc_mode,
            "ppc_target": self.ppc_target,
            "ppc_rate_tolerance": self.ppc_rate_tolerance,
            "ppc_plots": self.ppc_plots,
            "loo_pit_mode": self.loo_pit_mode,
            "write_global_summary": self.write_global_summary,
            "write_phase_summary": self.write_phase_summary,
            "write_phase_plot": self.write_phase_plot,
            "write_full_tables": self.write_full_tables,
            "write_loo_pointwise": self.write_loo_pointwise,
            "write_loo_summary_files": self.write_loo_summary_files,
            "make_basic_plots": self.make_basic_plots,
            "make_full_plots": self.make_full_plots,
        }


@dataclass
class GroupEffectSummary:
    group_draws: np.ndarray
    summary_df: pd.DataFrame
    contrast_df: pd.DataFrame
    method: str
    batch_weight_df: Optional[pd.DataFrame]
    phase_weight_df: Optional[pd.DataFrame]
    depth_weight_df: Optional[pd.DataFrame] = None
    support_df: Optional[pd.DataFrame] = None
    support_summary_df: Optional[pd.DataFrame] = None


@dataclass
class SensitivityBaselineArtifacts:
    warning_df: pd.DataFrame
    ppc_result: PosteriorPredictiveCheckResult
    cell_post: PosteriorCellSummary


_SENSITIVITY_WORKER_ARGS: Optional[argparse.Namespace] = None
_SENSITIVITY_WORKER_DF: Optional[pd.DataFrame] = None
_SENSITIVITY_WORKER_COV: Optional[EncodedCovariates] = None
_SENSITIVITY_WORKER_PASS2_DIR: Optional[Path] = None


def sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-x))


def logit(p: float) -> float:
    p = min(max(p, EPS), 1.0 - EPS)
    return math.log(p / (1.0 - p))


def ensure_output_dirs(output_dir: Path) -> Dict[str, Path]:
    paths = {
        "root": output_dir,
        "tables": output_dir / "tables",
        "figures": output_dir / "figures",
        "diagnostics": output_dir / "diagnostics",
    }
    for p in paths.values():
        p.mkdir(parents=True, exist_ok=True)
    return paths


def build_ppc_output_plan(
    args: argparse.Namespace, cov: EncodedCovariates, df: pd.DataFrame
) -> PpcOutputPlan:
    ppc_mode = str(getattr(args, "ppc_mode", "basic"))
    ppc_plots = str(getattr(args, "ppc_plots", "basic"))
    loo_pit_mode = str(getattr(args, "loo_pit_mode", "primary"))
    write_full_tables = ppc_mode == "full"
    make_basic_plots = ppc_plots in {"basic", "full"}
    make_full_plots = ppc_plots == "full"
    has_phase_strata = bool(cov.has_phase and df["_phase"].nunique() > 1)
    return PpcOutputPlan(
        ppc_mode=ppc_mode,
        ppc_plots=ppc_plots,
        loo_pit_mode=loo_pit_mode,
        write_global_summary=True,
        write_phase_summary=bool(write_full_tables and has_phase_strata),
        write_phase_plot=bool(make_full_plots and has_phase_strata),
        write_full_tables=bool(write_full_tables),
        write_loo_pointwise=bool(loo_pit_mode == "full"),
        write_loo_summary_files=bool(loo_pit_mode in {"primary", "full"}),
        make_basic_plots=bool(make_basic_plots),
        make_full_plots=bool(make_full_plots),
        ppc_rate_tolerance=getattr(args, "ppc_rate_tolerance", DEFAULT_PPC_RATE_TOLERANCE),
    )


def _managed_ppc_table_names() -> List[str]:
    return [
        "loo_pit_alt_marginal_total_pointwise.csv",
        "loo_pit_alt_marginal_total_stratified_summary.csv",
        "loo_pit_alt_marginal_total_summary.csv",
        "loo_pit_calibration_summary.csv",
        "loo_pit_edit_cond_refalt_pointwise.csv",
        "loo_pit_edit_cond_refalt_stratified_summary.csv",
        "loo_pit_edit_cond_refalt_summary.csv",
        "loo_pit_other_marginal_total_pointwise.csv",
        "loo_pit_other_marginal_total_stratified_summary.csv",
        "loo_pit_other_marginal_total_summary.csv",
        "loo_pit_pointwise.csv",
        "loo_pit_stratified_summary.csv",
        "loo_pit_summary.csv",
        "ppc_boundary_tail_summary.csv",
        "ppc_cell_residuals.csv",
        "ppc_edit_other_coupling.csv",
        "ppc_global_summary.csv",
        "ppc_group_contrast_summary.csv",
        "ppc_group_summary.csv",
        "ppc_phase_summary.csv",
        "ppc_quantile_residual_summary.csv",
        "ppc_quantile_residuals.csv",
        "ppc_residual_summary.csv",
        "ppc_scorecard.csv",
        "ppc_same_cell_metrics.csv",
        "ppc_same_cell_scorecard.csv",
        "ppc_same_cell_mae_scorecard.csv",
        "ppc_same_cell_predictions.csv",
        "ppc_candidate_metrics.csv",
        "ppc_threshold_sensitivity.csv",
        "ppc_experiment_log.csv",
        "ppc_output_manifest.json",
        "ppc_stratified_summary.csv",
        "ppc_summary.csv",
    ]


def _managed_ppc_figure_names(*, diagnostics: bool) -> set[str]:
    targets = ("loo_pit_edit_cond_refalt", "loo_pit_alt_marginal_total",
               "loo_pit_other_marginal_total")
    prefixes = ("loo_pit", *targets)
    stems = {f"{prefix}_overview" for prefix in prefixes}
    stems.add("pareto_k_vs_depth")
    if diagnostics:
        strata = ("depth", "others", "group", "batch", "phase", "pareto_k")
        stems.update(f"{prefix}_stratified_{key}" for prefix in prefixes for key in strata)
        stems.update(f"{target}_pareto_k_vs_depth" for target in targets)
    else:
        stems.update({
            "ppc_residual_vs_depth", "ppc_residual_by_group", "ppc_edit_vs_other_coupling",
            "ppc_group_contrast_overview", "ppc_global_scei_distribution",
            "ppc_global_cei_distribution", "ppc_global_p_other_distribution",
            "ppc_library_depth_stratified", "ppc_other_library_depth_stratified",
            "ppc_mt_frac_stratified", "ppc_ribo_frac_stratified", "ppc_phase_stratified",
            "ppc_stratified_heatmap", "pareto_k_by_group",
        })
    return {f"{stem}.{ext}" for stem in stems for ext in ("png", "pdf")}


def clean_managed_ppc_outputs(out_dir: Path, figures_dir: Path) -> None:
    manifest = out_dir / "ppc_output_manifest.json"
    hashes = {}
    if manifest.is_file() and not manifest.is_symlink():
        try:
            data = json.loads(manifest.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("figure_sha256"), dict):
                hashes = data["figure_sha256"]
        except (OSError, ValueError):
            logging.warning("Could not read %s. Preserving existing PPC figures.", manifest)
    for role, directory in (("diagnostics", out_dir), ("figures", figures_dir)):
        tracked = hashes.get(role)
        if not isinstance(tracked, dict) or directory.is_symlink():
            continue
        names = _managed_ppc_figure_names(diagnostics=role == "diagnostics")
        for name, digest in tracked.items():
            if re.sub(r"\.redicat-\d+(?=\.(png|pdf)$)", "", name) not in names:
                continue
            path = directory / name
            if (not path.is_symlink() and path.is_file()
                    and hashlib.sha256(path.read_bytes()).hexdigest() == digest):
                path.unlink(missing_ok=True)
    for name in _managed_ppc_table_names():
        (out_dir / name).unlink(missing_ok=True)


def _publish_ppc_figures(source: Path, destination: Path) -> Dict[Path, str]:
    hashes = {}
    for path in source.iterdir():
        if path.suffix not in {".png", ".pdf"}:
            continue
        content = path.read_bytes()
        target = destination / path.name
        for index in itertools.count(1):
            try:
                with target.open("xb") as stream:
                    stream.write(content)
                break
            except FileExistsError:
                target = destination / f"{path.stem}.redicat-{index}{path.suffix}"
        if target.name != path.name:
            logging.warning("Preserved existing %s. Wrote PPC figure to %s.", path.name, target)
        hashes[target.absolute()] = hashlib.sha256(content).hexdigest()
    return hashes


def clean_managed_prior_predictive_outputs(out_dir: Path, figures_dir: Path) -> None:
    (out_dir / "prior_predictive_summary.csv").unlink(missing_ok=True)
    for directory in [out_dir, figures_dir]:
        for suffix in ["png", "pdf"]:
            (directory / f"prior_predictive.{suffix}").unlink(missing_ok=True)


def clean_managed_group_outputs(tables_dir: Path, figures_dir: Path) -> None:
    for name in [
        "group_adjusted_scei_summary.csv", "group_contrasts.csv",
        "group_adjusted_scei_summary_observed_mix.csv", "group_contrasts_observed_mix.csv",
        "group_contrast_batch_weights.csv", "group_contrast_phase_weights.csv",
        "group_contrast_depth_weights.csv", "group_contrast_support_grid.csv",
        "group_contrast_support_summary.csv",
    ]:
        _remove_named_output(tables_dir, name)
    for name in ["group_posteriors.png", "group_posteriors.pdf", "group_posteriors.forplot.csv"]:
        (figures_dir / name).unlink(missing_ok=True)


def clean_managed_sensitivity_outputs(out_dir: Path) -> None:
    """Remove generated sensitivity artifacts, retaining unrelated files/directories."""
    root = out_dir / "sensitivity"
    if not root.exists():
        return
    for directory, names in [
        (root, ["sensitivity_summary.csv", "sensitivity_pass1_screen_summary.csv"]),
        (root / "pass1", ["pass1_screen_summary.csv", "pass1_promotion_decisions.csv",
                           "pass1_screening_overview.png", "pass1_screening_overview.pdf"]),
        (root / "pass2", ["pass2_summary.csv", "pass2_vs_pass1_comparison.csv",
                           "pass2_summary.png", "pass2_summary.pdf"]),
    ]:
        for name in names:
            (directory / name).unlink(missing_ok=True)
    pass2_dir = root / "pass2"
    if not pass2_dir.exists():
        return
    prior_names = {name for preset in EDITING_TYPE_PRIOR_PRESETS.values() for name in preset}
    figures_dir = pass2_dir / "figures"
    clean_managed_ppc_outputs(figures_dir, figures_dir)
    for run_dir in pass2_dir.iterdir():
        if not run_dir.is_dir() or run_dir.is_symlink():
            continue
        parameter, _, encoded_value = run_dir.name.rpartition("_")
        if parameter not in prior_names:
            continue
        try:
            float(encoded_value.replace("p", ".").replace("m", "-"))
        except ValueError:
            continue
        clean_managed_ppc_outputs(run_dir, figures_dir)
        for name in ["cell_adjusted_scei_posterior.csv", "posterior_summary.csv",
                     "convergence_warnings.csv", "sampling_diagnostics.csv"]:
            _remove_named_output(run_dir, name)
        for stem in ["trace", "trace_fallback", "rhat_distribution"]:
            for suffix in ["png", "pdf"]:
                (run_dir / f"{stem}.{suffix}").unlink(missing_ok=True)


def configure_logging(output_dir: Path, verbose: bool) -> None:
    log_level = logging.DEBUG if verbose else logging.INFO
    handlers = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(output_dir / "run.log", mode="w"),
    ]
    logging.basicConfig(
        level=log_level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=handlers,
    )


def set_plot_style() -> None:
    sns.set_theme(context="paper", style="whitegrid", font_scale=1.1)
    plt.rcParams.update(
        {
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.labelweight": "bold",
            "legend.frameon": False,
        }
    )


def resolve_runtime_args(args: argparse.Namespace) -> argparse.Namespace:
    if not hasattr(args, "chain_method_vectorized"):
        args.chain_method_vectorized = False
    return args


def log_runtime_configuration(args: argparse.Namespace) -> None:
    chain_method = (
        "vectorized" if getattr(args, "chain_method_vectorized", False) else "parallel"
    )
    logging.info(
        "Sampling execution plan: chains=%d cores=%d chain_method=%s lite=%s; sensitivity task workers=%d when enabled",
        args.chains,
        args.cores,
        chain_method,
        bool(getattr(args, "lite", False)),
        args.cores,
    )


def apply_editing_type_prior_defaults(
    args: argparse.Namespace,
    parser_defaults: Optional[Dict[str, Any]] = None,
    explicit_prior_names: Optional[set[str]] = None,
) -> argparse.Namespace:
    editing_type = str(getattr(args, "editing_type", "none") or "none").lower()
    if editing_type == "ct":
        editing_type = "cu"
        args.editing_type = "cu"
    if editing_type == "none":
        return args
    if editing_type not in EDITING_TYPE_PRIOR_PRESETS:
        raise ValueError(f"Unsupported --editing_type: {editing_type}")

    preset = EDITING_TYPE_PRIOR_PRESETS[editing_type]
    for key, value in preset.items():
        if explicit_prior_names is not None:
            if key in explicit_prior_names:
                continue
        elif parser_defaults is not None and getattr(
            args, key, None
        ) != parser_defaults.get(key):
            continue
        setattr(args, key, value)
    return args


def read_counts_csv(path: Path) -> pd.DataFrame:
    columns = pd.read_csv(path, nrows=0).columns
    unnamed = [c for c in columns if c.lower().startswith("unnamed")]
    id_column = "cell_id" if "cell_id" in columns else (unnamed[0] if unnamed else None)
    # A converter preserves both numeric-looking IDs and literal NA/N/A labels,
    # without changing pandas' inference/NA policy for counts or covariates.
    df = pd.read_csv(path, converters={id_column: str} if id_column is not None else None)
    if "cell_id" not in df.columns:
        if unnamed:
            df = df.rename(columns={unnamed[0]: "cell_id"})
        else:
            df = df.reset_index(drop=False).rename(columns={"index": "cell_id"})

    for col in ["ref", "alt", "others"]:
        if col not in df.columns:
            raise ValueError(f"Missing required column '{col}' in {path}")

    df["cell_id"] = df["cell_id"].astype(str)
    invalid_missing_or_nonfinite = np.zeros(len(df), dtype=bool)
    invalid_negative = np.zeros(len(df), dtype=bool)
    invalid_non_integer = np.zeros(len(df), dtype=bool)
    parsed_counts: Dict[str, np.ndarray] = {}

    for col in ["ref", "alt", "others"]:
        parsed = pd.to_numeric(df[col], errors="coerce")
        values = np.asarray(parsed, dtype=float)
        finite = np.isfinite(values)
        non_negative = finite & (values >= 0.0)
        integer_like = finite & np.isclose(
            values, np.round(values), rtol=0.0, atol=1e-9
        )

        invalid_missing_or_nonfinite |= ~finite
        invalid_negative |= finite & ~non_negative
        invalid_non_integer |= non_negative & ~integer_like
        parsed_counts[col] = values

    invalid_any = invalid_missing_or_nonfinite | invalid_negative | invalid_non_integer
    n_invalid = int(np.sum(invalid_any))
    if n_invalid > 0:
        logging.warning(
            (
                "Dropped %d cells with invalid counts in ref/alt/others "
                "(missing_or_nonfinite=%d, negative=%d, non_integer=%d)."
            ),
            n_invalid,
            int(np.sum(invalid_missing_or_nonfinite)),
            int(np.sum(invalid_negative)),
            int(np.sum(invalid_non_integer)),
        )
        df = df.loc[~invalid_any].copy()

    for col in ["ref", "alt", "others"]:
        values = (
            parsed_counts[col][~invalid_any] if n_invalid > 0 else parsed_counts[col]
        )
        df[col] = np.rint(values).astype(np.int64)
    missing_id = df["cell_id"].isna() | df["cell_id"].str.strip().eq("")
    if missing_id.any():
        raise ValueError(f"Missing or blank cell_id in {path} ({int(missing_id.sum())} rows).")
    if df["cell_id"].duplicated().any():
        raise ValueError(f"Duplicate cell_id in {path}; each analyzed cell must have a unique identifier.")
    return df


def build_analysis_dataframe(
    target_path: Path,
    group_col: str,
    batch_col: str,
    phase_col: str,
    min_refalt_depth: int,
    seed: int,
    max_cells: Optional[int],
    allow_missing_group: bool = False,
    allow_missing_phase: bool = False,
) -> pd.DataFrame:
    def _zscore_series(values: pd.Series, name: str) -> pd.Series:
        arr = values.astype(float)
        mu = float(arr.mean())
        sd = float(arr.std(ddof=0))
        if (not np.isfinite(sd)) or sd < 1e-8:
            warnings.warn(
                f"{name} has near-zero variance; using zeros.", RuntimeWarning
            )
            return pd.Series(np.zeros(len(arr), dtype=float), index=arr.index)
        return (arr - mu) / sd

    def _allocate_group_quota_exact(
        group_sizes: np.ndarray,
        total_quota: int,
        rng: np.random.Generator,
    ) -> np.ndarray:
        sizes = np.asarray(group_sizes, dtype=np.int64)
        k = sizes.shape[0]
        if k == 0:
            return np.zeros(0, dtype=np.int64)
        if total_quota <= 0 or np.sum(sizes) <= 0:
            return np.zeros(k, dtype=np.int64)

        raw = total_quota * sizes.astype(float) / float(np.sum(sizes))
        base = np.floor(raw).astype(np.int64)
        base = np.minimum(base, sizes)
        remaining = int(total_quota - int(base.sum()))
        if remaining <= 0:
            return base

        residual = raw - base.astype(float)
        cap = (sizes - base) > 0
        if not np.any(cap):
            return base

        jitter = rng.uniform(0.0, 1e-12, size=k)
        score = np.where(cap, residual + jitter, -1.0)
        order = np.argsort(-score)
        for idx in order:
            if remaining <= 0:
                break
            if not cap[idx]:
                continue
            base[idx] += 1
            remaining -= 1
            if base[idx] >= sizes[idx]:
                cap[idx] = False

        if remaining > 0:
            available = np.where((sizes - base) > 0)[0]
            if available.size > 0:
                extra = rng.choice(
                    available, size=min(remaining, available.size), replace=False
                )
                base[extra] += 1
        return np.minimum(base, sizes)

    df = read_counts_csv(target_path)
    group_col_name = str(group_col or "none")
    batch_col_name = str(batch_col or "")
    phase_col_name = str(phase_col or "none")

    if group_col_name.lower() == "none":
        df["_group"] = "all"
        has_group = False
    elif group_col_name in df.columns:
        df["_group"] = df[group_col_name].fillna("NA").astype(str)
        has_group = True
    else:
        if not allow_missing_group:
            raise ValueError(
                f"Group column '{group_col_name}' not found. Use --group none to disable group effects, "
                "or pass --allow-missing-group to explicitly fall back to a single group."
            )
        logging.warning(
            "Group column '%s' not found; proceeding with a single group because --allow-missing-group was set.",
            group_col_name,
        )
        df["_group"] = "all"
        has_group = False

    if batch_col_name in df.columns:
        df["_batch"] = df[batch_col_name].fillna("NA").astype(str)
        has_batch = True
    else:
        df["_batch"] = "single_batch"
        has_batch = False

    if phase_col_name.lower() == "none":
        df["_phase"] = "all_phase"
        has_phase = False
    elif phase_col_name in df.columns:
        df["_phase"] = df[phase_col_name].fillna("NA").astype(str)
        has_phase = True
    else:
        if not allow_missing_phase:
            raise ValueError(
                f"Phase column '{phase_col_name}' not found. Use --phase_col none to disable phase effects, "
                "or pass --allow-missing-phase to explicitly fall back to no phase effect."
            )
        logging.warning(
            "Phase column '%s' not found; proceeding without phase effects because --allow-missing-phase was set.",
            phase_col_name,
        )
        df["_phase"] = "all_phase"
        has_phase = False

    df["n_refalt"] = (df["ref"] + df["alt"]).astype(np.int64)
    df["n_total"] = (df["ref"] + df["alt"] + df["others"]).astype(np.int64)

    required_qc = ["total_counts", "total_counts_mt", "total_counts_ribo"]
    missing_qc = [col for col in required_qc if col not in df.columns]
    if missing_qc:
        raise ValueError(
            "Missing required QC columns for the current model: "
            f"{missing_qc}. Required: {required_qc}."
        )

    total_counts = pd.to_numeric(df["total_counts"], errors="coerce")
    mt_counts = pd.to_numeric(df["total_counts_mt"], errors="coerce")
    ribo_counts = pd.to_numeric(df["total_counts_ribo"], errors="coerce")
    bad_qc = (
        (~np.isfinite(total_counts))
        | (~np.isfinite(mt_counts))
        | (~np.isfinite(ribo_counts))
        | (total_counts <= 0.0)
    )
    if np.any(bad_qc):
        n_bad = int(np.sum(bad_qc))
        logging.warning(
            "Dropped %d cells with invalid QC depth fields (total_counts/mt/ribo).",
            n_bad,
        )
        df = df.loc[~bad_qc].copy()
        total_counts = total_counts.loc[~bad_qc]
        mt_counts = mt_counts.loc[~bad_qc]
        ribo_counts = ribo_counts.loc[~bad_qc]

    df["_library_depth_raw"] = np.log1p(total_counts).astype(float)
    df["_mt_frac_raw"] = (mt_counts / total_counts).astype(float)
    df["_ribo_frac_raw"] = (ribo_counts / total_counts).astype(float)

    before = len(df)
    df = df.loc[df["n_refalt"] >= min_refalt_depth].copy()
    dropped = before - len(df)
    if dropped > 0:
        logging.info(
            "Filtered %d cells by --min_refalt_depth on ref+alt depth.", dropped
        )

    if max_cells is not None and len(df) > max_cells:
        rng = np.random.default_rng(seed)
        if has_group and df["_group"].nunique() > 1:
            grouped = list(df.groupby("_group", observed=True))
            group_sizes = np.array([len(g) for _, g in grouped], dtype=np.int64)
            quotas = _allocate_group_quota_exact(group_sizes, int(max_cells), rng)
            sampled_list: List[int] = []
            for (label, g), n_take in zip(grouped, quotas):
                del label
                if int(n_take) <= 0:
                    continue
                idx = rng.choice(g.index.to_numpy(), size=int(n_take), replace=False)
                sampled_list.extend(idx.tolist())
            sampled_idx: np.ndarray = np.array(sampled_list, dtype=np.int64)
            if sampled_idx.size != int(max_cells):
                logging.warning(
                    "Group-stratified allocation selected %d instead of target %d cells; filling from remainder.",
                    int(sampled_idx.size),
                    int(max_cells),
                )
                remainder = np.setdiff1d(
                    df.index.to_numpy(dtype=np.int64), sampled_idx, assume_unique=False
                )
                n_need = int(max_cells) - int(sampled_idx.size)
                if n_need > 0 and remainder.size > 0:
                    fill = rng.choice(
                        remainder, size=min(n_need, remainder.size), replace=False
                    )
                    sampled_idx = np.concatenate([sampled_idx, fill.astype(np.int64)])
            df = df.loc[sampled_idx].copy()
        else:
            idx = rng.choice(df.index.to_numpy(), size=max_cells, replace=False)
            df = df.loc[idx].copy()
        logging.warning("Subsampled to %d cells (--max_cells).", len(df))

    if len(df) < 20:
        raise ValueError(
            "Too few cells after filtering; at least 20 cells are required."
        )

    if (df["alt"] > df["n_refalt"]).any():
        raise ValueError("Invalid counts detected: alt cannot exceed ref+alt.")

    # Stable ordering keeps all random-seed based workflows reproducible.
    df = df.sort_values("cell_id").reset_index(drop=True)

    # Standardize on the final analyzed cell set so intercepts describe the
    # average analyzed cell under the active filters/subsampling.
    df["library_depth"] = _zscore_series(df["_library_depth_raw"], "library_depth")
    df["mt_frac"] = _zscore_series(df["_mt_frac_raw"], "mt_frac")
    df["ribo_frac"] = _zscore_series(df["_ribo_frac_raw"], "ribo_frac")
    df = df.drop(columns=["_library_depth_raw", "_mt_frac_raw", "_ribo_frac_raw"])

    if not has_group:
        df["_group"] = "all"
    if not has_batch:
        df["_batch"] = "single_batch"
    if not has_phase:
        df["_phase"] = "all_phase"

    return df


def encode_covariates(df: pd.DataFrame) -> EncodedCovariates:
    group_labels = sorted(df["_group"].astype(str).unique().tolist())
    batch_labels = sorted(df["_batch"].astype(str).unique().tolist())
    phase_labels = sorted(df["_phase"].astype(str).unique().tolist())

    g_map = {g: i for i, g in enumerate(group_labels)}
    b_map = {b: i for i, b in enumerate(batch_labels)}
    p_map = {p: i for i, p in enumerate(phase_labels)}

    group_idx = df["_group"].map(lambda x: g_map[str(x)]).to_numpy(dtype=np.int64)
    batch_idx = df["_batch"].map(lambda x: b_map[str(x)]).to_numpy(dtype=np.int64)
    phase_idx = df["_phase"].map(lambda x: p_map[str(x)]).to_numpy(dtype=np.int64)

    return EncodedCovariates(
        group_idx=group_idx,
        batch_idx=batch_idx,
        phase_idx=phase_idx,
        group_labels=group_labels,
        batch_labels=batch_labels,
        phase_labels=phase_labels,
        has_group=len(group_labels) > 1,
        has_batch=len(batch_labels) > 1,
        has_phase=len(phase_labels) > 1,
    )


def active_formula_terms(
    cov: EncodedCovariates, args: argparse.Namespace
) -> Dict[str, List[str]]:
    eta_edit = ["intercept"]
    if cov.has_group:
        eta_edit.append("group")

    eta_other = ["intercept"]
    if cov.has_group:
        eta_other.append("group")
    if cov.has_phase:
        eta_other.append("phase")
    if getattr(args, "other_batch_random", False) and cov.has_batch:
        eta_other.append("batch_random")
    eta_other.extend(["mt_frac", "ribo_frac"])

    return {
        "eta_edit": eta_edit,
        "eta_other": eta_other,
        "log_kappa": ["intercept", "library_depth"],
    }


def inactive_formula_terms(
    cov: EncodedCovariates, args: argparse.Namespace
) -> Dict[str, Dict[str, str]]:
    inactive: Dict[str, Dict[str, str]] = {
        "eta_edit": {},
        "eta_other": {},
        "log_kappa": {},
    }
    if not cov.has_group:
        reason = "disabled because group has <=1 level or --group none was used"
        inactive["eta_edit"]["group"] = reason
        inactive["eta_other"]["group"] = reason
    if not cov.has_phase:
        inactive["eta_other"][
            "phase"
        ] = "disabled because phase has <=1 level or --phase_col none was used"
    if getattr(args, "other_batch_random", False):
        if not cov.has_batch:
            inactive["eta_other"][
                "batch_random"
            ] = "requested but disabled because batch has <=1 level"
    else:
        inactive["eta_other"][
            "batch_random"
        ] = "disabled because --other-batch-random was not set"
    return {key: val for key, val in inactive.items() if val}


def formula_terms_description(terms: Dict[str, List[str]]) -> str:
    return (
        f"eta_edit = {' + '.join(terms['eta_edit'])}; "
        f"eta_other = {' + '.join(terms['eta_other'])}; "
        f"log_kappa = {' + '.join(terms['log_kappa'])}"
    )


def _build_group_term(
    cov: EncodedCovariates,
    prefix: str,
) -> Any:
    if not cov.has_group:
        return 0.0

    effect = pm.ZeroSumNormal(f"{prefix}_group_coef", sigma=0.8, dims="group")
    effect = pm.Deterministic(f"{prefix}_group_effect", effect, dims="group")
    return effect


def _build_batch_term(cov: EncodedCovariates, prefix: str, sigma: float = 0.5) -> Any:
    if not cov.has_batch:
        return 0.0
    sigma_batch = pm.HalfNormal(f"{prefix}_sigma_batch", sigma=sigma)
    z = pm.ZeroSumNormal(f"{prefix}_z_batch", sigma=1.0, dims="batch")
    effect = z * sigma_batch
    effect = pm.Deterministic(f"{prefix}_batch_effect", effect, dims="batch")
    return effect


def _build_phase_term(cov: EncodedCovariates, name: str, sigma: float) -> Any:
    if not cov.has_phase:
        return 0.0
    effect = pm.ZeroSumNormal(name, sigma=sigma, dims="phase")
    effect = pm.Deterministic(f"{name}_effect", effect, dims="phase")
    return effect


def _model_coords(cov: EncodedCovariates) -> Dict[str, np.ndarray]:
    return {
        "cell": np.arange(len(cov.group_idx)),
        "group": np.array(cov.group_labels, dtype=object),
        "batch": np.array(cov.batch_labels, dtype=object),
        "phase": np.array(cov.phase_labels, dtype=object),
        "allele": np.array(["ref", "alt", "others"], dtype=object),
    }


def scei_definition() -> str:
    return (
        "scEI_i = theta_i,alt / (theta_i,ref + theta_i,alt), where theta_i is the latent "
        "cell-specific composition under the DM hierarchy."
    )


def cei_definition() -> str:
    """Deprecated pre-0.4.3 API; scheduled for removal in 0.4.4."""
    warnings.warn("cei_definition is deprecated; use scei_definition (removal in 0.4.4)",
                  DeprecationWarning, stacklevel=2)
    return OutputNames("legacy").text(scei_definition())


def build_dirichlet_multinomial_model(
    df: pd.DataFrame,
    cov: EncodedCovariates,
    args: argparse.Namespace,
) -> pm.Model:
    counts = df[["ref", "alt", "others"]].to_numpy(dtype=np.int64)
    n_total = df["n_total"].to_numpy(dtype=np.int64)
    library_depth = df["library_depth"].to_numpy(dtype=float)
    mt_frac = df["mt_frac"].to_numpy(dtype=float)
    ribo_frac = df["ribo_frac"].to_numpy(dtype=float)

    coords = _model_coords(cov)
    with pm.Model(coords=coords) as model:
        g_idx = pm.Data("group_idx", cov.group_idx, dims="cell")
        b_idx = pm.Data("batch_idx", cov.batch_idx, dims="cell")
        p_idx = pm.Data("phase_idx", cov.phase_idx, dims="cell")
        n_obs = pm.Data("n_total", n_total, dims="cell")
        library_depth_data = pm.Data("library_depth", library_depth, dims="cell")
        mt_frac_data = pm.Data("mt_frac", mt_frac, dims="cell")
        ribo_frac_data = pm.Data("ribo_frac", ribo_frac, dims="cell")

        eta_edit: Any = pm.Normal(
            "eta_edit_intercept",
            mu=logit(args.prior_edit_mean),
            sigma=args.prior_edit_sd,
        )
        if cov.has_group:
            eta_edit = eta_edit + _build_group_term(cov, "edit")[g_idx]

        eta_other: Any = pm.Normal(
            "eta_other_intercept",
            mu=logit(args.prior_other_mean),
            sigma=args.prior_other_sd,
        )
        if cov.has_group:
            eta_other = eta_other + _build_group_term(cov, "other")[g_idx]
        if cov.has_phase:
            eta_other = eta_other + _build_phase_term(
                cov, "other_phase", sigma=args.eta_phase_prior_sd
            )[p_idx]
        if args.other_batch_random and cov.has_batch:
            eta_other = eta_other + _build_batch_term(
                cov, "other", sigma=args.other_batch_prior_sd
            )[b_idx]
        eta_other = eta_other + pm.Normal(
            "eta_other_mt",
            mu=args.eta_other_mt_prior_mean,
            sigma=args.eta_other_mt_prior_sd,
        ) * mt_frac_data
        eta_other = eta_other + pm.Normal(
            "eta_other_ribo",
            mu=args.eta_other_ribo_prior_mean,
            sigma=args.eta_other_ribo_prior_sd,
        ) * ribo_frac_data

        eta_edit_vec = pt.broadcast_to(eta_edit, (len(n_total),))
        eta_other_vec = pt.broadcast_to(eta_other, (len(n_total),))

        p_edit_obs = pm.math.sigmoid(eta_edit_vec)
        p_other = pm.math.sigmoid(eta_other_vec)
        p_alt = (1.0 - p_other) * p_edit_obs
        p_ref = (1.0 - p_other) * (1.0 - p_edit_obs)
        p_oth = p_other

        log_kappa: Any = pm.Normal(
            "kappa_log_intercept",
            mu=args.kappa_log_intercept_prior_mean,
            sigma=args.kappa_log_intercept_prior_sd,
        )
        log_kappa = log_kappa + pm.Normal(
            "kappa_log_library_depth_slope",
            mu=args.kappa_log_library_depth_slope_prior_mean,
            sigma=args.kappa_log_library_depth_slope_prior_sd,
        ) * library_depth_data

        concentration = pm.math.exp(log_kappa)
        concentration_vec = pt.broadcast_to(concentration, (len(n_total),))
        a = pm.math.concatenate(
            [p_ref[:, None], p_alt[:, None], p_oth[:, None]], axis=1
        )
        a = a * concentration_vec[:, None] + args.dm_alpha_offset

        pm.DirichletMultinomial(
            "counts_obs",
            n=n_obs,
            a=a,
            observed=counts,
            dims=("cell", "allele"),
        )

    return model


def fit_model(model: pm.Model, args: argparse.Namespace) -> az.InferenceData:
    compute_log_likelihood = not bool(getattr(args, "lite", False))
    if not getattr(args, "advi", False):
        if numpyro is None:
            raise ImportError(
                "NumPyro is required because this script uses `nuts_sampler='numpyro'` in fit_model()."
            )

        chain_method = (
            "vectorized"
            if getattr(args, "chain_method_vectorized", False)
            else "parallel"
        )

        with model:
            idata = pm.sample(
                draws=args.draws,
                tune=args.tune,
                chains=args.chains,
                cores=args.cores,
                target_accept=args.target_accept,
                random_seed=args.seed,
                return_inferencedata=True,
                idata_kwargs={"log_likelihood": compute_log_likelihood},
                nuts_sampler="numpyro",
                chain_method=chain_method,
                progressbar=True,
            )
        return idata

    with model:
        approx = pm.fit(
            n=args.advi_iterations,
            method="advi",
            random_seed=args.seed,
            progressbar=True,
        )
        idata = approx.sample(
            draws=args.draws,
            random_seed=args.seed,
            return_inferencedata=True,
        )
        if compute_log_likelihood:
            try:
                idata = pm.compute_log_likelihood(idata, model=model)
            except Exception:
                logging.warning("Unable to compute log_likelihood for ADVI output.")
    return idata


def run_prior_predictive(
    model: pm.Model,
    observed: pd.DataFrame,
    out_dir: Path,
    fig_format: str,
    seed: int,
    prior_samples: int, output_names: str = "scei",
) -> pd.DataFrame:
    names = OutputNames(output_names)
    with model:
        prior = pm.sample_prior_predictive(samples=prior_samples, random_seed=seed)

    da = prior.prior_predictive["counts_obs"]
    if {"cell", "allele"}.issubset(set(da.dims)):
        da = da.transpose("chain", "draw", "cell", "allele")
    rep = np.asarray(da).reshape(-1, da.shape[-2], da.shape[-1])
    rep_alt = rep[..., 1]
    rep_ref = rep[..., 0]
    rep_oth = rep[..., 2]
    rep_n = rep_alt + rep_ref

    obs_alt = observed["alt"].to_numpy(dtype=float)
    obs_ref = observed["ref"].to_numpy(dtype=float)
    obs_oth = observed["others"].to_numpy(dtype=float)
    obs_n = obs_alt + obs_ref
    obs_total = observed["n_total"].to_numpy(dtype=float)

    rep_ratio, rep_informative = _ratio_with_nan(rep_alt, rep_n)
    obs_ratio, obs_informative = _ratio_with_nan(obs_alt, obs_n)
    rep_ratio_flat = rep_ratio[np.isfinite(rep_ratio)]
    obs_ratio_finite = obs_ratio[np.isfinite(obs_ratio)]
    obs_p_other = obs_oth / np.maximum(obs_total, 1.0)
    rep_p_other = rep_oth / np.maximum(obs_total[None, :], 1.0)

    fig, ax = plt.subplots(figsize=(7, 4))
    if rep_ratio_flat.size > 0:
        ax.hist(
            rep_ratio_flat,
            bins=80,
            alpha=0.5,
            density=True,
            label="Prior predictive",
            color="#4C78A8",
        )
    if obs_ratio_finite.size > 0:
        ax.hist(
            obs_ratio_finite,
            bins=80,
            alpha=0.5,
            density=True,
            label="Observed",
            color="#F58518",
        )
    ax.set_xlabel(names.text("scEI = alt / (ref+alt)"))
    ax.set_ylabel("Density")
    ax.set_title("Prior Predictive Check (DM)")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"prior_predictive.{fig_format}"))
    plt.close(fig)

    row = {
                "obs_mean": _safe_nanmean_1d(obs_ratio),
                "prior_pred_mean": _safe_nanmean_1d(rep_ratio),
                "obs_q95": _safe_nanquantile_1d(obs_ratio, 0.95),
                "prior_pred_q95": _safe_nanquantile_1d(rep_ratio, 0.95),
                "prior_pred_q99": _safe_nanquantile_1d(rep_ratio, 0.99),
                "obs_zero_prop_cond_refalt_pos": float(
                    _conditional_zero_prop(obs_alt, obs_informative)
                ),
                "prior_pred_zero_prop_cond_refalt_pos": float(
                    _finite_mean(
                        np.asarray(
                            _conditional_zero_prop(rep_alt, rep_informative),
                            dtype=float,
                        )
                    )
                ),
                "obs_refalt_zero_prop": float(np.mean(~obs_informative)),
                "prior_pred_refalt_zero_prop": float(np.mean(~rep_informative)),
                "obs_mean_p_other": float(np.mean(obs_p_other)),
                "prior_pred_mean_p_other": float(np.mean(rep_p_other)),
                "obs_p_other_q95": float(np.quantile(obs_p_other, 0.95)),
                "prior_pred_p_other_q95": float(np.quantile(rep_p_other, 0.95)),
                "prior_pred_p_other_q99": float(np.quantile(rep_p_other, 0.99)),
    }
    try:
        prior_group = getattr(prior, "prior", None)
        if prior_group is not None and "kappa_log_intercept" in prior_group:
            kappa_log = np.asarray(prior_group["kappa_log_intercept"], dtype=float).ravel()
            if "kappa_log_library_depth_slope" in prior_group:
                slope = np.asarray(
                    prior_group["kappa_log_library_depth_slope"], dtype=float
                ).ravel()
                depth = observed["library_depth"].to_numpy(dtype=float)
                kappa_log = kappa_log[:, None] + slope[:, None] * depth[None, :]
                kappa_vals = np.exp(kappa_log).ravel()
            else:
                kappa_vals = np.exp(kappa_log)
            row["prior_kappa_median"] = float(np.median(kappa_vals))
            row["prior_kappa_q05"] = float(np.quantile(kappa_vals, 0.05))
            row["prior_kappa_q95"] = float(np.quantile(kappa_vals, 0.95))
    except Exception:
        logging.warning("Unable to summarize prior predictive kappa concentration.")
    summary = pd.DataFrame([row])
    names.table(summary).to_csv(names.path(out_dir / "prior_predictive_summary.csv"), index=False)
    return summary


def select_trace_vars(idata: az.InferenceData) -> List[str]:
    candidates = [
        "eta_edit_intercept",
        "eta_other_intercept",
        "eta_other_mt",
        "eta_other_ribo",
        "other_phase_effect",
        "kappa_log_intercept",
        "kappa_log_library_depth_slope",
        "other_sigma_batch",
        "edit_group_coef",
        "other_group_coef",
    ]
    vars_present = set(idata.posterior.data_vars)
    return [v for v in candidates if v in vars_present]


def _plot_trace_fallback(
    idata: az.InferenceData, var_names: Sequence[str], out_file: Path
) -> None:
    rows: List[Tuple[str, np.ndarray]] = []
    for v in var_names:
        if v not in idata.posterior:
            continue
        arr = np.asarray(idata.posterior[v])
        y = arr if arr.ndim == 2 else arr[..., 0]
        rows.append((v, y))
    if not rows:
        return

    n = len(rows)
    fig, axes = plt.subplots(n, 1, figsize=(10, 2.2 * n), squeeze=False)
    for i, (name, y) in enumerate(rows):
        ax = axes[i, 0]
        for c in range(y.shape[0]):
            ax.plot(
                y[c],
                alpha=0.7,
                linewidth=0.8,
                label=f"chain {c + 1}" if i == 0 else None,
            )
        ax.set_title(name)
        ax.set_xlabel("draw")
        ax.set_ylabel("value")
    if rows and rows[0][1].shape[0] > 1:
        axes[0, 0].legend(loc="upper right", ncol=min(4, rows[0][1].shape[0]))
    fig.tight_layout()
    fig.savefig(out_file)
    plt.close(fig)


def _sampling_diagnostics_table(idata: az.InferenceData) -> pd.DataFrame:
    rows: List[Dict[str, Any]] = []
    sample_stats = getattr(idata, "sample_stats", None)
    if sample_stats is not None:
        if "diverging" in sample_stats:
            diverging = np.asarray(sample_stats["diverging"], dtype=bool)
            n_div = int(np.sum(diverging))
            rows.append(
                {
                    "metric": "n_divergences",
                    "value": n_div,
                    "warning": "divergences_present" if n_div > 0 else "",
                }
            )
            rows.append(
                {
                    "metric": "frac_divergences",
                    "value": float(np.mean(diverging)),
                    "warning": "divergences_present" if n_div > 0 else "",
                }
            )
        if "tree_depth" in sample_stats:
            tree_depth = np.asarray(sample_stats["tree_depth"], dtype=float)
            rows.append(
                {
                    "metric": "tree_depth_mean",
                    "value": float(np.mean(tree_depth)),
                    "warning": "",
                }
            )
            rows.append(
                {
                    "metric": "tree_depth_max",
                    "value": float(np.max(tree_depth)),
                    "warning": "",
                }
            )
            rows.append(
                {
                    "metric": "n_tree_depth_ge_10",
                    "value": int(np.sum(tree_depth >= 10.0)),
                    "warning": "max_tree_depth_hits"
                    if np.any(tree_depth >= 10.0)
                    else "",
                }
            )
        if "acceptance_rate" in sample_stats:
            accept = np.asarray(sample_stats["acceptance_rate"], dtype=float)
            rows.append(
                {
                    "metric": "acceptance_rate_mean",
                    "value": float(np.mean(accept)),
                    "warning": "",
                }
            )

    try:
        bfmi = np.asarray(az.bfmi(idata), dtype=float)
        rows.append(
            {
                "metric": "bfmi_min",
                "value": float(np.min(bfmi)),
                "warning": "low_bfmi" if np.any(bfmi < 0.3) else "",
            }
        )
        rows.append(
            {"metric": "bfmi_mean", "value": float(np.mean(bfmi)), "warning": ""}
        )
    except Exception:
        pass

    return pd.DataFrame(rows)


def evaluate_convergence(
    idata: az.InferenceData, out_dir: Path, fig_format: str
) -> pd.DataFrame:
    summary = az.summary(idata, round_to=4)
    summary = summary.reset_index().rename(columns={"index": "parameter"})
    summary.to_csv(out_dir / "posterior_summary.csv", index=False)

    warnings_rows = []
    for _, row in summary.iterrows():
        param = row["parameter"]
        rhat = row.get("r_hat", np.nan)
        ess_bulk = row.get("ess_bulk", np.nan)
        ess_tail = row.get("ess_tail", np.nan)
        warn = []
        if pd.notna(rhat) and rhat > 1.01:
            warn.append("r_hat>1.01")
        if pd.notna(ess_bulk) and ess_bulk < 400:
            warn.append("ess_bulk<400")
        if pd.notna(ess_tail) and ess_tail < 200:
            warn.append("ess_tail<200")
        if warn:
            warnings_rows.append(
                {
                    "parameter": param,
                    "r_hat": rhat,
                    "ess_bulk": ess_bulk,
                    "ess_tail": ess_tail,
                    "warning": ";".join(warn),
                }
            )

    warning_df = pd.DataFrame(warnings_rows)
    warning_df.to_csv(out_dir / "convergence_warnings.csv", index=False)

    sampling_diag_df = _sampling_diagnostics_table(idata)
    sampling_diag_df.to_csv(out_dir / "sampling_diagnostics.csv", index=False)
    for _, row in sampling_diag_df.iterrows():
        if str(row.get("warning", "")):
            logging.warning(
                "Sampling diagnostic warning: %s=%s (%s)",
                row["metric"],
                row["value"],
                row["warning"],
            )

    trace_vars = select_trace_vars(idata)
    if trace_vars:
        try:
            az.plot_trace(idata, var_names=trace_vars, compact=True)
            plt.tight_layout()
            plt.savefig(out_dir / f"trace.{fig_format}")
            plt.close()
        except Exception as exc:  # pragma: no cover
            logging.warning(
                "az.plot_trace failed (%s). Falling back to line trace plots.", exc
            )
            _plot_trace_fallback(
                idata, trace_vars, out_dir / f"trace_fallback.{fig_format}"
            )

    if "r_hat" in summary.columns:
        fig, ax = plt.subplots(figsize=(6, 4))
        sns.histplot(summary["r_hat"].dropna(), bins=30, ax=ax, color="#4C78A8")
        ax.axvline(1.01, color="red", linestyle="--", linewidth=1.5)
        ax.set_title("R-hat Distribution")
        ax.set_xlabel("R-hat")
        fig.tight_layout()
        fig.savefig(out_dir / f"rhat_distribution.{fig_format}")
        plt.close(fig)

    return warning_df


def _ppc_pvalues(
    replicate_values: np.ndarray, observed_value: float | np.ndarray
) -> Tuple[float, float]:
    rep = np.asarray(replicate_values, dtype=float)
    obs = np.asarray(observed_value, dtype=float)
    if obs.ndim and obs.shape != rep.shape:
        raise ValueError("Paired PPC statistics must have matching shapes.")
    valid = np.isfinite(rep) & np.isfinite(obs)
    if not np.any(valid):
        return np.nan, np.nan
    p_upper = float(np.mean(rep >= obs, where=valid))
    p_lower = float(np.mean(rep <= obs, where=valid))
    return p_upper, min(1.0, 2.0 * min(p_upper, p_lower))


def _ratio_with_nan(
    numer: np.ndarray, denom: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    numer_arr = np.asarray(numer, dtype=float)
    denom_arr = np.asarray(denom, dtype=float)
    ratio = np.full(numer_arr.shape, np.nan, dtype=float)
    informative = np.isfinite(numer_arr) & np.isfinite(denom_arr) & (denom_arr > 0.0)
    ratio[informative] = numer_arr[informative] / denom_arr[informative]
    return ratio, informative


def _ratio_nonfinite_components(
    numer: np.ndarray, denom: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    numer_arr = np.asarray(numer, dtype=float)
    denom_arr = np.asarray(denom, dtype=float)
    numer_nonfinite = ~np.isfinite(numer_arr)
    denom_nonfinite = ~np.isfinite(denom_arr)
    denom_nonpositive = np.isfinite(denom_arr) & (denom_arr <= 0.0)
    informative = np.isfinite(numer_arr) & np.isfinite(denom_arr) & (denom_arr > 0.0)
    return numer_nonfinite, denom_nonfinite, denom_nonpositive, informative


def _safe_nanmean_1d(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan
    return float(np.mean(arr))


def _safe_nanvar_1d(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan
    return float(np.var(arr))


def _safe_nanquantile_1d(values: np.ndarray, q: float) -> float:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan
    return float(np.quantile(arr, q))


def _nanreduce_2d_axis(
    values: np.ndarray,
    *,
    axis: int,
    reducer: Callable[..., float],
    reducer_args: Tuple[Any, ...] = (),
) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    if arr.ndim != 2:
        raise ValueError("_nanreduce_2d_axis expects a 2D array.")
    if axis == 1:
        out = np.full(arr.shape[0], np.nan, dtype=float)
        for i in range(arr.shape[0]):
            out[i] = reducer(arr[i], *reducer_args)
        return out
    if axis == 0:
        out = np.full(arr.shape[1], np.nan, dtype=float)
        for j in range(arr.shape[1]):
            out[j] = reducer(arr[:, j], *reducer_args)
        return out
    raise ValueError("_nanreduce_2d_axis axis must be 0 or 1.")


def _rowwise_nanmean(values: np.ndarray) -> np.ndarray:
    return _finite_mean_axis(values, axis=1)


def _rowwise_nanvar(values: np.ndarray) -> np.ndarray:
    return _finite_reduce_axis(values, axis=1, variance=True)


_STAT_BLOCK_ELEMENTS = 262_144


def _finite_mean_axis(values: np.ndarray, *, axis: int) -> np.ndarray:
    return _finite_reduce_axis(values, axis=axis, variance=False)


def _finite_reduce_axis(values: np.ndarray, *, axis: int, variance: bool) -> np.ndarray:
    """Batch compact rows without changing the scalar reduction order.

    Masked sums and zero padding are not interchangeable with compacting finite
    values: even a one-ULP change can reverse an exact PPC comparison.
    """
    arr = np.asarray(values, dtype=float)
    if arr.ndim != 2:
        raise ValueError("_nanreduce_2d_axis expects a 2D array.")
    if axis not in (0, 1):
        raise ValueError("_nanreduce_2d_axis axis must be 0 or 1.")
    rows = arr if axis == 1 else arr.T
    scalar = _safe_nanvar_1d if variance else _safe_nanmean_1d
    reducer = np.var if variance else np.mean
    out = np.full(rows.shape[0], np.nan, dtype=float)
    block = max(1, _STAT_BLOCK_ELEMENTS // max(rows.shape[1], 1))
    for start in range(0, len(out), block):
        part = rows[start:start + block]
        if len(part) < 64:
            out[start:start + len(part)] = [scalar(row) for row in part]
            continue
        finite = np.isfinite(part)
        counts = finite.sum(axis=1)
        for count in np.unique(counts):
            if count == 0:
                continue
            indices = np.flatnonzero(counts == count)
            if len(indices) < 4:
                out[start + indices] = [scalar(part[i]) for i in indices]
            else:
                packed = part[indices][finite[indices]].reshape(len(indices), count)
                out[start + indices] = reducer(packed, axis=1)
    return out


def _rowwise_nanquantile(values: np.ndarray, q: float) -> np.ndarray:
    return _nanreduce_2d_axis(
        values, axis=1, reducer=_safe_nanquantile_1d, reducer_args=(q,)
    )


def _rowwise_nanquantiles(values: np.ndarray, quantiles: Tuple[float, ...]) -> np.ndarray:
    """Compute multiple finite-only quantiles with one partition per row."""
    arr = np.asarray(values, dtype=float)
    if arr.ndim != 2:
        raise ValueError("_nanreduce_2d_axis expects a 2D array.")
    out = np.full((arr.shape[0], len(quantiles)), np.nan, dtype=float)
    for i, row in enumerate(arr):
        finite = row[np.isfinite(row)]
        if finite.size:
            out[i] = np.quantile(finite, quantiles, method="linear")
    return out


def _rowwise_masked_nanmean(values: np.ndarray, col_mask: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    mask = np.asarray(col_mask, dtype=bool)
    out = np.full(arr.shape[0], np.nan, dtype=float)
    if mask.size != arr.shape[1] or not np.any(mask):
        return out
    return _rowwise_nanmean(arr[:, mask])


def _colwise_nanmean(values: np.ndarray) -> np.ndarray:
    return _finite_mean_axis(values, axis=0)


def _conditional_zero_prop(
    alt: np.ndarray, informative: np.ndarray
) -> np.ndarray | float:
    alt_arr = np.asarray(alt, dtype=float)
    info = np.asarray(informative, dtype=bool)
    if alt_arr.shape != info.shape:
        raise ValueError("Shape mismatch in _conditional_zero_prop.")

    if alt_arr.ndim == 1:
        n_info = int(np.sum(info))
        if n_info <= 0:
            return np.nan
        return float(np.mean(alt_arr[info] == 0.0))

    if alt_arr.ndim == 2:
        info_count = np.sum(info, axis=1)
        zero_count = np.sum((alt_arr == 0.0) & info, axis=1)
        out = np.full(alt_arr.shape[0], np.nan, dtype=float)
        valid = info_count > 0
        out[valid] = zero_count[valid] / info_count[valid]
        return out

    raise ValueError("_conditional_zero_prop supports only 1D or 2D arrays.")


def _ks_2samp_finite(x: np.ndarray, y: np.ndarray) -> float:
    xx = np.asarray(x, dtype=float)
    yy = np.asarray(y, dtype=float)
    xx = xx[np.isfinite(xx)]
    yy = yy[np.isfinite(yy)]
    if xx.size == 0 or yy.size == 0:
        return np.nan
    return float(stats.ks_2samp(xx, yy).statistic)


def _finite_mean(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan
    return float(np.mean(arr))


def _finite_sd(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan
    return float(np.std(arr))


def _safe_correlation(x: np.ndarray, y: np.ndarray, method: str = "spearman") -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if np.sum(mask) < 3:
        return np.nan
    x = x[mask]
    y = y[mask]
    if method == "spearman":
        x = stats.rankdata(x)
        y = stats.rankdata(y)
    elif method != "pearson":
        raise ValueError(f"Unsupported correlation method: {method}")
    x = x - np.mean(x)
    y = y - np.mean(y)
    denom = np.sqrt(np.sum(x**2) * np.sum(y**2))
    if denom <= 0:
        return np.nan
    return float(np.sum(x * y) / denom)


def _rowwise_correlation(
    x: np.ndarray, y: np.ndarray, method: str = "spearman"
) -> np.ndarray:
    # Keep the legacy fallback for non-matrix/ragged inputs and zip's handling
    # of unequal row counts. The usual PPC path has equal, rectangular arrays.
    try:
        xx, yy = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    except ValueError:
        return np.array([_safe_correlation(a, b, method) for a, b in zip(x, y)], dtype=float)
    if xx.ndim != 2 or yy.ndim != 2 or xx.shape != yy.shape:
        return np.array([_safe_correlation(a, b, method) for a, b in zip(x, y)], dtype=float)
    block = max(1, _STAT_BLOCK_ELEMENTS // max(xx.shape[1], 1))
    out = np.full(xx.shape[0], np.nan)
    for start in range(0, len(out), block):
        x_part, y_part = xx[start:start + block], yy[start:start + block]
        if len(x_part) < 64:
            out[start:start + len(x_part)] = [
                _safe_correlation(a, b, method) for a, b in zip(x_part, y_part)
            ]
            continue
        valid = np.isfinite(x_part) & np.isfinite(y_part)
        counts = valid.sum(axis=1)
        # Preserve the scalar rule: invalid methods only raise for >=3 pairs.
        if np.any(counts >= 3) and method not in ("pearson", "spearman"):
            raise ValueError(f"Unsupported correlation method: {method}")
        for count in np.unique(counts):
            if count < 3:
                continue
            indices = np.flatnonzero(counts == count)
            if len(indices) < 4:
                out[start + indices] = [
                    _safe_correlation(x_part[i], y_part[i], method) for i in indices
                ]
                continue
            mask = valid[indices]
            x_compact = x_part[indices][mask].reshape(len(indices), count)
            y_compact = y_part[indices][mask].reshape(len(indices), count)
            if method == "spearman":
                x_compact = stats.rankdata(x_compact, axis=1)
                y_compact = stats.rankdata(y_compact, axis=1)
            x_compact = x_compact - np.mean(x_compact, axis=1, keepdims=True)
            y_compact = y_compact - np.mean(y_compact, axis=1, keepdims=True)
            denom = np.sqrt(np.sum(x_compact**2, axis=1) * np.sum(y_compact**2, axis=1))
            values = np.full(len(indices), np.nan)
            np.divide(np.sum(x_compact * y_compact, axis=1), denom,
                      out=values, where=denom > 0)
            out[start + indices] = values
    return out


def _flatten_ess_values(ess_obj: Any) -> np.ndarray:
    if isinstance(ess_obj, xr.Dataset):
        arr = np.asarray(ess_obj.to_array(), dtype=float).ravel()
    else:
        arr = np.asarray(ess_obj, dtype=float).ravel()
    arr = arr[np.isfinite(arr)]
    return arr


def _compute_psis_reff(
    idata: az.InferenceData, target_log_likelihood: Optional[Any] = None
) -> float:
    def _reff_from_chain_draw_loglik(loglik: Any) -> Optional[float]:
        try:
            if isinstance(loglik, xr.DataArray):
                ll = loglik
                if "chain" not in ll.dims or "draw" not in ll.dims:
                    return None
                n_chains = int(ll.sizes.get("chain", 1))
                n_draws = int(ll.sizes.get("draw", 1))
            else:
                arr = np.asarray(loglik, dtype=float)
                if arr.ndim != 3:
                    return None
                n_chains, n_draws = int(arr.shape[0]), int(arr.shape[1])
                ll = xr.DataArray(arr, dims=("chain", "draw", "obs"))
            n_samples = n_chains * n_draws
            if n_chains <= 1 or n_samples <= 0:
                return 1.0
            ess_ll = az.ess(ll, method="mean")
            vals = _flatten_ess_values(ess_ll)
            if vals.size == 0:
                return None
            reff = math.fsum(vals) / (vals.size * n_samples)
            if not np.isfinite(reff):
                return None
            return float(np.clip(reff, 1e-6, 1.0))
        except Exception:
            return None

    if target_log_likelihood is not None:
        target_reff = _reff_from_chain_draw_loglik(target_log_likelihood)
        if target_reff is not None:
            return target_reff

    try:
        if hasattr(idata, "log_likelihood") and "counts_obs" in idata.log_likelihood:
            counts_reff = _reff_from_chain_draw_loglik(
                idata.log_likelihood["counts_obs"]
            )
            if counts_reff is not None:
                return counts_reff

        posterior = az.convert_to_dataset(idata, group="posterior")
        n_chains = int(posterior.sizes.get("chain", 1))
        n_draws = int(posterior.sizes.get("draw", 1))
        n_samples = n_chains * n_draws
        if n_chains <= 1 or n_samples <= 0:
            return 1.0
        ess_p = az.ess(posterior, method="mean")
        vals = _flatten_ess_values(ess_p)
        if vals.size == 0:
            return 1.0
        ess_mean = math.fsum(vals) / vals.size
        reff = ess_mean / n_samples
        if not np.isfinite(reff):
            return 1.0
        return float(np.clip(reff, 1e-6, 1.0))
    except Exception:
        return 1.0


def _make_quantile_strata(
    values: np.ndarray, q: int, prefix: str
) -> Optional[pd.Series]:
    series = pd.Series(np.asarray(values, dtype=float))
    finite = series[np.isfinite(series)]
    if finite.nunique() < 2:
        return None
    q_eff = int(min(max(2, q), finite.nunique()))
    try:
        bins = pd.qcut(finite, q=q_eff, duplicates="drop")
    except ValueError:
        return None
    if getattr(bins, "cat", None) is None or len(bins.cat.categories) < 2:
        return None
    out = pd.Series("missing", index=series.index, dtype=object)
    labels = [
        f"{prefix}_{i + 1}:{interval}" for i, interval in enumerate(bins.cat.categories)
    ]
    codes = bins.cat.codes.to_numpy()
    mask = codes >= 0
    out.loc[finite.index[mask]] = np.asarray(labels, dtype=object)[codes[mask]]
    return out


def _loo_pit_distribution_metrics(values: np.ndarray) -> Dict[str, float]:
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return {
            "mean": np.nan,
            "var": np.nan,
            "ks_stat": np.nan,
            "ks_pvalue": np.nan,
            "boundary_mass": np.nan,
            "boundary_excess": np.nan,
            "center_mass": np.nan,
            "center_excess": np.nan,
            "max_abs_delta_ecdf": np.nan,
            "mean_abs_delta_ecdf": np.nan,
        }
    vals = np.sort(vals)
    n = vals.size
    ecdf = np.arange(1, n + 1, dtype=float) / n
    delta = ecdf - vals
    ks_uniform = stats.kstest(vals, "uniform")
    boundary_mass = float(np.mean((vals <= 0.1) | (vals >= 0.9)))
    center_mass = float(np.mean((vals >= 0.2) & (vals <= 0.8)))
    return {
        "mean": float(np.mean(vals)),
        "var": float(np.var(vals)),
        "ks_stat": float(ks_uniform.statistic),
        "ks_pvalue": float(ks_uniform.pvalue),
        "boundary_mass": boundary_mass,
        "boundary_excess": boundary_mass - 0.2,
        "center_mass": center_mass,
        "center_excess": center_mass - 0.6,
        "max_abs_delta_ecdf": float(np.max(np.abs(delta))),
        "mean_abs_delta_ecdf": float(np.mean(np.abs(delta))),
    }


def _loo_pit_summary_row(
    values: np.ndarray,
    pareto_k: np.ndarray,
    diagnostic: str,
    estimand: str,
    conditioning: str,
    scope: str,
    level: str,
    *,
    reff: float = np.nan,
    loo_elpd: float = np.nan,
    loo_p_loo: float = np.nan,
    good_k_threshold: float = np.nan,
) -> Dict[str, float | str | int]:
    metrics = _loo_pit_distribution_metrics(values)
    k = np.asarray(pareto_k, dtype=float)
    k = k[np.isfinite(k)]
    n_points = int(np.sum(np.isfinite(np.asarray(values, dtype=float))))
    row: Dict[str, float | str | int] = {
        "diagnostic": diagnostic,
        "estimand": estimand,
        "conditioning": conditioning,
        "scope": scope,
        "level": level,
        "n_points": n_points,
        "reff": float(reff),
        "loo_elpd": float(loo_elpd),
        "loo_p_loo": float(loo_p_loo),
        "good_k_threshold": float(good_k_threshold),
        **metrics,
        "pareto_k_mean": float(np.mean(k)) if k.size else np.nan,
        "pareto_k_max": float(np.max(k)) if k.size else np.nan,
        "n_pareto_k_gt_0p5": int(np.sum(k > 0.5)),
        "n_pareto_k_gt_0p7": int(np.sum(k > 0.7)),
        "n_pareto_k_gt_1p0": int(np.sum(k > 1.0)),
    }
    row["frac_pareto_k_gt_0p7"] = (
        float(row["n_pareto_k_gt_0p7"]) / n_points if n_points > 0 else np.nan
    )
    return row


def _plot_loo_pit_overall(
    pointwise_df: pd.DataFrame, title: str, out_path: Path
) -> None:
    vals = pointwise_df["loo_pit"].to_numpy(dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return

    vals = np.sort(vals)
    n = vals.size
    ecdf = np.arange(1, n + 1, dtype=float) / n
    delta = ecdf - vals
    qq_x = (np.arange(1, n + 1, dtype=float) - 0.5) / n
    qq_y = vals
    k = pointwise_df["pareto_k"].to_numpy(dtype=float)
    n_k07 = int(np.sum(np.isfinite(k) & (k > 0.7)))
    n_k10 = int(np.sum(np.isfinite(k) & (k > 1.0)))

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0))
    ax = axes[0, 0]
    ax.hist(vals, bins=20, density=True, alpha=0.7, color="#4C78A8")
    ax.hlines(1.0, xmin=0.0, xmax=1.0, color="#E45756", linestyle="--", linewidth=1.2)
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("LOO-PIT")
    ax.set_ylabel("Density")
    ax.set_title("Histogram")

    ax = axes[0, 1]
    ax.plot(vals, ecdf, color="#1F77B4", linewidth=1.6)
    ax.plot([0.0, 1.0], [0.0, 1.0], color="#E45756", linestyle="--", linewidth=1.2)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel("LOO-PIT")
    ax.set_ylabel("ECDF")
    ax.set_title("ECDF vs Uniform")

    ax = axes[1, 0]
    ax.plot(vals, delta, color="#72B7B2", linewidth=1.6)
    ax.axhline(0.0, color="black", linewidth=1.0)
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("LOO-PIT")
    ax.set_ylabel("ECDF(u) - u")
    ax.set_title("Delta-ECDF")

    ax = axes[1, 1]
    ax.scatter(qq_x, qq_y, s=12, alpha=0.55, color="#F58518")
    ax.plot([0.0, 1.0], [0.0, 1.0], color="#E45756", linestyle="--", linewidth=1.2)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel("Uniform quantiles")
    ax.set_ylabel("Observed LOO-PIT quantiles")
    ax.set_title("Uniform QQ")

    fig.suptitle(
        f"LOO-PIT: {title} (n={n}, Pareto-k>0.7: {n_k07}, Pareto-k>1: {n_k10})",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))
    fig.savefig(out_path)
    plt.close(fig)


def _plot_loo_pit_stratified(
    pointwise_df: pd.DataFrame,
    column: str,
    title: str,
    out_path: Path,
) -> None:
    if column not in pointwise_df.columns:
        return
    dat = pointwise_df.loc[
        pointwise_df["loo_pit"].notna() & pointwise_df[column].notna(),
        [column, "loo_pit", "pareto_k"],
    ].copy()
    if dat.empty or dat[column].nunique() <= 1:
        return

    counts = dat[column].value_counts().sort_values(ascending=False)
    levels = counts.index.tolist()[: min(8, len(counts))]
    dat = dat.loc[dat[column].isin(levels)].copy()
    if dat[column].nunique() <= 1:
        return

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    palette = sns.color_palette("tab10", n_colors=dat[column].nunique())
    for color, level in zip(palette, levels):
        sub = dat.loc[dat[column] == level]
        vals = np.sort(sub["loo_pit"].to_numpy(dtype=float))
        if vals.size < 8:
            continue
        n = vals.size
        ecdf = np.arange(1, n + 1, dtype=float) / n
        delta = ecdf - vals
        k_bad = int(np.sum(sub["pareto_k"].to_numpy(dtype=float) > 0.7))
        label = f"{level} (n={n}, k>0.7={k_bad})"
        axes[0].plot(vals, ecdf, linewidth=1.5, color=color, label=label)
        axes[1].plot(vals, delta, linewidth=1.5, color=color, label=label)

    axes[0].plot([0.0, 1.0], [0.0, 1.0], color="black", linestyle="--", linewidth=1.0)
    axes[0].set_xlim(0.0, 1.0)
    axes[0].set_ylim(0.0, 1.0)
    axes[0].set_xlabel("LOO-PIT")
    axes[0].set_ylabel("ECDF")
    axes[0].set_title(f"{title}: ECDF")

    axes[1].axhline(0.0, color="black", linewidth=1.0)
    axes[1].set_xlim(0.0, 1.0)
    axes[1].set_xlabel("LOO-PIT")
    axes[1].set_ylabel("ECDF(u) - u")
    axes[1].set_title(f"{title}: Delta-ECDF")

    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        axes[1].legend(handles, labels, loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_pareto_k_vs_depth(
    pointwise_df: pd.DataFrame,
    depth_column: str,
    depth_label: str,
    title: str,
    out_path: Path,
) -> None:
    dat = pointwise_df.loc[pointwise_df["pareto_k"].notna()].copy()
    if dat.empty or depth_column not in dat.columns:
        return
    depth_vals = dat[depth_column].to_numpy(dtype=float)
    pareto_k_vals = dat["pareto_k"].to_numpy(dtype=float)
    others_vals = dat["others_ratio"].to_numpy(dtype=float)
    finite = (
        np.isfinite(depth_vals) & np.isfinite(pareto_k_vals) & np.isfinite(others_vals)
    )
    if not np.any(finite):
        return
    depth_vals = depth_vals[finite]
    pareto_k_vals = pareto_k_vals[finite]
    others_vals = others_vals[finite]
    if float(np.min(depth_vals)) >= 0.0:
        x_vals = np.log10(depth_vals + 1.0)
        x_label = f"log10({depth_label} + 1)"
    else:
        x_vals = depth_vals
        x_label = f"{depth_label} (native scale)"
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    scatter = ax.scatter(
        x_vals,
        pareto_k_vals,
        c=others_vals,
        cmap="viridis",
        s=16,
        alpha=0.55,
    )
    ax.axhline(0.5, color="#54A24B", linestyle="--", linewidth=1.0)
    ax.axhline(0.7, color="#E45756", linestyle="--", linewidth=1.0)
    ax.axhline(1.0, color="#B279A2", linestyle="--", linewidth=1.0)
    ax.set_xlabel(x_label)
    ax.set_ylabel("Pareto-k")
    ax.set_title(f"Pareto-k vs {depth_label.title()} ({title}; color = others ratio)")
    cbar = fig.colorbar(scatter, ax=ax)
    cbar.set_label("others / total")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _discrete_loo_pit(
    observed: np.ndarray, replicated: np.ndarray, log_weights: np.ndarray,
    cell_ids: pd.Series, diagnostic_name: str, seed: int,
) -> np.ndarray:
    if (observed.shape != (len(cell_ids),) or replicated.ndim != 2
            or replicated.shape[1] != len(cell_ids) or log_weights.shape != replicated.T.shape):
        raise ValueError("LOO-PIT counts, weights and cells must align.")
    uniforms = np.empty(len(cell_ids))
    for i, cell_id in enumerate(cell_ids):
        key = f"{seed}\0{diagnostic_name}\0{cell_id}".encode("utf-8")
        bits = hashlib.blake2b(key, digest_size=6).digest()
        uniforms[i] = (int.from_bytes(bits, "big") + 0.5) / 2**48
    pit = np.full(len(cell_ids), np.nan)
    cell_block = max(1, _STAT_BLOCK_ELEMENTS // max(1, len(replicated)))
    for start in range(0, len(cell_ids), cell_block):
        block = slice(start, start + cell_block)
        obs = observed[block, None]
        rep = np.ascontiguousarray(replicated[:, block].T)
        weights = np.exp(log_weights[block], order="C")
        total = weights.sum(axis=1)
        below = weights.sum(axis=1, where=rep < obs)
        tied = weights.sum(axis=1, where=rep == obs)
        valid = np.isfinite(observed[block]) & np.isfinite(rep).all(axis=1)
        valid &= np.isfinite(total) & (total > 0)
        np.divide(below + uniforms[block] * tied, total, out=pit[block], where=valid)
    return np.clip(pit, 0.0, 1.0)


def compute_loo_pit_diagnostics(
    idata: az.InferenceData,
    df: pd.DataFrame,
    observed_alt: np.ndarray,
    rep_alt: np.ndarray,
    ll_alt: np.ndarray,
    out_dir: Path,
    fig_format: str,
    diagnostic_name: str,
    diagnostic_title: str,
    conditioning_label: str,
    depth_for_strata: np.ndarray,
    depth_label: str,
    write_primary_alias: bool = False,
    write_pointwise: bool = True,
    write_summary_files: bool = True,
    write_stratified_summary: Optional[bool] = None,
    make_plots: bool = True,
    make_stratified_plots: Optional[bool] = None,
    target_log_likelihood_for_reff: Optional[np.ndarray] = None,
    seed: int = 2026,
) -> Optional[LooPitDiagnostics]:
    if ll_alt.ndim != 2 or ll_alt.shape != rep_alt.shape:
        return None
    if write_stratified_summary is None:
        write_stratified_summary = write_summary_files
    if make_stratified_plots is None:
        make_stratified_plots = make_plots

    obs_alt = np.asarray(observed_alt)
    depth_vals = np.asarray(depth_for_strata, dtype=float)
    if depth_vals.ndim != 1 or depth_vals.shape[0] != obs_alt.shape[0]:
        return None

    reff = _compute_psis_reff(idata, target_log_likelihood_for_reff)
    reff_source = (
        "chain_aware_target_loglik"
        if target_log_likelihood_for_reff is not None
        else "chain_aware_idata"
    )
    log_weights, pareto_k = az.psislw(-ll_alt.T, reff=reff)
    loo_pit_vals = _discrete_loo_pit(
        obs_alt, np.asarray(rep_alt), np.asarray(log_weights, dtype=float),
        df["cell_id"], diagnostic_name, seed,
    )

    n_total = df["n_total"].to_numpy(dtype=float)
    n_refalt = df["n_refalt"].to_numpy(dtype=float)
    others = df["others"].to_numpy(dtype=float)
    pointwise_df = pd.DataFrame(
        {
            "diagnostic": diagnostic_name,
            "estimand": diagnostic_title,
            "conditioning": conditioning_label,
            "cell_id": df["cell_id"].to_numpy(),
            "group": df["_group"].to_numpy(),
            "batch": df["_batch"].to_numpy(),
            "phase": df["_phase"].to_numpy(),
            "n_total": n_total,
            "n_refalt": n_refalt,
            "conditioning_depth": depth_vals,
            "others": others,
            "others_ratio": others / np.maximum(n_total, 1.0),
            "loo_pit": loo_pit_vals,
            "pareto_k": np.asarray(pareto_k, dtype=float),
        }
    )
    pareto_k_vals = pointwise_df["pareto_k"].to_numpy(dtype=float)
    pointwise_df["pareto_k_band"] = np.select(
        [
            ~np.isfinite(pareto_k_vals),
            pareto_k_vals <= 0.5,
            pareto_k_vals <= 0.7,
            pareto_k_vals <= 1.0,
        ],
        ["missing", "<=0.5", "0.5-0.7", "0.7-1.0"],
        default=">1.0",
    )

    depth_bin = _make_quantile_strata(depth_vals, q=5, prefix="depth")
    if depth_bin is not None:
        pointwise_df["depth_bin"] = depth_bin.to_numpy(dtype=object)
    others_bin = _make_quantile_strata(
        pointwise_df["others_ratio"].to_numpy(dtype=float), q=5, prefix="others"
    )
    if others_bin is not None:
        pointwise_df["others_ratio_bin"] = others_bin.to_numpy(dtype=object)

    overall_row = _loo_pit_summary_row(
        pointwise_df["loo_pit"].to_numpy(dtype=float),
        pointwise_df["pareto_k"].to_numpy(dtype=float),
        diagnostic=diagnostic_name,
        estimand=diagnostic_title,
        conditioning=conditioning_label,
        scope="overall",
        level="overall",
        reff=reff,
    )
    overall_row["reff_source"] = reff_source
    summary_df = pd.DataFrame([overall_row])

    strat_rows = []
    for stratifier in [
        "depth_bin",
        "others_ratio_bin",
        "group",
        "batch",
        "phase",
        "pareto_k_band",
    ]:
        if stratifier not in pointwise_df.columns:
            continue
        levels = pd.Series(pointwise_df[stratifier]).dropna().unique().tolist()
        if len(levels) <= 1:
            continue
        for level in levels:
            sub = pointwise_df.loc[pointwise_df[stratifier] == level]
            if sub["loo_pit"].notna().sum() < 8:
                continue
            row = _loo_pit_summary_row(
                sub["loo_pit"].to_numpy(dtype=float),
                sub["pareto_k"].to_numpy(dtype=float),
                diagnostic=diagnostic_name,
                estimand=diagnostic_title,
                conditioning=conditioning_label,
                scope=stratifier,
                level=str(level),
            )
            row["reff_source"] = reff_source
            strat_rows.append(row)
    stratified_summary_df = pd.DataFrame(strat_rows)

    if write_pointwise:
        pointwise_df.to_csv(out_dir / f"{diagnostic_name}_pointwise.csv", index=False)
    if write_summary_files:
        summary_df.to_csv(out_dir / f"{diagnostic_name}_summary.csv", index=False)
    if write_stratified_summary and not stratified_summary_df.empty:
        stratified_summary_df.to_csv(
            out_dir / f"{diagnostic_name}_stratified_summary.csv", index=False
        )

    if make_plots:
        _plot_loo_pit_overall(
            pointwise_df,
            diagnostic_title,
            out_dir / f"{diagnostic_name}_overview.{fig_format}",
        )
    if make_stratified_plots:
        _plot_pareto_k_vs_depth(
            pointwise_df,
            depth_column="conditioning_depth",
            depth_label=depth_label,
            title=diagnostic_title,
            out_path=out_dir / f"{diagnostic_name}_pareto_k_vs_depth.{fig_format}",
        )
        for column, title, stem in [
            (
                "depth_bin",
                f"{depth_label.title()} strata",
                f"{diagnostic_name}_stratified_depth",
            ),
            (
                "others_ratio_bin",
                f"{diagnostic_title}: others-ratio strata",
                f"{diagnostic_name}_stratified_others",
            ),
            (
                "group",
                f"{diagnostic_title}: group strata",
                f"{diagnostic_name}_stratified_group",
            ),
            (
                "batch",
                f"{diagnostic_title}: batch strata",
                f"{diagnostic_name}_stratified_batch",
            ),
            (
                "phase",
                f"{diagnostic_title}: phase strata",
                f"{diagnostic_name}_stratified_phase",
            ),
            (
                "pareto_k_band",
                f"{diagnostic_title}: Pareto-k strata",
                f"{diagnostic_name}_stratified_pareto_k",
            ),
        ]:
            _plot_loo_pit_stratified(
                pointwise_df, column, title, out_dir / f"{stem}.{fig_format}"
            )

    if write_primary_alias:
        if write_pointwise:
            pointwise_df.to_csv(out_dir / "loo_pit_pointwise.csv", index=False)
        if write_summary_files:
            summary_df.to_csv(out_dir / "loo_pit_summary.csv", index=False)
        if write_stratified_summary and not stratified_summary_df.empty:
            stratified_summary_df.to_csv(
                out_dir / "loo_pit_stratified_summary.csv", index=False
            )
        if make_plots:
            _plot_loo_pit_overall(
                pointwise_df,
                diagnostic_title,
                out_dir / f"loo_pit_overview.{fig_format}",
            )
        if make_stratified_plots:
            _plot_pareto_k_vs_depth(
                pointwise_df,
                depth_column="conditioning_depth",
                depth_label=depth_label,
                title=diagnostic_title,
                out_path=out_dir / f"pareto_k_vs_depth.{fig_format}",
            )
            for column, title, stem in [
                (
                    "depth_bin",
                    f"{depth_label.title()} strata",
                    "loo_pit_stratified_depth",
                ),
                (
                    "others_ratio_bin",
                    f"{diagnostic_title}: others-ratio strata",
                    "loo_pit_stratified_others",
                ),
                (
                    "group",
                    f"{diagnostic_title}: group strata",
                    "loo_pit_stratified_group",
                ),
                (
                    "batch",
                    f"{diagnostic_title}: batch strata",
                    "loo_pit_stratified_batch",
                ),
                (
                    "phase",
                    f"{diagnostic_title}: phase strata",
                    "loo_pit_stratified_phase",
                ),
                (
                    "pareto_k_band",
                    f"{diagnostic_title}: Pareto-k strata",
                    "loo_pit_stratified_pareto_k",
                ),
            ]:
                _plot_loo_pit_stratified(
                    pointwise_df, column, title, out_dir / f"{stem}.{fig_format}"
                )

    return LooPitDiagnostics(
        name=diagnostic_name,
        pointwise_df=pointwise_df,
        summary_df=summary_df,
        stratified_summary_df=stratified_summary_df,
    )


def _dm_logpmf_counts(counts: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    n = counts.sum(axis=-1)
    a0 = alpha.sum(axis=-1)
    term = gammaln(n + 1.0) + gammaln(a0) - gammaln(n + a0)
    term += np.sum(
        gammaln(counts + alpha) - gammaln(alpha) - gammaln(counts + 1.0), axis=-1
    )
    return term


def _betabinom_logpmf_success(
    success_count: np.ndarray,
    n_trials: np.ndarray,
    alpha_success: np.ndarray,
    alpha_failure: np.ndarray,
) -> np.ndarray:
    success_arr = np.asarray(success_count, dtype=float)
    n_arr = np.asarray(n_trials, dtype=float)
    a_success = np.asarray(alpha_success, dtype=float)
    a_failure = np.asarray(alpha_failure, dtype=float)
    log_choose = (
        gammaln(n_arr + 1.0)
        - gammaln(success_arr + 1.0)
        - gammaln(n_arr - success_arr + 1.0)
    )
    log_beta_num = (
        gammaln(success_arr + a_success)
        + gammaln(n_arr - success_arr + a_failure)
        - gammaln(n_arr + a_success + a_failure)
    )
    log_beta_den = (
        gammaln(a_success) + gammaln(a_failure) - gammaln(a_success + a_failure)
    )
    return log_choose + log_beta_num - log_beta_den


def _sample_betabinom_success(
    n_trials: np.ndarray,
    alpha_success: np.ndarray,
    alpha_failure: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    n_arr = np.asarray(n_trials, dtype=np.int64)
    a_success = np.asarray(alpha_success, dtype=float)
    a_failure = np.asarray(alpha_failure, dtype=float)
    if a_success.shape != a_failure.shape:
        raise ValueError("Beta-Binomial alpha arrays must have matching shapes.")
    if a_success.ndim != 2 or a_success.shape[1] != n_arr.shape[0]:
        raise ValueError(
            "Beta-Binomial shapes must be (n_draws, n_cells) and align with n_trials."
        )
    p = rng.beta(a_success, a_failure)
    n_broadcast = np.broadcast_to(n_arr[None, :], p.shape)
    return rng.binomial(n=n_broadcast, p=np.clip(p, 0.0, 1.0)).astype(float)


def _append_loo_pit_calibration_rows(
    rows: List[Dict[str, Any]], diag: Optional[LooPitDiagnostics]
) -> None:
    if diag is None or diag.summary_df.empty:
        return
    loo_row = diag.summary_df.iloc[0]
    prefix = str(loo_row.get("diagnostic", diag.name))
    rows.append(
        {
            "diagnostic": prefix,
            "metric": "ks_uniform",
            "value": float(loo_row["ks_stat"]),
            "reference": "uniform(0,1)",
            "calibration_pvalue": float(loo_row["ks_pvalue"]),
        }
    )
    rows.extend(
        [
            {
                "diagnostic": prefix,
                "metric": "boundary_excess",
                "value": float(loo_row["boundary_excess"]),
                "reference": "uniform(0,1)",
                "calibration_pvalue": np.nan,
            },
            {
                "diagnostic": prefix,
                "metric": "max_abs_delta_ecdf",
                "value": float(loo_row["max_abs_delta_ecdf"]),
                "reference": "uniform(0,1)",
                "calibration_pvalue": np.nan,
            },
            {
                "diagnostic": prefix,
                "metric": "pareto_k_gt_0p7_fraction",
                "value": float(loo_row["frac_pareto_k_gt_0p7"]),
                "reference": "psis_pareto_k",
                "calibration_pvalue": np.nan,
            },
        ]
    )


def _compute_hdi_1d(samples: np.ndarray, mass: float = 0.95) -> Tuple[float, float]:
    x = np.sort(np.asarray(samples))
    n = x.size
    if n == 0:
        return np.nan, np.nan
    k = max(1, int(np.floor(mass * n)))
    if k >= n:
        return float(x[0]), float(x[-1])
    widths = x[k:] - x[: n - k]
    idx = int(np.argmin(widths))
    return float(x[idx]), float(x[idx + k])


def _compute_hdi_columns(draws: np.ndarray, mass: float = 0.95) -> np.ndarray:
    x = np.sort(np.asarray(draws), axis=0)
    if x.ndim != 2:
        raise ValueError("draws must be a 2D array with shape (n_draws, n_columns).")
    n, c = x.shape
    if n == 0:
        return np.full((c, 2), np.nan)

    k = max(1, int(np.floor(mass * n)))
    if k >= n:
        return np.column_stack([x[0], x[-1]])

    widths = x[k:, :] - x[: n - k, :]
    idx = np.argmin(widths, axis=0)
    cols = np.arange(c)
    return np.column_stack([x[idx, cols], x[idx + k, cols]])


def flatten_posterior(idata: az.InferenceData) -> Dict[str, np.ndarray]:
    out: Dict[str, np.ndarray] = {}
    for var in idata.posterior.data_vars:
        arr = np.asarray(idata.posterior[var])
        out[var] = arr.reshape((-1,) + arr.shape[2:])
    return out


def _posterior_intercept(post: Dict[str, np.ndarray], name: str,
                         keep: np.ndarray, n_cells: int) -> np.ndarray:
    # A writable private array: no views into the posterior may be modified.
    if name in post:
        return np.broadcast_to(np.asarray(post[name][keep], dtype=float)[:, None],
                               (len(keep), n_cells)).copy()
    return np.zeros((len(keep), n_cells), dtype=float)


def _posterior_eta_linear_predictors(
    post: Dict[str, np.ndarray], keep: np.ndarray, df: pd.DataFrame,
    cov: EncodedCovariates, args: argparse.Namespace, *, require_other: bool,
) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    eta_edit = _posterior_intercept(post, "eta_edit_intercept", keep, len(df))
    eta_other = (_posterior_intercept(post, "eta_other_intercept", keep, len(df))
                 if require_other else None)
    if cov.has_group and "edit_group_effect" in post:
        eta_edit += np.asarray(post["edit_group_effect"][keep], dtype=float)[:, cov.group_idx]
    mt_frac = df["mt_frac"].to_numpy(dtype=float)[None, :]
    ribo_frac = df["ribo_frac"].to_numpy(dtype=float)[None, :]
    if require_other and eta_other is not None:
        if cov.has_group and "other_group_effect" in post:
            eta_other += np.asarray(post["other_group_effect"][keep], dtype=float)[:, cov.group_idx]
        if getattr(args, "other_batch_random", False) and cov.has_batch and "other_batch_effect" in post:
            eta_other += np.asarray(post["other_batch_effect"][keep], dtype=float)[:, cov.batch_idx]
        if cov.has_phase and "other_phase_effect" in post:
            eta_other += np.asarray(post["other_phase_effect"][keep], dtype=float)[:, cov.phase_idx]
        if "eta_other_mt" in post:
            eta_other += np.asarray(post["eta_other_mt"][keep], dtype=float)[:, None] * mt_frac
        if "eta_other_ribo" in post:
            eta_other += np.asarray(post["eta_other_ribo"][keep], dtype=float)[:, None] * ribo_frac
    return eta_edit, eta_other


def _posterior_log_kappa_predictor(
    post: Dict[str, np.ndarray], keep: np.ndarray, df: pd.DataFrame,
    cov: EncodedCovariates,
) -> np.ndarray:
    log_kappa = _posterior_intercept(post, "kappa_log_intercept", keep, len(df))
    library_depth = df["library_depth"].to_numpy(dtype=float)[None, :]
    if "kappa_log_library_depth_slope" in post:
        log_kappa += (np.asarray(post["kappa_log_library_depth_slope"][keep], dtype=float)[:, None]
                      * library_depth)
    return log_kappa


def _sample_dm3_counts_vectorized(
    alpha_ref_ppc: np.ndarray,
    alpha_alt_ppc: np.ndarray,
    alpha_other_ppc: np.ndarray,
    n_total_ppc: np.ndarray,
    rng: np.random.Generator,
    chunk_size: int,
) -> np.ndarray:
    """
    Exact vectorized sampler for 3-category Dirichlet-Multinomial counts.
    Category order is [ref, alt, others].
    """
    alpha_ref = np.asarray(alpha_ref_ppc, dtype=np.float64)
    alpha_alt = np.asarray(alpha_alt_ppc, dtype=np.float64)
    alpha_other = np.asarray(alpha_other_ppc, dtype=np.float64)
    n_total = np.asarray(n_total_ppc, dtype=np.int64)

    if alpha_ref.shape != alpha_alt.shape or alpha_ref.shape != alpha_other.shape:
        raise ValueError("alpha component arrays must have matching shapes.")
    if alpha_ref.ndim != 2:
        raise ValueError("alpha component arrays must have shape (n_draws, n_cells).")

    n_draws, n_cells = alpha_ref.shape
    if n_total.shape != (n_cells,):
        raise ValueError("n_total_ppc must have shape (n_cells,).")
    if np.any(n_total < 0):
        raise ValueError("n_total_ppc must be non-negative.")
    for name, arr in [
        ("alpha_ref_ppc", alpha_ref),
        ("alpha_alt_ppc", alpha_alt),
        ("alpha_other_ppc", alpha_other),
    ]:
        if not np.all(np.isfinite(arr)) or np.any(arr <= 0.0):
            raise ValueError(f"{name} must be finite and strictly positive.")

    chunk = max(1, int(chunk_size))
    arr = np.empty((n_draws, n_cells, 3), dtype=np.int64)

    for start in range(0, n_cells, chunk):
        stop = min(start + chunk, n_cells)
        a0 = alpha_ref[:, start:stop]
        a1 = alpha_alt[:, start:stop]
        a2 = alpha_other[:, start:stop]
        n = n_total[start:stop][None, :]

        p_ref = rng.beta(a0, a1 + a2)
        y_ref = rng.binomial(n=n, p=np.clip(p_ref, 0.0, 1.0))
        remaining = n - y_ref

        p_alt_given_nonref = rng.beta(a1, a2)
        y_alt = rng.binomial(
            n=remaining,
            p=np.clip(p_alt_given_nonref, 0.0, 1.0),
        )
        y_others = remaining - y_alt

        arr[:, start:stop, 0] = y_ref
        arr[:, start:stop, 1] = y_alt
        arr[:, start:stop, 2] = y_others

    return arr


def _dm_logpmf_counts_components(
    counts: np.ndarray,
    alpha_ref: np.ndarray,
    alpha_alt: np.ndarray,
    alpha_other: np.ndarray,
) -> np.ndarray:
    counts_arr = np.asarray(counts, dtype=float)
    ref = counts_arr[..., 0]
    alt = counts_arr[..., 1]
    other = counts_arr[..., 2]
    a_ref = np.asarray(alpha_ref, dtype=float)
    a_alt = np.asarray(alpha_alt, dtype=float)
    a_other = np.asarray(alpha_other, dtype=float)
    if a_ref.shape != a_alt.shape or a_ref.shape != a_other.shape:
        raise ValueError("alpha component arrays must have matching shapes.")
    if ref.shape != a_ref.shape or alt.shape != a_ref.shape or other.shape != a_ref.shape:
        raise ValueError("counts and alpha component arrays must align.")

    n = ref + alt + other
    a0 = a_ref + a_alt + a_other
    term = gammaln(n + 1.0) + gammaln(a0) - gammaln(n + a0)
    term += gammaln(ref + a_ref) - gammaln(a_ref) - gammaln(ref + 1.0)
    term += gammaln(alt + a_alt) - gammaln(a_alt) - gammaln(alt + 1.0)
    term += gammaln(other + a_other) - gammaln(a_other) - gammaln(other + 1.0)
    return term


def _invalid_count_log_likelihood(logp: np.ndarray) -> bool:
    return not np.isfinite(logp).all() or bool(np.any(logp > 1e-6))


def run_posterior_predictive_checks(
    model: pm.Model,
    idata: az.InferenceData,
    df: pd.DataFrame,
    args: argparse.Namespace,
    out_dir: Path,
    fig_format: str,
    seed: int,
    ppc_max_samples: int,
    dm_alpha_offset: float,
    cov: EncodedCovariates,
    *,
    cell_post: Optional[PosteriorCellSummary] = None,
) -> PosteriorPredictiveCheckResult:
    if cell_post is not None:
        for key in ("cell_id", "n_refalt", "alt"):
            if not np.array_equal(cell_post.summary_df[key], df[key]):
                raise ValueError(f"Cell posterior and PPC data differ in {key}.")
    result = _compute_ppc_diagnostics(
        idata, df, args, out_dir, fig_format, seed, ppc_max_samples, dm_alpha_offset, cov
    )
    if cell_post is None:
        cell_args = argparse.Namespace(**vars(args))
        cell_args.seed = seed
        cell_args.dm_alpha_offset = dm_alpha_offset
        cell_post = compute_cell_posterior_draws(idata, df, cov, cell_args)
    result.scorecard = run_same_cell_ppc(
        cell_post, result, args, out_dir, seed=seed, max_samples=ppc_max_samples
    )
    return result


def _compute_ppc_diagnostics(
    idata: az.InferenceData,
    df: pd.DataFrame,
    args: argparse.Namespace,
    out_dir: Path,
    fig_format: str,
    seed: int,
    ppc_max_samples: int,
    dm_alpha_offset: float,
    cov: EncodedCovariates,
) -> PosteriorPredictiveCheckResult:
    figures_dir = out_dir.parent / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out_dir) as tmp:
        staged = Path(tmp) / "diagnostics"
        result = _generate_ppc_diagnostics(
            idata, df, args, staged, fig_format, seed, ppc_max_samples, dm_alpha_offset, cov
        )
        clean_managed_ppc_outputs(out_dir, figures_dir)
        result.figure_sha256 = _publish_ppc_figures(staged, out_dir)
        result.figure_sha256.update(_publish_ppc_figures(Path(tmp) / "figures", figures_dir))
        for path in staged.glob("*.csv"):
            path.replace(out_dir / path.name)
    return result


def _generate_ppc_diagnostics(
    idata: az.InferenceData,
    df: pd.DataFrame,
    args: argparse.Namespace,
    out_dir: Path,
    fig_format: str,
    seed: int,
    ppc_max_samples: int,
    dm_alpha_offset: float,
    cov: EncodedCovariates,
) -> PosteriorPredictiveCheckResult:
    names = OutputNames.from_args(args)
    figures_dir = out_dir.parent / "figures"
    out_dir.mkdir()
    figures_dir.mkdir()
    plan = build_ppc_output_plan(args, cov, df)
    loo_pit_diag: Optional[LooPitDiagnostics] = None
    loo_pit_alt_marginal_total_diag: Optional[LooPitDiagnostics] = None
    loo_pit_other_marginal_total_diag: Optional[LooPitDiagnostics] = None
    ll_alt_marginal_total: Optional[np.ndarray] = None
    rep_alt_marginal_total: Optional[np.ndarray] = None
    ll_other_marginal_total: Optional[np.ndarray] = None
    rep_other_marginal_total: Optional[np.ndarray] = None
    post = flatten_posterior(idata)
    first_var = next(iter(post.values()))
    n_post_draws = int(first_var.shape[0])
    posterior_ds = az.convert_to_dataset(idata, group="posterior")
    n_chains = int(posterior_ds.sizes.get("chain", 1))
    draws_per_chain = int(
        posterior_ds.sizes.get("draw", max(n_post_draws // max(n_chains, 1), 1))
    )
    rng = np.random.default_rng(seed)
    rep_idx = _posterior_draw_indices(
        n_post_draws,
        ppc_max_samples,
        seed,
        n_chains=n_chains,
        draws_per_chain=draws_per_chain,
        preserve_chain_structure=True,
    ).astype(np.int64)

    draw_block = max(1, _STAT_BLOCK_ELEMENTS // max(1, len(df)))
    alpha_args = argparse.Namespace(**vars(args))
    alpha_args.dm_alpha_offset = dm_alpha_offset
    alpha_ref_ppc, alpha_alt_ppc, alpha_other_ppc = np.empty((3, len(rep_idx), len(df)))
    for start in range(0, len(rep_idx), draw_block):
        block = slice(start, start + draw_block)
        alpha = _posterior_alpha_for_draws(post, rep_idx[block], df, cov, alpha_args)
        alpha_ref_ppc[block], alpha_alt_ppc[block], alpha_other_ppc[block] = np.moveaxis(alpha, -1, 0)
    n_total_ppc = df["n_total"].to_numpy(dtype=np.int64)
    chunk_size = max(1, int(getattr(args, "ppc_cell_chunk_size", 5000) or 5000))
    arr = _sample_dm3_counts_vectorized(
        alpha_ref_ppc=alpha_ref_ppc,
        alpha_alt_ppc=alpha_alt_ppc,
        alpha_other_ppc=alpha_other_ppc,
        n_total_ppc=n_total_ppc,
        rng=rng,
        chunk_size=chunk_size,
    )
    if arr.size > _STAT_BLOCK_ELEMENTS and np.issubdtype(arr.dtype, np.integer):
        arr = arr.astype(np.min_scalar_type(int(n_total_ppc.max())), copy=False)

    rep_alt = arr[..., 1]
    rep_ref = arr[..., 0]
    rep_oth = arr[..., 2]
    rep_n = rep_alt + rep_ref

    obs_alt = df["alt"].to_numpy(dtype=float)
    obs_ref = df["ref"].to_numpy(dtype=float)
    obs_oth = df["others"].to_numpy(dtype=float)
    obs_n = obs_alt + obs_ref
    obs_total = df["n_total"].to_numpy(dtype=float)
    depth_for_resid = df["library_depth"].to_numpy(dtype=float)
    mt_frac_vals = df["mt_frac"].to_numpy(dtype=float)
    ribo_frac_vals = df["ribo_frac"].to_numpy(dtype=float)

    obs_ratio, obs_informative = _ratio_with_nan(obs_alt, obs_n)
    rep_ratio, rep_informative = _ratio_with_nan(rep_alt, rep_n)
    obs_alt_nonfinite, obs_refalt_nonfinite, obs_refalt_nonpositive, _ = (
        _ratio_nonfinite_components(obs_alt, obs_n)
    )
    rep_alt_nonfinite, rep_refalt_nonfinite, rep_refalt_nonpositive, _ = (
        _ratio_nonfinite_components(rep_alt, rep_n)
    )
    obs_other_ratio = obs_oth / np.maximum(obs_total, 1.0)
    rep_other_ratio = rep_oth / np.maximum(obs_total[None, :], 1.0)
    obs_edit_other_corr = _safe_correlation(
        obs_ratio, obs_other_ratio, method="spearman"
    )
    rep_edit_other_corr = _rowwise_correlation(
        rep_ratio, rep_other_ratio, method="spearman"
    )

    # These arrays are immutable for this PPC call. Keep the ordinary and
    # finite-only quantile policies separate when non-finite values occur.
    rep_scei_quantiles = _rowwise_nanquantiles(rep_ratio, (0.95, 0.99))
    rep_other_quantiles = np.quantile(rep_other_ratio, [0.95, 0.99], axis=1).T
    rep_other_finite_quantiles = (
        rep_other_quantiles if np.all(np.isfinite(rep_other_ratio))
        else _rowwise_nanquantiles(rep_other_ratio, (0.95, 0.99))
    )

    observed_stats = {
        "mean_ratio": _safe_nanmean_1d(obs_ratio),
        "var_ratio": _safe_nanvar_1d(obs_ratio),
        "zero_prop": float(_conditional_zero_prop(obs_alt, obs_informative)),
        "tail_q95": _safe_nanquantile_1d(obs_ratio, 0.95),
        "tail_q99": _safe_nanquantile_1d(obs_ratio, 0.99),
        "refalt_zero_prop": float(np.mean(~obs_informative)),
        "mean_other_ratio": float(np.mean(obs_other_ratio)),
        "var_other_ratio": float(np.var(obs_other_ratio)),
        "tail_q95_other_ratio": float(np.quantile(obs_other_ratio, 0.95)),
        "tail_q99_other_ratio": float(np.quantile(obs_other_ratio, 0.99)),
        "edit_other_spearman": obs_edit_other_corr,
    }
    rep_stats = {
        "mean_ratio": _rowwise_nanmean(rep_ratio),
        "var_ratio": _rowwise_nanvar(rep_ratio),
        "zero_prop": np.asarray(
            _conditional_zero_prop(rep_alt, rep_informative), dtype=float
        ),
        "tail_q95": rep_scei_quantiles[:, 0],
        "tail_q99": rep_scei_quantiles[:, 1],
        "refalt_zero_prop": np.mean(~rep_informative, axis=1),
        "mean_other_ratio": rep_other_ratio.mean(axis=1),
        "var_other_ratio": rep_other_ratio.var(axis=1),
        "tail_q95_other_ratio": rep_other_quantiles[:, 0],
        "tail_q99_other_ratio": rep_other_quantiles[:, 1],
        "edit_other_spearman": rep_edit_other_corr,
    }

    ppc_nonfinite_monitor = {
        "obs_alt_nonfinite_prop": float(np.mean(obs_alt_nonfinite)),
        "obs_refalt_nonfinite_prop": float(np.mean(obs_refalt_nonfinite)),
        "obs_refalt_nonpositive_prop": float(np.mean(obs_refalt_nonpositive)),
        "obs_scei_nonfinite_prop": float(np.mean(~np.isfinite(obs_ratio))),
        "rep_alt_nonfinite_prop": _finite_mean(np.mean(rep_alt_nonfinite, axis=1)),
        "rep_refalt_nonfinite_prop": _finite_mean(
            np.mean(rep_refalt_nonfinite, axis=1)
        ),
        "rep_refalt_nonpositive_prop": _finite_mean(
            np.mean(rep_refalt_nonpositive, axis=1)
        ),
        "rep_scei_nonfinite_prop": _finite_mean(
            np.mean(~np.isfinite(rep_ratio), axis=1)
        ),
    }
    del rep_informative, rep_alt_nonfinite, rep_refalt_nonfinite, rep_refalt_nonpositive

    low_cut = np.quantile(depth_for_resid, 0.2)
    low_idx = depth_for_resid <= low_cut
    observed_stats["low_depth_mean_ratio"] = _safe_nanmean_1d(obs_ratio[low_idx])
    rep_stats["low_depth_mean_ratio"] = _rowwise_masked_nanmean(rep_ratio, low_idx)
    observed_stats["low_depth_mean_other_ratio"] = float(
        np.mean(obs_other_ratio[low_idx])
    )
    rep_stats["low_depth_mean_other_ratio"] = rep_other_ratio[:, low_idx].mean(axis=1)

    # Discrepancy-based PPC:
    # T_obs(s) = KS(obs, rep_s), T_rep(s) = KS(rep_s, rep_{s+1}).
    ks_obs_vs_rep = np.array(
        [_ks_2samp_finite(obs_ratio, rr) for rr in rep_ratio], dtype=float
    )
    if rep_ratio.shape[0] >= 2:
        ks_rep_vs_rep = np.array(
            [
                _ks_2samp_finite(rep_ratio[i], rep_ratio[(i + 1) % len(rep_ratio)])
                for i in range(rep_ratio.shape[0])
            ],
            dtype=float,
        )
    else:
        ks_rep_vs_rep = np.array([np.nan], dtype=float)

    rows = []
    loo_pit_rows: List[Dict[str, Any]] = []
    for k, v in observed_stats.items():
        repv = rep_stats[k]
        p_upper, p_two = _ppc_pvalues(repv, v)
        rows.append(
            {
                "statistic": k,
                "observed": v,
                "rep_mean": _finite_mean(repv),
                "rep_sd": _finite_sd(repv),
                "ppc_pvalue_upper": p_upper,
                "ppc_pvalue_two_sided": p_two,
            }
        )

    for k, v in ppc_nonfinite_monitor.items():
        rows.append(
            {
                "statistic": k,
                "observed": v,
                "rep_mean": np.nan,
                "rep_sd": np.nan,
                "ppc_pvalue_upper": np.nan,
                "ppc_pvalue_two_sided": np.nan,
            }
        )

    ks_obs_stat = _finite_mean(ks_obs_vs_rep)
    ks_upper, ks_two = _ppc_pvalues(ks_rep_vs_rep, ks_obs_vs_rep)
    rows.append(
        {
            "statistic": "ks_obs_vs_rep",
            "observed": ks_obs_stat,
            "rep_mean": _finite_mean(ks_rep_vs_rep),
            "rep_sd": _finite_sd(ks_rep_vs_rep),
            "ppc_pvalue_upper": ks_upper,
            "ppc_pvalue_two_sided": ks_two,
        }
    )

    # Legacy residualized-depth PPC from the old model was intentionally removed.

    # Cell-level residuals use posterior predictive mean/variance at alt-count scale.
    pred_mean = rep_alt.mean(axis=0)
    pred_var = rep_alt.var(axis=0)
    std_resid = (obs_alt - pred_mean) / np.sqrt(np.maximum(pred_var, 1e-6))
    pred_other_mean = rep_oth.mean(axis=0)
    pred_other_var = rep_oth.var(axis=0)
    pred_scei_mean = _colwise_nanmean(rep_ratio)
    pred_p_other_mean = rep_other_ratio.mean(axis=0)
    resid_df = pd.DataFrame(
        {
            "cell_id": df["cell_id"].to_numpy(),
            "group": df["_group"].to_numpy(),
            "phase": df["_phase"].to_numpy(),
            "depth": depth_for_resid,
            "obs_alt": obs_alt,
            "pred_alt_mean": pred_mean,
            "pred_alt_sd": np.sqrt(np.maximum(pred_var, 1e-12)),
            "alt_residual": std_resid,
            "std_residual": std_resid,
            "obs_others": obs_oth,
            "pred_others_mean": pred_other_mean,
            "pred_others_sd": np.sqrt(np.maximum(pred_other_var, 1e-12)),
            "others_residual": (obs_oth - pred_other_mean)
            / np.sqrt(np.maximum(pred_other_var, 1e-6)),
            "obs_scei": obs_ratio,
            "pred_scei_mean": pred_scei_mean,
            "scei_residual": obs_ratio - pred_scei_mean,
            "obs_p_other": obs_other_ratio,
            "pred_p_other_mean": pred_p_other_mean,
            "p_other_residual": obs_other_ratio - pred_p_other_mean,
        }
    )
    if plan.write_full_tables:
        names.table(resid_df).to_csv(names.path(out_dir / "ppc_cell_residuals.csv"), index=False)
    rows.append(
        {
            "statistic": "std_residual_abs_gt2",
            "observed": float(np.mean(np.abs(std_resid) > 2.0)),
            "rep_mean": np.nan,
            "rep_sd": np.nan,
            "ppc_pvalue_upper": np.nan,
            "ppc_pvalue_two_sided": np.nan,
        }
    )

    if plan.make_full_plots:
        fig, ax = plt.subplots(figsize=(7.5, 4.5))
        ax.scatter(depth_for_resid, std_resid, s=8, alpha=0.35, color="#4C78A8")
        ax.axhline(0.0, color="black", linewidth=1.0)
        ax.axhline(2.0, color="#E45756", linestyle="--", linewidth=1.0)
        ax.axhline(-2.0, color="#E45756", linestyle="--", linewidth=1.0)
        ax.set_xlabel("library_depth (z-scored on analyzed cells)")
        ax.set_ylabel("Standardized residual")
        ax.set_title("Cell-Level PPC Residuals vs Depth")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_residual_vs_depth.{fig_format}"))
        plt.close(fig)

    if plan.make_full_plots and df["_group"].nunique() > 1:
        fig, ax = plt.subplots(figsize=(max(7.0, 1.5 * df["_group"].nunique()), 4.5))
        sns.boxplot(
            data=resid_df,
            x="group",
            y="std_residual",
            color="#9ECAE1",
            fliersize=0,
            ax=ax,
        )
        sns.stripplot(
            data=resid_df,
            x="group",
            y="std_residual",
            color="#1F4E79",
            alpha=0.25,
            size=2,
            ax=ax,
        )
        ax.axhline(0.0, color="black", linewidth=1.0)
        ax.axhline(2.0, color="#E45756", linestyle="--", linewidth=1.0)
        ax.axhline(-2.0, color="#E45756", linestyle="--", linewidth=1.0)
        ax.set_xlabel("Group")
        ax.set_ylabel("Standardized residual")
        ax.set_title("Cell-Level PPC Residuals by Group")
        ax.tick_params(axis="x", rotation=30)
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_residual_by_group.{fig_format}"))
        plt.close(fig)

    corr_df: Optional[pd.DataFrame] = None
    if plan.write_full_tables or plan.make_full_plots:
        corr_df = pd.DataFrame(
            {
                "cell_id": df["cell_id"].to_numpy(),
                "group": df["_group"].to_numpy(),
                "phase": df["_phase"].to_numpy(),
                "library_depth": depth_for_resid,
                "mt_frac": mt_frac_vals,
                "ribo_frac": ribo_frac_vals,
                "obs_p_edit": obs_ratio,
                "obs_refalt_informative": obs_informative.astype(int),
                "obs_p_other": obs_other_ratio,
                "pred_p_edit_mean": pred_scei_mean,
                "pred_p_other_mean": pred_p_other_mean,
            }
        )
        if plan.write_full_tables:
            names.table(corr_df).to_csv(names.path(out_dir / "ppc_edit_other_coupling.csv"), index=False)

    if plan.make_full_plots and corr_df is not None:
        fig, ax = plt.subplots(figsize=(6.5, 5.0))
        obs_plot_mask = np.isfinite(obs_ratio)
        ax.scatter(
            obs_other_ratio[obs_plot_mask],
            obs_ratio[obs_plot_mask],
            s=12,
            alpha=0.35,
            color="#1F77B4",
            label="Observed",
        )
        ax.scatter(
            corr_df["pred_p_other_mean"],
            corr_df["pred_p_edit_mean"],
            s=12,
            alpha=0.35,
            color="#E15759",
            label="Posterior predictive mean",
        )
        ax.set_xlabel("P(others)")
        ax.set_ylabel("P(alt | ref+alt)")
        ax.set_title("Editing vs P(others) Coupling")
        ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_edit_vs_other_coupling.{fig_format}"))
        plt.close(fig)

    invalid_count_log_likelihood = False
    ll_edit_cond_refalt: Optional[np.ndarray] = None
    rep_alt_edit_cond_refalt: Optional[np.ndarray] = None
    if hasattr(idata, "log_likelihood") and "counts_obs" in idata.log_likelihood:
        ll_da = np.asarray(idata.log_likelihood["counts_obs"])
        ll_full = ll_da.reshape((-1,) + ll_da.shape[2:])
        invalid_count_log_likelihood = any(
            _invalid_count_log_likelihood(ll_full[start:start + draw_block])
            for start in range(0, len(ll_full), draw_block)
        )
        obs_dev, rep_dev = np.empty((2, len(rep_idx)))
        for start in range(0, len(rep_idx), draw_block):
            block = slice(start, start + draw_block)
            ll_target = ll_full[rep_idx[block]]
            obs_dev[block] = -2.0 * ll_target.reshape(len(ll_target), -1).sum(axis=1)
            logp_rep = _dm_logpmf_counts_components(
                arr[block],
                alpha_ref=alpha_ref_ppc[block],
                alpha_alt=alpha_alt_ppc[block],
                alpha_other=alpha_other_ppc[block],
            )
            if not invalid_count_log_likelihood:
                invalid_count_log_likelihood = _invalid_count_log_likelihood(logp_rep)
            rep_dev[block] = -2.0 * np.sum(logp_rep, axis=1)
        rep_alt = rep_alt.copy()
        del arr, rep_ref, rep_oth
        obs_alt_row = obs_alt[None, :]
        n_refalt = df["n_refalt"].to_numpy(dtype=np.int64)
        n_total = df["n_total"].to_numpy(dtype=np.int64)
        loo_pit_mode = str(getattr(args, "loo_pit_mode", "primary"))
        if loo_pit_mode != "none":
            ll_edit_cond_refalt = np.empty_like(alpha_alt_ppc)
            for start in range(0, len(rep_idx), draw_block):
                block = slice(start, start + draw_block)
                ll_edit_cond_refalt[block] = _betabinom_logpmf_success(
                    success_count=obs_alt_row,
                    n_trials=n_refalt[None, :],
                    alpha_success=alpha_alt_ppc[block],
                    alpha_failure=alpha_ref_ppc[block],
                )
            rng_loo = np.random.default_rng(seed)
            rep_alt_edit_cond_refalt = _sample_betabinom_success(
                n_trials=n_refalt,
                alpha_success=alpha_alt_ppc,
                alpha_failure=alpha_ref_ppc,
                rng=rng_loo,
            )
            if loo_pit_mode == "full":
                ll_alt_marginal_total = _betabinom_logpmf_success(
                    success_count=obs_alt_row,
                    n_trials=n_total[None, :],
                    alpha_success=alpha_alt_ppc,
                    alpha_failure=alpha_ref_ppc + alpha_other_ppc,
                )
                rep_alt_marginal_total = _sample_betabinom_success(
                    n_trials=n_total,
                    alpha_success=alpha_alt_ppc,
                    alpha_failure=alpha_ref_ppc + alpha_other_ppc,
                    rng=rng_loo,
                )
                ll_other_marginal_total = _betabinom_logpmf_success(
                    success_count=obs_oth[None, :],
                    n_trials=n_total[None, :],
                    alpha_success=alpha_other_ppc,
                    alpha_failure=alpha_ref_ppc + alpha_alt_ppc,
                )
                rep_other_marginal_total = _sample_betabinom_success(
                    n_trials=n_total,
                    alpha_success=alpha_other_ppc,
                    alpha_failure=alpha_ref_ppc + alpha_alt_ppc,
                    rng=rng_loo,
                )

        del alpha_ref_ppc, alpha_alt_ppc, alpha_other_ppc
        p_upper, p_two = _ppc_pvalues(rep_dev, obs_dev)
        rows.append(
            {
                "statistic": "deviance_target",
                "observed": float(np.mean(obs_dev)),
                "rep_mean": float(np.mean(rep_dev)),
                "rep_sd": float(np.std(rep_dev)),
                "ppc_pvalue_upper": p_upper,
                "ppc_pvalue_two_sided": p_two,
            }
        )

        try:
            primary_loo_overview = bool(
                plan.loo_pit_mode in {"primary", "full"} and plan.make_basic_plots
            )
            full_loo_outputs = bool(plan.loo_pit_mode == "full")
            full_loo_plots = bool(full_loo_outputs and plan.ppc_plots != "none")
            ll_edit_reff = _target_loglik_reff_array(
                ll_edit_cond_refalt,
                rep_idx,
                n_chains,
                draws_per_chain,
            ) if ll_edit_cond_refalt is not None else None
            ll_alt_marginal_reff = _target_loglik_reff_array(
                ll_alt_marginal_total,
                rep_idx,
                n_chains,
                draws_per_chain,
            ) if ll_alt_marginal_total is not None else None
            ll_other_marginal_reff = _target_loglik_reff_array(
                ll_other_marginal_total,
                rep_idx,
                n_chains,
                draws_per_chain,
            ) if ll_other_marginal_total is not None else None
            if ll_edit_cond_refalt is not None and rep_alt_edit_cond_refalt is not None:
                loo_pit_diag = compute_loo_pit_diagnostics(
                    idata=idata,
                    df=df,
                    observed_alt=obs_alt,
                    rep_alt=rep_alt_edit_cond_refalt,
                    ll_alt=ll_edit_cond_refalt,
                    out_dir=out_dir,
                    fig_format=fig_format,
                    diagnostic_name="loo_pit_edit_cond_refalt",
                    diagnostic_title=names.text("scEI-targeted alt | ref+alt"),
                    conditioning_label="alt | n_refalt",
                    depth_for_strata=df["library_depth"].to_numpy(dtype=float),
                    depth_label="library depth",
                    write_primary_alias=True,
                    write_pointwise=plan.write_loo_pointwise,
                    write_summary_files=plan.write_loo_summary_files,
                    write_stratified_summary=full_loo_outputs,
                    make_plots=primary_loo_overview,
                    make_stratified_plots=full_loo_plots,
                    target_log_likelihood_for_reff=ll_edit_reff,
                    seed=seed,
                )
                if primary_loo_overview and loo_pit_diag is not None:
                    _plot_loo_pit_overall(
                        loo_pit_diag.pointwise_df,
                        names.text("scEI-targeted alt | ref+alt"),
                        figures_dir / f"loo_pit_overview.{fig_format}",
                    )
            if ll_alt_marginal_total is not None and rep_alt_marginal_total is not None:
                loo_pit_alt_marginal_total_diag = compute_loo_pit_diagnostics(
                    idata=idata,
                    df=df,
                    observed_alt=obs_alt,
                    rep_alt=rep_alt_marginal_total,
                    ll_alt=ll_alt_marginal_total,
                    out_dir=out_dir,
                    fig_format=fig_format,
                    diagnostic_name="loo_pit_alt_marginal_total",
                    diagnostic_title="Marginal alt | total depth",
                    conditioning_label="alt | n_total",
                    depth_for_strata=df["library_depth"].to_numpy(dtype=float),
                    depth_label="library depth",
                    write_pointwise=plan.write_loo_pointwise,
                    write_summary_files=plan.write_loo_summary_files,
                    write_stratified_summary=full_loo_outputs,
                    make_plots=full_loo_plots,
                    make_stratified_plots=full_loo_plots,
                    target_log_likelihood_for_reff=ll_alt_marginal_reff,
                    seed=seed,
                )
            if (
                ll_other_marginal_total is not None
                and rep_other_marginal_total is not None
            ):
                loo_pit_other_marginal_total_diag = compute_loo_pit_diagnostics(
                    idata=idata,
                    df=df,
                    observed_alt=obs_oth,
                    rep_alt=rep_other_marginal_total,
                    ll_alt=ll_other_marginal_total,
                    out_dir=out_dir,
                    fig_format=fig_format,
                    diagnostic_name="loo_pit_other_marginal_total",
                    diagnostic_title="Marginal others | total depth",
                    conditioning_label="others | n_total",
                    depth_for_strata=df["library_depth"].to_numpy(dtype=float),
                    depth_label="library depth",
                    write_pointwise=plan.write_loo_pointwise,
                    write_summary_files=plan.write_loo_summary_files,
                    write_stratified_summary=full_loo_outputs,
                    make_plots=full_loo_plots,
                    make_stratified_plots=full_loo_plots,
                    target_log_likelihood_for_reff=ll_other_marginal_reff,
                    seed=seed,
                )
            _append_loo_pit_calibration_rows(loo_pit_rows, loo_pit_diag)
            _append_loo_pit_calibration_rows(
                loo_pit_rows, loo_pit_alt_marginal_total_diag
            )
            _append_loo_pit_calibration_rows(
                loo_pit_rows, loo_pit_other_marginal_total_diag
            )
        except Exception as exc:
            logging.warning("LOO-PIT computation failed: %s", exc)

    ppc_df = pd.DataFrame(rows)
    if plan.write_full_tables:
        names.table(ppc_df).to_csv(names.path(out_dir / "ppc_summary.csv"), index=False)
    if loo_pit_rows:
        loo_cal_df = pd.DataFrame(loo_pit_rows)
        loo_status_map = {}
        for diag in [
            loo_pit_diag,
            loo_pit_alt_marginal_total_diag,
            loo_pit_other_marginal_total_diag,
        ]:
            if diag is None or diag.summary_df.empty:
                continue
            r = diag.summary_df.iloc[0]
            n_gt_1 = int(r.get("n_pareto_k_gt_1p0", 0))
            n_gt_07 = int(r.get("n_pareto_k_gt_0p7", 0))
            loo_status_map[diag.name] = (
                "unreliable" if n_gt_1 > 0 else ("caution" if n_gt_07 > 0 else "ok")
            )
        loo_cal_df["pareto_k_status"] = loo_cal_df["diagnostic"].map(
            loo_status_map
        ).fillna("ok")
        loo_cal_df["ranking_eligible"] = loo_cal_df["pareto_k_status"] != "unreliable"
        names.table(loo_cal_df).to_csv(names.path(out_dir / "loo_pit_calibration_summary.csv"), index=False)

    global_summary = ppc_df.assign(ppc_mode=plan.ppc_mode, scope="global")
    names.table(global_summary).to_csv(names.path(out_dir / "ppc_global_summary.csv"), index=False)

    group_rows: List[Dict[str, Any]] = []
    contrast_rows: List[Dict[str, Any]] = []
    group_means: Dict[Tuple[str, str], Tuple[float, np.ndarray]] = {}
    group_labels = []
    for group_label in cov.group_labels:
        mask = df["_group"].to_numpy() == group_label
        if not np.any(mask):
            continue
        group_labels.append(group_label)
        for metric_name, obs_values, rep_values in [
            ("group_mean_scei", obs_ratio, rep_ratio),
            ("group_mean_p_other", obs_other_ratio, rep_other_ratio),
        ]:
            obs_val = _safe_nanmean_1d(obs_values[mask]) if metric_name.endswith("scei") else float(np.mean(obs_values[mask]))
            rep_val = _rowwise_masked_nanmean(rep_values, mask) if metric_name.endswith("scei") else rep_values[:, mask].mean(axis=1)
            group_means[group_label, metric_name] = (obs_val, rep_val)
            _, p_two = _ppc_pvalues(rep_val, obs_val)
            group_rows.append(
                {
                    "ppc_mode": plan.ppc_mode,
                    "group": group_label,
                    "n_cells": int(np.sum(mask)),
                    "metric": metric_name,
                    "observed": obs_val,
                    "rep_mean": _finite_mean(rep_val),
                    "rep_sd": _finite_sd(rep_val),
                    "ppc_pvalue_two_sided": p_two,
                }
            )
    names.table(pd.DataFrame(group_rows)).to_csv(names.path(out_dir / "ppc_group_summary.csv"), index=False)

    if len(group_labels) >= 2:
        for g1, g2 in itertools.combinations(group_labels, 2):
            for metric_name, mean_name in [
                ("group_scei_contrast", "group_mean_scei"),
                ("group_p_other_contrast", "group_mean_p_other"),
            ]:
                obs1, rep1 = group_means[g1, mean_name]
                obs2, rep2 = group_means[g2, mean_name]
                obs_delta = obs1 - obs2
                rep_delta = rep1 - rep2
                _, p_two = _ppc_pvalues(rep_delta, obs_delta)
                contrast_rows.append(
                    {
                        "ppc_mode": plan.ppc_mode,
                        "contrast": f"{g1} - {g2}",
                        "metric": metric_name,
                        "observed": obs_delta,
                        "rep_mean": _finite_mean(rep_delta),
                        "rep_sd": _finite_sd(rep_delta),
                        "ppc_pvalue_two_sided": p_two,
                    }
                )
    contrast_df_ppc = pd.DataFrame(contrast_rows)
    names.table(contrast_df_ppc).to_csv(names.path(out_dir / "ppc_group_contrast_summary.csv"), index=False)
    if plan.make_basic_plots and not contrast_df_ppc.empty:
        plot_df = names.table(contrast_df_ppc).copy()
        if len(plot_df) <= 40:
            fig, ax = plt.subplots(figsize=(max(7.0, 0.45 * len(plot_df)), 4.5))
            labels = plot_df["contrast"] + "\n" + plot_df["metric"]
            ax.bar(np.arange(len(plot_df)), plot_df["observed"], color="#4C78A8", alpha=0.8)
            ax.axhline(0.0, color="black", linewidth=0.8)
            ax.set_xticks(np.arange(len(plot_df)))
            ax.set_xticklabels(labels, rotation=45, ha="right")
            ax.set_ylabel("Observed contrast")
        else:
            fig, ax = plt.subplots(figsize=(7.0, 5.5))
            for metric, points in plot_df.groupby("metric", sort=False):
                ax.scatter(points["observed"], points["rep_mean"], s=8, alpha=0.4,
                           label=metric, rasterized=True)
            ax.axline((0, 0), slope=1, color="black", linewidth=0.8, linestyle="--")
            ax.set_xlabel("Observed contrast")
            ax.set_ylabel("Mean predicted contrast")
            ax.legend()
        ax.set_title("Group Contrast PPC Overview")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_group_contrast_overview.{fig_format}"))
        plt.close(fig)

    boundary_specs = [
        ("alt_zero_prop", obs_alt == 0, rep_alt == 0),
        ("alt_equals_refalt_prop", obs_alt == obs_n, rep_alt == rep_n),
        ("scei_ge_0p95_prop", obs_ratio >= 0.95, rep_ratio >= 0.95),
        ("p_other_ge_0p20_prop", obs_other_ratio >= 0.20, rep_other_ratio >= 0.20),
    ]
    boundary_rows = []
    for metric_name, obs_bool, rep_bool in boundary_specs:
        obs_val = float(np.nanmean(obs_bool.astype(float)))
        rep_val = np.mean(rep_bool, axis=1)
        _, p_two = _ppc_pvalues(rep_val, obs_val)
        boundary_rows.append(
            {
                "ppc_mode": plan.ppc_mode,
                "metric": metric_name,
                "observed": obs_val,
                "rep_mean": _finite_mean(rep_val),
                "rep_sd": _finite_sd(rep_val),
                "ppc_pvalue_two_sided": p_two,
            }
        )
    for q_index, q in enumerate([0.95, 0.99]):
        for metric_name, obs_values, rep_quantiles in [
            (f"scei_q{int(q*100)}", obs_ratio, rep_scei_quantiles),
            (f"p_other_q{int(q*100)}", obs_other_ratio, rep_other_finite_quantiles),
        ]:
            obs_val = _safe_nanquantile_1d(obs_values, q)
            rep_val = rep_quantiles[:, q_index]
            _, p_two = _ppc_pvalues(rep_val, obs_val)
            boundary_rows.append(
                {
                    "ppc_mode": plan.ppc_mode,
                    "metric": metric_name,
                    "observed": obs_val,
                    "rep_mean": _finite_mean(rep_val),
                    "rep_sd": _finite_sd(rep_val),
                    "ppc_pvalue_two_sided": p_two,
                }
            )
    for metric_name, obs_values, rep_values, rep_quantiles in [
        ("top_1pct_scei_mean", obs_ratio, rep_ratio, rep_scei_quantiles),
        ("top_1pct_p_other_mean", obs_other_ratio, rep_other_ratio, rep_other_finite_quantiles),
    ]:
        threshold = _safe_nanquantile_1d(obs_values, 0.99)
        obs_tail = obs_values[obs_values >= threshold]
        obs_val = _safe_nanmean_1d(obs_tail)
        rep_threshold = rep_quantiles[:, 1]
        rep_val = np.array(
            [
                _safe_nanmean_1d(rep_values[i, rep_values[i] >= rep_threshold[i]])
                for i in range(rep_values.shape[0])
            ],
            dtype=float,
        )
        _, p_two = _ppc_pvalues(rep_val, obs_val)
        boundary_rows.append(
            {
                "ppc_mode": plan.ppc_mode,
                "metric": metric_name,
                "observed": obs_val,
                "rep_mean": _finite_mean(rep_val),
                "rep_sd": _finite_sd(rep_val),
                "ppc_pvalue_two_sided": p_two,
            }
        )
    names.table(pd.DataFrame(boundary_rows)).to_csv(names.path(out_dir / "ppc_boundary_tail_summary.csv"), index=False)

    if plan.make_basic_plots:
        rep_ratio_flat = rep_ratio[np.isfinite(rep_ratio)]
        obs_ratio_finite = obs_ratio[np.isfinite(obs_ratio)]
        fig, ax = plt.subplots(figsize=(7, 4))
        if rep_ratio_flat.size > 0:
            ax.hist(
                rep_ratio_flat,
                bins=80,
                alpha=0.45,
                density=True,
                color="#54A24B",
                label="Posterior predictive",
            )
        if obs_ratio_finite.size > 0:
            ax.hist(
                obs_ratio_finite,
                bins=80,
                alpha=0.45,
                density=True,
                color="#E45756",
                label="Observed",
            )
        ax.set_xlabel(names.text("scEI = alt / (ref+alt)"))
        ax.set_ylabel("Density")
        ax.set_title(names.text("Posterior Predictive scEI Distribution (DM)"))
        ax.legend(loc="upper right")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_global_scei_distribution.{fig_format}"))
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7, 4))
        ax.hist(
            rep_other_ratio.ravel(),
            bins=80,
            alpha=0.45,
            density=True,
            color="#72B7B2",
            label="Posterior predictive",
        )
        ax.hist(
            obs_other_ratio,
            bins=80,
            alpha=0.45,
            density=True,
            color="#F58518",
            label="Observed",
        )
        ax.set_xlabel("Others proportion among total depth")
        ax.set_ylabel("Density")
        ax.set_title("Posterior Predictive P(others) Distribution")
        ax.legend(loc="upper right")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"ppc_global_p_other_distribution.{fig_format}"))
        plt.close(fig)

    def _plot_stratified_curve(
        values: np.ndarray,
        rep_values: np.ndarray,
        strat: np.ndarray,
        title: str,
        ylab: str,
        stem: str,
    ) -> None:
        q = np.quantile(strat, [0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        q = np.unique(q)
        if q.size < 3:
            return
        bins = pd.cut(strat, bins=q, include_lowest=True, duplicates="drop")
        obs_by = (
            pd.DataFrame({"bin": bins, "v": values})
            .groupby("bin", observed=True)["v"]
            .mean()
        )
        rep_by = []
        for r in rep_values:
            rep_by.append(
                pd.DataFrame({"bin": bins, "v": r})
                .groupby("bin", observed=True)["v"]
                .mean()
                .to_numpy()
            )
        rep_by_arr = np.vstack(rep_by)
        rep_mean = rep_by_arr.mean(axis=0)
        rep_lo = np.quantile(rep_by_arr, 0.025, axis=0)
        rep_hi = np.quantile(rep_by_arr, 0.975, axis=0)
        fig, ax = plt.subplots(figsize=(8, 4.5))
        x = np.arange(len(obs_by))
        ax.plot(x, obs_by.to_numpy(), marker="o", color="#E45756", label="Observed")
        ax.plot(
            x, rep_mean, marker="o", color="#4C78A8", label="Posterior predictive mean"
        )
        ax.fill_between(
            x,
            rep_lo,
            rep_hi,
            color="#4C78A8",
            alpha=0.25,
            label="95% predictive interval",
        )
        ax.set_xticks(x)
        ax.set_xticklabels([str(b) for b in obs_by.index], rotation=30, ha="right")
        ax.set_ylabel(ylab)
        ax.set_title(title)
        ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(names.path(figures_dir / f"{stem}.{fig_format}"))
        plt.close(fig)

    if plan.make_full_plots:
        _plot_stratified_curve(
            obs_ratio,
            rep_ratio,
            depth_for_resid,
            names.text("Library-Depth-Stratified scEI PPC"),
            names.text("Mean scEI"),
            "ppc_library_depth_stratified",
        )
        _plot_stratified_curve(
            obs_other_ratio,
            rep_other_ratio,
            depth_for_resid,
            "Library-Depth-Stratified P(others) PPC",
            "Mean others proportion",
            "ppc_other_library_depth_stratified",
        )
        _plot_stratified_curve(
            obs_ratio,
            rep_ratio,
            mt_frac_vals,
            names.text("MT-Fraction-Stratified scEI PPC"),
            names.text("Mean scEI"),
            "ppc_mt_frac_stratified",
        )
        _plot_stratified_curve(
            obs_ratio,
            rep_ratio,
            ribo_frac_vals,
            names.text("Ribo-Fraction-Stratified scEI PPC"),
            names.text("Mean scEI"),
            "ppc_ribo_frac_stratified",
        )

    if plan.write_phase_summary or plan.write_phase_plot:
        phase_rows = []
        phase_levels = list(cov.phase_labels)
        for phase_label in phase_levels:
            mask = df["_phase"].to_numpy() == phase_label
            if not np.any(mask):
                continue
            pred_phase_scei = _rowwise_masked_nanmean(rep_ratio, mask)
            pred_phase_other = rep_other_ratio[:, mask].mean(axis=1)
            phase_rows.append(
                {
                    "phase": phase_label,
                    "n_cells": int(np.sum(mask)),
                    "obs_mean_scei": _safe_nanmean_1d(obs_ratio[mask]),
                    "pred_mean_scei": _finite_mean(pred_phase_scei),
                    "pred_scei_lo_95": _safe_nanquantile_1d(pred_phase_scei, 0.025),
                    "pred_scei_hi_95": _safe_nanquantile_1d(pred_phase_scei, 0.975),
                    "obs_mean_other_ratio": float(np.mean(obs_other_ratio[mask])),
                    "pred_mean_other_ratio": _finite_mean(pred_phase_other),
                    "pred_other_lo_95": _safe_nanquantile_1d(pred_phase_other, 0.025),
                    "pred_other_hi_95": _safe_nanquantile_1d(pred_phase_other, 0.975),
                }
            )
        phase_ppc_df = pd.DataFrame(phase_rows)
        if plan.write_phase_summary:
            names.table(phase_ppc_df).to_csv(names.path(out_dir / "ppc_phase_summary.csv"), index=False)

        if plan.write_phase_plot and not phase_ppc_df.empty:
            x = np.arange(len(phase_ppc_df))
            fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
            axes[0].plot(
                x,
                phase_ppc_df["obs_mean_scei"],
                marker="o",
                color="#E45756",
                label="Observed",
            )
            axes[0].plot(
                x,
                phase_ppc_df["pred_mean_scei"],
                marker="o",
                color="#4C78A8",
                label="Predictive mean",
            )
            axes[0].fill_between(
                x,
                phase_ppc_df["pred_scei_lo_95"],
                phase_ppc_df["pred_scei_hi_95"],
                color="#4C78A8",
                alpha=0.25,
            )
            axes[0].set_title(names.text("Phase-Stratified scEI PPC"))
            axes[0].set_ylabel(names.text("Mean scEI"))
            axes[0].set_xticks(x)
            axes[0].set_xticklabels(phase_ppc_df["phase"], rotation=20, ha="right")
            axes[0].legend(loc="best")

            axes[1].plot(
                x,
                phase_ppc_df["obs_mean_other_ratio"],
                marker="o",
                color="#F58518",
                label="Observed",
            )
            axes[1].plot(
                x,
                phase_ppc_df["pred_mean_other_ratio"],
                marker="o",
                color="#72B7B2",
                label="Predictive mean",
            )
            axes[1].fill_between(
                x,
                phase_ppc_df["pred_other_lo_95"],
                phase_ppc_df["pred_other_hi_95"],
                color="#72B7B2",
                alpha=0.25,
            )
            axes[1].set_title("Phase-Stratified P(others) PPC")
            axes[1].set_ylabel("Mean others proportion")
            axes[1].set_xticks(x)
            axes[1].set_xticklabels(phase_ppc_df["phase"], rotation=20, ha="right")
            axes[1].legend(loc="best")

            fig.tight_layout()
            fig.savefig(names.path(figures_dir / f"ppc_phase_stratified.{fig_format}"))
            plt.close(fig)

    loo_basic_src = out_dir / f"loo_pit_overview.{fig_format}"
    if loo_basic_src.exists():
        shutil.copy2(loo_basic_src, figures_dir / f"loo_pit_overview.{fig_format}")
    primary_loo_src = out_dir / f"loo_pit_edit_cond_refalt_overview.{fig_format}"
    if primary_loo_src.exists():
        shutil.copy2(
            primary_loo_src,
            figures_dir / f"loo_pit_edit_cond_refalt_overview.{fig_format}",
        )
    if plan.make_full_plots:
        for stem in [
            "loo_pit_alt_marginal_total_overview",
            "loo_pit_other_marginal_total_overview",
            "pareto_k_vs_depth",
        ]:
            src = out_dir / f"{stem}.{fig_format}"
            if src.exists():
                shutil.copy2(src, figures_dir / f"{stem}.{fig_format}")
    primary_pointwise = out_dir / "loo_pit_edit_cond_refalt_pointwise.csv"
    if plan.make_full_plots and primary_pointwise.exists() and df["_group"].nunique() > 1:
        pointwise_plot_df = pd.read_csv(primary_pointwise)
        if {"group", "pareto_k"}.issubset(pointwise_plot_df.columns):
            pointwise_plot_df = pointwise_plot_df.loc[
                pointwise_plot_df["group"].notna()
            ].copy()
        else:
            pointwise_plot_df = pd.DataFrame()
        if not pointwise_plot_df.empty:
            k_vals = pd.to_numeric(pointwise_plot_df["pareto_k"], errors="coerce")
            pointwise_plot_df["pareto_k_gt_0p7"] = k_vals > 0.7
            pointwise_plot_df["pareto_k_gt_1p0"] = k_vals > 1.0
            pareto_by_group = (
                pointwise_plot_df.groupby("group", observed=True)
                .agg(
                    n_points=("pareto_k", "size"),
                    n_pareto_k_gt_0p7=("pareto_k_gt_0p7", "sum"),
                    n_pareto_k_gt_1p0=("pareto_k_gt_1p0", "sum"),
                )
                .reset_index()
            )
            fig, ax = plt.subplots(figsize=(max(7.0, 1.5 * len(pareto_by_group)), 4.5))
            x = np.arange(len(pareto_by_group))
            ax.bar(x - 0.18, pareto_by_group["n_pareto_k_gt_0p7"], width=0.36, label="k > 0.7", color="#F58518")
            ax.bar(x + 0.18, pareto_by_group["n_pareto_k_gt_1p0"], width=0.36, label="k > 1", color="#E45756")
            ax.set_xticks(x)
            ax.set_xticklabels(pareto_by_group["group"], rotation=30, ha="right")
            ax.set_xlabel("Group")
            ax.set_ylabel("Point count")
            ax.set_title("Pareto-k Flags by Group")
            ax.legend(loc="best")
            fig.tight_layout()
            fig.savefig(names.path(figures_dir / f"pareto_k_by_group.{fig_format}"))
            plt.close(fig)
        if {"conditioning_depth", "pareto_k"}.issubset(pointwise_plot_df.columns):
            plot_df = pointwise_plot_df.copy()
            plot_df["pareto_k_plot"] = pd.to_numeric(
                plot_df["pareto_k"], errors="coerce"
            ).replace([np.inf, -np.inf], 1.2)
            plot_df = plot_df.loc[
                np.isfinite(plot_df["conditioning_depth"].to_numpy(dtype=float))
                & np.isfinite(plot_df["pareto_k_plot"].to_numpy(dtype=float))
            ]
            if not plot_df.empty:
                fig, ax = plt.subplots(figsize=(7.5, 4.5))
                ax.scatter(
                    plot_df["conditioning_depth"],
                    plot_df["pareto_k_plot"],
                    s=16,
                    alpha=0.55,
                    color="#4C78A8",
                )
                ax.axhline(0.7, color="#E45756", linestyle="--", linewidth=1.0)
                ax.axhline(1.0, color="#B279A2", linestyle="--", linewidth=1.0)
                ax.set_xlabel("library_depth")
                ax.set_ylabel("Pareto-k (inf shown at 1.2)")
                ax.set_title("Pareto-k vs Library Depth")
                fig.tight_layout()
                fig.savefig(names.path(figures_dir / f"pareto_k_vs_depth.{fig_format}"))
                plt.close(fig)

    if plan.write_full_tables:
        strat_rows: List[Dict[str, Any]] = []

        def _add_strata(name: str, labels: np.ndarray) -> None:
            for level in pd.Series(labels).dropna().astype(str).unique():
                mask = labels.astype(str) == level
                if int(np.sum(mask)) < 2:
                    continue
                for metric_name, obs_values, rep_values in [
                    ("mean_scei", obs_ratio, rep_ratio),
                    ("mean_p_other", obs_other_ratio, rep_other_ratio),
                ]:
                    obs_val = _safe_nanmean_1d(obs_values[mask]) if metric_name == "mean_scei" else float(np.mean(obs_values[mask]))
                    rep_val = _rowwise_masked_nanmean(rep_values, mask) if metric_name == "mean_scei" else rep_values[:, mask].mean(axis=1)
                    _, p_two = _ppc_pvalues(rep_val, obs_val)
                    strat_rows.append(
                        {
                            "ppc_mode": "full",
                            "stratifier": name,
                            "stratum": level,
                            "n_cells": int(np.sum(mask)),
                            "metric": metric_name,
                            "observed": obs_val,
                            "rep_mean": _finite_mean(rep_val),
                            "rep_sd": _finite_sd(rep_val),
                            "ppc_pvalue_two_sided": p_two,
                        }
                    )

        def _qbin(values: np.ndarray, prefix: str) -> np.ndarray:
            q = np.unique(np.nanquantile(values, [0, 0.2, 0.4, 0.6, 0.8, 1]))
            if q.size < 3:
                return np.array([f"{prefix}_all"] * len(values), dtype=object)
            return np.asarray(
                pd.cut(values, bins=q, include_lowest=True, duplicates="drop").astype(str),
                dtype=object,
            )

        _add_strata("group", df["_group"].to_numpy())
        _add_strata("phase", df["_phase"].to_numpy())
        _add_strata("batch", df["_batch"].to_numpy())
        _add_strata("library_depth_bin", _qbin(depth_for_resid, "library_depth"))
        _add_strata("mt_frac_bin", _qbin(mt_frac_vals, "mt_frac"))
        _add_strata("ribo_frac_bin", _qbin(ribo_frac_vals, "ribo_frac"))
        _add_strata("others_burden_bin", _qbin(obs_other_ratio, "others_burden"))
        _add_strata("refalt_depth_bin", _qbin(obs_n, "refalt_depth"))
        stratified_df = pd.DataFrame(strat_rows)
        names.table(stratified_df).to_csv(names.path(out_dir / "ppc_stratified_summary.csv"), index=False)
        if plan.make_full_plots and not stratified_df.empty:
            heat_df = names.table(stratified_df).pivot_table(
                index="stratifier",
                columns="metric",
                values="ppc_pvalue_two_sided",
                aggfunc="mean",
            )
            fig, ax = plt.subplots(figsize=(7.5, max(3.5, 0.45 * len(heat_df))))
            sns.heatmap(
                heat_df,
                annot=True,
                fmt=".2f",
                cmap="vlag",
                vmin=0.0,
                vmax=1.0,
                center=0.5,
                ax=ax,
            )
            ax.set_title("Stratified PPC Mean Two-Sided P-values")
            ax.set_xlabel("Metric")
            ax.set_ylabel("Stratifier")
            fig.tight_layout()
            fig.savefig(names.path(figures_dir / f"ppc_stratified_heatmap.{fig_format}"))
            plt.close(fig)

        quantile_rows = []
        qresid_df = resid_df.copy()
        qresid_df["pit_alt"] = np.mean(rep_alt <= obs_alt[None, :], axis=0)
        qresid_df["quantile_residual_alt"] = stats.norm.ppf(np.clip(qresid_df["pit_alt"], 1e-6, 1 - 1e-6))
        names.table(qresid_df).to_csv(names.path(out_dir / "ppc_quantile_residuals.csv"), index=False)
        for col in ["quantile_residual_alt"]:
            vals = qresid_df[col].to_numpy(dtype=float)
            quantile_rows.append(
                {
                    "metric": col,
                    "mean": _finite_mean(vals),
                    "sd": _finite_sd(vals),
                    "abs_gt2_prop": float(np.mean(np.abs(vals) > 2.0)),
                }
            )
        names.table(pd.DataFrame(quantile_rows)).to_csv(names.path(out_dir / "ppc_quantile_residual_summary.csv"), index=False)
        names.table(pd.DataFrame(
            [
                {
                    "metric": "alt_standardized_residual",
                    "mean": _finite_mean(std_resid),
                    "sd": _finite_sd(std_resid),
                    "abs_gt2_prop": float(np.mean(np.abs(std_resid) > 2.0)),
                }
            ]
        )).to_csv(names.path(out_dir / "ppc_residual_summary.csv"), index=False)

    return PosteriorPredictiveCheckResult(
        summary_df=ppc_df,
        loo_pit=loo_pit_diag,
        loo_pit_alt_marginal_total=loo_pit_alt_marginal_total_diag,
        loo_pit_other_marginal_total=loo_pit_other_marginal_total_diag,
        output_plan=plan,
        invalid_count_log_likelihood=invalid_count_log_likelihood,
    )


def _write_ppc_manifest(
    plan: PpcOutputPlan, out_dir: Path, figures_dir: Path,
    figure_sha256: Optional[Dict[Path, str]] = None,
) -> None:
    hashes = {
        role: {
            path.name: digest for path, digest in (figure_sha256 or {}).items()
            if path.parent == directory.absolute() and not path.is_symlink() and path.is_file()
        }
        for role, directory in (("diagnostics", out_dir), ("figures", figures_dir))
    }
    diagnostics = set(_managed_ppc_table_names()) | hashes["diagnostics"].keys()
    diagnostics.discard("ppc_output_manifest.json")
    manifest = {
        "output_plan": plan.as_dict(),
        "figure_sha256": hashes,
        "diagnostics": sorted(
            path.name
            for path in out_dir.iterdir()
            if path.name in diagnostics and not path.is_symlink() and path.is_file()
        ),
        "figures": sorted(hashes["figures"]),
    }
    with open(out_dir / "ppc_output_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)


def _paired_ppc_summary(observed: np.ndarray, replicated: np.ndarray) -> Dict[str, Any]:
    obs = np.asarray(observed, dtype=float)
    rep = np.asarray(replicated, dtype=float)
    if obs.ndim != 1 or obs.shape != rep.shape:
        raise ValueError("Paired PPC discrepancies must have matching one-dimensional shapes.")
    finite = np.isfinite(obs) & np.isfinite(rep)
    obs, rep = obs[finite], rep[finite]
    n = len(obs)
    p_upper, p_two = _ppc_pvalues(rep, obs)
    return {
        "n_pairs": n,
        "n_missing": int(finite.size - n),
        "n_ties": int(np.count_nonzero(rep == obs)),
        "observed_mean": float(obs.mean()) if n else np.nan,
        "rep_mean": float(rep.mean()) if n else np.nan,
        "ppc_pvalue_upper": p_upper,
        "ppc_pvalue_lower": float(np.mean(rep <= obs)) if n else np.nan,
        "ppc_pvalue_two_sided": p_two,
    }


def _same_cell_discrepancies(
    counts: np.ndarray, depth: np.ndarray, p: np.ndarray, rate_tolerance: float,
) -> Tuple[float, float, float]:
    expected = depth * p
    errors = np.abs((counts - expected) / depth)
    return (
        float(counts.sum()) - float(expected.sum()),
        float(np.mean(errors <= rate_tolerance)),
        float(errors.mean()),
    )


def _same_cell_replicates(
    cell_post: PosteriorCellSummary, *, seed: int, max_samples: int, chunk_size: int,
    rate_tolerance: float = DEFAULT_PPC_RATE_TOLERANCE,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    cells = cell_post.summary_df
    draws = cell_post.draws
    if draws.ndim != 2 or draws.shape[1] != len(cells) or not draws.shape[0]:
        raise ValueError("Cell posterior draws must have shape (draws, cells).")
    if max_samples < 1 or chunk_size < 1:
        raise ValueError("Same-cell PPC requires positive sample and chunk sizes.")
    if not 0 < rate_tolerance < 1:
        raise ValueError("PPC rate tolerance must be strictly between 0 and 1.")
    y = cells["alt"].to_numpy(dtype=np.int64)
    n = cells["n_refalt"].to_numpy(dtype=np.int64)
    informative = n > 0
    if not informative.any() or np.any(y < 0) or np.any(y > n):
        raise ValueError("Same-cell PPC requires 0 <= alt <= ref+alt and at least one positive depth.")

    selection, simulation = np.random.SeedSequence([seed, 439]).spawn(2)
    k = min(max_samples, len(draws))
    indices = np.arange(k) if k == len(draws) else np.sort(
        np.random.default_rng(selection).choice(len(draws), k, replace=False)
    )
    rng = np.random.default_rng(simulation)
    rep = np.empty((k, len(n)), dtype=np.min_scalar_type(int(n.max())))
    avg = np.empty(len(n))
    limits = np.empty((2, len(n)), dtype=np.int64)
    for start in range(0, len(n), chunk_size):
        block = slice(start, min(start + chunk_size, len(n)))
        p = np.ascontiguousarray(draws[indices, block].T)
        if not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
            raise ValueError("Invalid posterior scEI probability in same-cell PPC.")
        simulated = rng.binomial(n[block, None], p)
        rep[:, block] = simulated.T
        avg[block] = simulated.mean(axis=1)
        limits[:, block] = np.quantile(
            simulated, [0.025, 0.975], axis=1, method="inverted_cdf"
        )

    posterior_cols = ["p_edit_mean", "p_edit_sd", "p_edit_hdi_2p5", "p_edit_hdi_97p5"]
    prediction_cols = ["cell_id", "group", "n_refalt", "alt"]
    prediction_cols.extend(key for key in posterior_cols if key in cells)
    predictions = cells[prediction_cols].copy()
    rate_depth = np.where(informative, n, np.nan)
    predictions["obs_scei"] = y / rate_depth
    predictions["rep_alt_mean"] = avg
    predictions["rep_alt_lo_95"], predictions["rep_alt_hi_95"] = limits
    predictions["rep_scei_mean"] = avg / rate_depth
    predictions["rep_scei_lo_95"], predictions["rep_scei_hi_95"] = limits / rate_depth
    predictions["alt_delta"] = avg - y
    predictions["alt_delta_lo_95"], predictions["alt_delta_hi_95"] = limits - y
    predictions["scei_delta"] = (avg - y) / rate_depth
    predictions["scei_delta_lo_95"], predictions["scei_delta_hi_95"] = (limits - y) / rate_depth
    predictions["within_interval_95"] = (y >= limits[0]) & (y <= limits[1])

    if not informative.all():
        y, n = y[informative], n[informative]
        draws, rep = draws[:, informative], rep[:, informative]
    metric_names = (*PPC_PRIMARY_METRICS, "mean_absolute_error")
    obs_stats = np.empty((k, len(metric_names)))
    rep_stats = np.empty_like(obs_stats)
    for i, idx in enumerate(indices):
        obs_stats[i] = _same_cell_discrepancies(y, n, draws[idx], rate_tolerance)
        rep_stats[i] = _same_cell_discrepancies(rep[i], n, draws[idx], rate_tolerance)
    metrics = pd.DataFrame([
        {
            "metric": name,
            "primary": name in PPC_PRIMARY_METRICS,
            **_paired_ppc_summary(obs_stats[:, j], rep_stats[:, j]),
        }
        for j, name in enumerate(metric_names)
    ])
    metrics.loc[metrics.metric == "fraction_within_tolerance", "rate_tolerance"] = rate_tolerance
    return predictions, metrics


def _same_cell_calibration(
    loo: Optional[LooPitDiagnostics], cell_ids: Optional[pd.Series] = None,
) -> Dict[str, Any]:
    row = loo.summary_df.iloc[0] if loo is not None and not loo.summary_df.empty else {}
    ks = float(row.get("ks_stat", np.nan))
    k = float(row.get("pareto_k_max", np.nan))
    incomplete = not np.isfinite(ks) or not np.isfinite(k)
    if cell_ids is not None:
        points = loo.pointwise_df if loo is not None else pd.DataFrame()
        incomplete = incomplete or (
            not {"cell_id", "loo_pit", "pareto_k"}.issubset(points)
            or not np.array_equal(points["cell_id"], cell_ids)
            or not np.isfinite(points[["loo_pit", "pareto_k"]].to_numpy()).all()
        )
    if incomplete or k > 1.0:
        status = "unreliable"
    elif k > 0.7 or ks > 0.15:
        status = "warning"
    else:
        status = "ok"
    return {"loo_status": status, "pareto_k_max": k, "loo_pit_ks": ks,
            "loo_incomplete": incomplete}


def _ppc_metric_status(metric: pd.Series) -> str:
    p = metric.ppc_pvalue_two_sided
    if metric.n_missing or metric.n_pairs < 2 or not 0 <= p <= 1:
        return "unreliable"
    if p < PPC_FAIL_BELOW:
        return "fail"
    if p < PPC_WARN_BELOW:
        return "warning"
    return "ok"


def run_same_cell_ppc(
    cell_post: PosteriorCellSummary, ppc_result: PosteriorPredictiveCheckResult,
    args: argparse.Namespace, out_dir: Path, *, seed: Optional[int] = None,
    max_samples: Optional[int] = None,
) -> pd.Series:
    plan = ppc_result.output_plan
    if plan is None or plan.ppc_target != "same-cell":
        raise ValueError("Expected a same-cell PPC output plan.")
    figures_dir = out_dir.parent / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    seed = args.seed if seed is None else seed
    max_samples = args.ppc_max_samples if max_samples is None else max_samples
    predictions, metrics = _same_cell_replicates(
        cell_post, seed=seed, max_samples=max_samples,
        chunk_size=getattr(args, "ppc_cell_chunk_size", 5000),
        rate_tolerance=plan.ppc_rate_tolerance,
    )
    calibration = _same_cell_calibration(ppc_result.loo_pit, predictions.cell_id)
    indexed = metrics.set_index("metric")
    bias, error = PPC_PRIMARY_METRICS
    bias_status, error_status = (_ppc_metric_status(indexed.loc[key]) for key in PPC_PRIMARY_METRICS)
    primary = [bias_status, error_status]
    flags = [*primary, calibration["loo_status"]]
    if ppc_result.invalid_count_log_likelihood:
        flags.append("unreliable")
        logging.warning("Invalid count log likelihood in PPC draws. Check numerical stability.")
    overall = next(s for s in ("unreliable", "fail", "warning", "ok") if s in flags)
    informative = predictions.n_refalt > 0
    card = pd.Series({
        "target": plan.ppc_target,
        "ppc_mode": plan.ppc_mode,
        "post_hoc": True,
        "n_cells": len(predictions),
        "n_cells_used": int(informative.sum()),
        "n_replicates": min(len(cell_post.draws), max_samples),
        "seed": seed,
        "rate_tolerance": plan.ppc_rate_tolerance,
        "bias_metric": bias,
        "error_metric": error,
        "bias_pvalue": indexed.at[bias, "ppc_pvalue_two_sided"],
        "error_pvalue": indexed.at[error, "ppc_pvalue_two_sided"],
        "fail_below": PPC_FAIL_BELOW,
        "warn_below": PPC_WARN_BELOW,
        "bias_status": bias_status,
        "error_status": error_status,
        **calibration,
        "invalid_count_log_likelihood": ppc_result.invalid_count_log_likelihood,
        "observed_coverage_95": predictions.loc[informative, "within_interval_95"].mean(),
        "n_primary_metrics": len(primary),
        "n_primary_fail": primary.count("fail"),
        "n_primary_warning": primary.count("warning"),
        "overall_status": overall,
        "passed": overall in {"ok", "warning"},
    })
    names = OutputNames.from_args(args)
    names.table(predictions).to_csv(out_dir / "ppc_same_cell_predictions.csv", index=False)
    metrics.to_csv(out_dir / "ppc_same_cell_metrics.csv", index=False)
    card.to_frame().T.to_csv(out_dir / "ppc_scorecard.csv", index=False)
    _write_ppc_manifest(plan, out_dir, figures_dir, ppc_result.figure_sha256)
    logging.info(
        "Same-cell PPC (post hoc) status=%s, count bias p=%.5g, "
        "fraction within %.5g p=%.5g, conditional LOO=%s",
        overall, card.bias_pvalue, card.rate_tolerance, card.error_pvalue, card.loo_status,
    )
    return card


def maybe_downsample_draws(draws: int, max_draws: int, seed: int) -> np.ndarray:
    if draws <= max_draws:
        return np.arange(draws)
    rng = np.random.default_rng(seed)
    return np.sort(rng.choice(np.arange(draws), size=max_draws, replace=False))


def _chainwise_downsample_draw_indices(
    n_chains: int,
    draws_per_chain: int,
    max_draws: int,
    seed: int,
) -> np.ndarray:
    total_draws = n_chains * draws_per_chain
    if max_draws >= total_draws:
        return np.arange(total_draws, dtype=np.int64)
    rng = np.random.default_rng(seed)
    base = max(1, int(max_draws) // max(1, int(n_chains)))
    remainder = max(0, int(max_draws) - base * int(n_chains))
    selected: List[np.ndarray] = []
    for chain in range(int(n_chains)):
        n_take = min(int(draws_per_chain), base + (1 if chain < remainder else 0))
        if n_take <= 0:
            continue
        draws = np.sort(
            rng.choice(np.arange(int(draws_per_chain)), size=n_take, replace=False)
        )
        selected.append(chain * int(draws_per_chain) + draws.astype(np.int64))
    if not selected:
        return np.arange(min(int(max_draws), total_draws), dtype=np.int64)
    return np.sort(np.concatenate(selected).astype(np.int64))


def _target_loglik_reff_array(
    ll_flat: np.ndarray, flat_indices: np.ndarray, n_chains: int, draws_per_chain: int
) -> Optional[np.ndarray]:
    if n_chains <= 1 or draws_per_chain <= 0:
        return None
    ll_arr = np.asarray(ll_flat, dtype=float)
    idx = np.asarray(flat_indices, dtype=np.int64)
    by_chain: List[np.ndarray] = []
    for chain in range(int(n_chains)):
        mask = (idx // int(draws_per_chain)) == chain
        chain_positions = np.where(mask)[0]
        if chain_positions.size == 0:
            return None
        by_chain.append(chain_positions)
    n_draw = min(len(pos) for pos in by_chain)
    if n_draw <= 1:
        return None
    return np.stack([ll_arr[pos[:n_draw], :] for pos in by_chain], axis=0)


def _posterior_draw_indices(
    total_draws: int,
    max_draws: Optional[int],
    seed: int,
    *,
    n_chains: Optional[int] = None,
    draws_per_chain: Optional[int] = None,
    preserve_chain_structure: bool = False,
) -> np.ndarray:
    if max_draws is None:
        return np.arange(total_draws)
    if (
        preserve_chain_structure
        and n_chains is not None
        and draws_per_chain is not None
        and n_chains > 1
        and draws_per_chain > 0
        and total_draws == n_chains * draws_per_chain
    ):
        return _chainwise_downsample_draw_indices(
            n_chains, draws_per_chain, max_draws, seed
        )
    return maybe_downsample_draws(total_draws, max_draws, seed)


def _posterior_selection(
    idata: az.InferenceData,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    args: argparse.Namespace,
    *,
    max_draws: Optional[int] = None,
    seed_offset: int = 0,
    preserve_chain_structure: bool = False,
) -> Tuple[Dict[str, np.ndarray], np.ndarray, int, int]:
    post = flatten_posterior(idata)
    total_draws = next(iter(post.values())).shape[0]
    posterior = az.convert_to_dataset(idata, group="posterior")
    n_chains = int(posterior.sizes.get("chain", 1))
    draws_per_chain = int(
        posterior.sizes.get("draw", max(total_draws // max(n_chains, 1), 1))
    )
    keep = _posterior_draw_indices(
        total_draws,
        max_draws,
        args.seed + seed_offset,
        n_chains=n_chains,
        draws_per_chain=draws_per_chain,
        preserve_chain_structure=preserve_chain_structure,
    )

    return post, keep, n_chains, draws_per_chain


def compute_posterior_dm_components(
    idata: az.InferenceData, df: pd.DataFrame, cov: EncodedCovariates,
    args: argparse.Namespace, *, max_draws: Optional[int] = None,
    seed_offset: int = 0, preserve_chain_structure: bool = False,
) -> Dict[str, np.ndarray]:
    post, keep, n_chains, draws_per_chain = _posterior_selection(
        idata, df, cov, args, max_draws=max_draws, seed_offset=seed_offset,
        preserve_chain_structure=preserve_chain_structure,
    )
    return _posterior_dm_components_for_draws(post, keep, df, cov, args, n_chains, draws_per_chain)


def _posterior_dm_components_for_draws(
    post: Dict[str, np.ndarray], keep: np.ndarray, df: pd.DataFrame,
    cov: EncodedCovariates, args: argparse.Namespace, n_chains: int, draws_per_chain: int,
) -> Dict[str, np.ndarray]:
    eta_edit, eta_other_opt = _posterior_eta_linear_predictors(
        post,
        keep,
        df,
        cov,
        args,
        require_other=True,
    )
    if eta_other_opt is None:
        raise KeyError("eta_other")
    eta_other = eta_other_opt
    log_kappa = _posterior_log_kappa_predictor(post, keep, df, cov)

    p_edit_obs = sigmoid(eta_edit)
    p_other = sigmoid(eta_other)
    p_alt = (1.0 - p_other) * p_edit_obs
    p_ref = (1.0 - p_other) * (1.0 - p_edit_obs)
    p_oth = p_other
    kappa = np.exp(log_kappa)
    alpha_ref, alpha_alt = p_ref, p_alt
    alpha_ref *= kappa
    alpha_ref += args.dm_alpha_offset
    alpha_alt *= kappa
    alpha_alt += args.dm_alpha_offset
    alpha_oth = p_oth * kappa + args.dm_alpha_offset
    alpha = np.stack([alpha_ref, alpha_alt, alpha_oth], axis=-1)
    return {
        "keep": keep,
        "n_chains": n_chains,
        "draws_per_chain": draws_per_chain,
        "alpha": alpha,
        "alpha_ref": alpha_ref,
        "alpha_alt": alpha_alt,
        "alpha_other": alpha_oth,
        "p_edit_obs": p_edit_obs,
        "p_other": p_other,
        "kappa": kappa,
    }


def _posterior_alpha_for_draws(
    post: Dict[str, np.ndarray], keep: np.ndarray, df: pd.DataFrame,
    cov: EncodedCovariates, args: argparse.Namespace,
) -> np.ndarray:
    """Build only alpha for cell sampling, retaining the component arithmetic.

    The public component builder still returns independent component arrays.
    Here component views belong solely to this fresh, private allocation.
    """
    eta_edit, eta_other = _posterior_eta_linear_predictors(
        post, keep, df, cov, args, require_other=True,
    )
    if eta_other is None:
        raise KeyError("eta_other")
    p_edit = sigmoid(eta_edit)
    p_other = sigmoid(eta_other)
    del eta_edit, eta_other
    kappa = np.exp(_posterior_log_kappa_predictor(post, keep, df, cov))
    alpha = np.empty(p_edit.shape + (3,), dtype=float)
    np.subtract(1.0, p_other, out=alpha[..., 0])
    np.multiply(alpha[..., 0], p_edit, out=alpha[..., 1])
    alpha[..., 0] *= 1.0 - p_edit
    alpha[..., 2] = p_other
    alpha *= kappa[..., None]
    alpha += args.dm_alpha_offset
    return alpha


def _conditional_scei_expectation_from_components(
    comp: Dict[str, np.ndarray],
    df: pd.DataFrame,
) -> Tuple[np.ndarray, np.ndarray]:
    ref = df["ref"].to_numpy(dtype=float)[None, :]
    alt = df["alt"].to_numpy(dtype=float)[None, :]
    # Exact conditional expectation under theta_i | y_i, alpha_i ~ Dirichlet(alpha_i + y_i).
    scei_condexp = (comp["alpha_alt"] + alt) / np.maximum(
        comp["alpha_ref"] + comp["alpha_alt"] + ref + alt, EPS
    )
    global_mean_draw = np.mean(scei_condexp, axis=1)
    return global_mean_draw, scei_condexp


def _reshape_kept_draws_to_chain_matrix(
    pooled_draws: np.ndarray,
    keep: np.ndarray,
    n_chains: int,
    draws_per_chain: int,
) -> np.ndarray:
    pooled = np.asarray(pooled_draws, dtype=float).ravel()
    keep_arr = np.asarray(keep, dtype=np.int64).ravel()
    if pooled.shape[0] != keep_arr.shape[0]:
        raise ValueError("Shape mismatch between pooled draws and keep indices.")
    if n_chains <= 1 or draws_per_chain <= 0:
        return pooled[None, :]

    per_chain_draws: List[np.ndarray] = []
    for chain_idx in range(n_chains):
        chain_mask = (keep_arr // draws_per_chain) == chain_idx
        chain_keep = keep_arr[chain_mask] % draws_per_chain
        chain_vals = pooled[chain_mask]
        if chain_vals.size == 0:
            continue
        order = np.argsort(chain_keep)
        per_chain_draws.append(chain_vals[order])

    if len(per_chain_draws) <= 1:
        return pooled[None, :]
    chain_len = min(v.size for v in per_chain_draws)
    if chain_len <= 0:
        return pooled[None, :]
    return np.vstack([v[:chain_len] for v in per_chain_draws])


def compute_conditional_scei_expectation_draws_chain_aware(
    idata: az.InferenceData,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    args: argparse.Namespace,
    *,
    max_draws: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    # Legacy non-chain-aware scEI wrapper was removed as dead code; this is the active path.
    comp = compute_posterior_dm_components(
        idata,
        df,
        cov,
        args,
        max_draws=max_draws,
        seed_offset=101,
        preserve_chain_structure=True,
    )
    global_mean_draw, scei_condexp = _conditional_scei_expectation_from_components(
        comp, df
    )
    global_mean_chain_draws = _reshape_kept_draws_to_chain_matrix(
        pooled_draws=global_mean_draw,
        keep=comp["keep"],
        n_chains=int(comp["n_chains"]),
        draws_per_chain=int(comp["draws_per_chain"]),
    )
    return global_mean_draw, scei_condexp, global_mean_chain_draws


def compute_conditional_cei_expectation_draws_chain_aware(
    idata: az.InferenceData,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    args: argparse.Namespace,
    *,
    max_draws: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deprecated pre-0.4.3 API; scheduled for removal in 0.4.4."""
    warnings.warn("Use compute_conditional_scei_expectation_draws_chain_aware; "
                  "the old name will be removed in 0.4.4", DeprecationWarning, stacklevel=2)
    return compute_conditional_scei_expectation_draws_chain_aware(
        idata, df, cov, args, max_draws=max_draws
    )


def _mcse_mean_from_draws(draws: np.ndarray) -> float:
    draws_arr = np.asarray(draws, dtype=float)
    if draws_arr.ndim == 1:
        draws_arr = draws_arr[None, :]
    elif draws_arr.ndim != 2:
        draws_arr = draws_arr.reshape((1, -1))
    if draws_arr.size == 0 or draws_arr.shape[1] <= 0:
        return np.nan
    arr = xr.DataArray(draws_arr, dims=("chain", "draw"))
    mcse = az.mcse(arr, method="mean")
    if isinstance(mcse, xr.Dataset):
        mcse = mcse.to_array().squeeze()
    return float(np.asarray(mcse).ravel()[0])


def _ess_mean_from_draws(draws: np.ndarray) -> float:
    draws_arr = np.asarray(draws, dtype=float)
    if draws_arr.ndim == 1:
        draws_arr = draws_arr[None, :]
    elif draws_arr.ndim != 2:
        draws_arr = draws_arr.reshape((1, -1))
    if draws_arr.size == 0 or draws_arr.shape[1] <= 0:
        return np.nan
    arr = xr.DataArray(draws_arr, dims=("chain", "draw"))
    ess = az.ess(arr, method="mean")
    if isinstance(ess, xr.Dataset):
        ess = ess.to_array().squeeze()
    return float(np.asarray(ess).ravel()[0])


def _jax_chunk_size_for_cell_sampling(n_cells: int, keep_n: int) -> int:
    if n_cells <= 0:
        return 1
    target_draw_cell_pairs = 4_000_000
    chunk_size = max(1, target_draw_cell_pairs // n_cells)
    return int(min(keep_n, chunk_size))


def _sample_cell_compositions_one(key: Any, alpha: Any) -> Tuple[Any, Any]:
    theta = jax.random.dirichlet(key, alpha)
    theta = theta / jnp.maximum(jnp.sum(theta, axis=-1, keepdims=True), EPS)
    p_other = jnp.clip(theta[:, 2], 0.0, 1.0)
    p_edit = jnp.clip(theta[:, 1] / jnp.maximum(theta[:, 0] + theta[:, 1], EPS), 0.0, 1.0)
    return p_edit, p_other


_sample_cell_compositions = (
    jax.jit(jax.vmap(_sample_cell_compositions_one, in_axes=(0, 0)))
    if jax is not None else None
)


def compute_cell_posterior_draws(
    idata: az.InferenceData,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    args: argparse.Namespace,
) -> PosteriorCellSummary:
    if jax is None or jnp is None:
        raise ImportError(
            "JAX is required for compute_cell_posterior_draws in this script. "
            "Please install jax/jaxlib (or use an environment with NumPyro support)."
        )

    n_cells = len(df)
    counts = df[["ref", "alt", "others"]].to_numpy(dtype=float)
    post, keep, n_chains, draws_per_chain = _posterior_selection(
        idata, df, cov, args, max_draws=args.cell_posterior_draws, seed_offset=17,
    )
    logging.info(
        "Sampling exact posterior cell compositions with JAX from theta | y, alpha ~ Dirichlet(alpha + y)."
    )
    keep_n = len(keep)
    if keep_n == 0:
        raise ValueError("No posterior draws available for cell sampling.")
    chunk_size = _jax_chunk_size_for_cell_sampling(n_cells=n_cells, keep_n=keep_n)
    keys = jax.random.split(jax.random.PRNGKey(args.seed + 17), keep_n)
    p_edit = np.empty((keep_n, n_cells), dtype=float)
    p_other = np.empty_like(p_edit)
    for start in range(0, keep_n, chunk_size):
        stop = min(start + chunk_size, keep_n)
        alpha_post = _posterior_alpha_for_draws(
            post, keep[start:stop], df, cov, args,
        )
        alpha_post += counts[None, :, :]
        # Transfer only this draw block, and release it before the next block.
        p_edit_chunk, p_other_chunk = _sample_cell_compositions(
            keys[start:stop], jnp.asarray(alpha_post, dtype=jnp.float64),
        )
        p_edit[start:stop] = np.asarray(p_edit_chunk, dtype=float)
        p_other[start:stop] = np.asarray(p_other_chunk, dtype=float)
        del alpha_post, p_edit_chunk, p_other_chunk

    hdi = _compute_hdi_columns(p_edit, mass=0.95)
    hdi_other = _compute_hdi_columns(p_other, mass=0.95)
    cell_summary = pd.DataFrame(
        {
            "cell_id": df["cell_id"].to_numpy(),
            "group": df["_group"].to_numpy(),
            "batch": df["_batch"].to_numpy(),
            "ref": df["ref"].to_numpy(),
            "alt": df["alt"].to_numpy(),
            "others": df["others"].to_numpy(),
            "n_refalt": df["n_refalt"].to_numpy(),
            "n_total": df["n_total"].to_numpy(),
            "p_edit_mean": p_edit.mean(axis=0),
            "p_edit_median": np.median(p_edit, axis=0),
            "p_edit_sd": p_edit.std(axis=0),
            "p_edit_hdi_2p5": hdi[:, 0],
            "p_edit_hdi_97p5": hdi[:, 1],
            "p_other_mean": p_other.mean(axis=0),
            "p_other_median": np.median(p_other, axis=0),
            "p_other_sd": p_other.std(axis=0),
            "p_other_hdi_2p5": hdi_other[:, 0],
            "p_other_hdi_97p5": hdi_other[:, 1],
        }
    )
    return PosteriorCellSummary(
        draws=p_edit, p_other_draws=p_other, summary_df=cell_summary
    )


def compute_within_group_sd(draws: np.ndarray, groups: np.ndarray) -> float:
    labels = pd.unique(groups)
    pooled_num = np.zeros(draws.shape[0], dtype=float)
    pooled_den = 0
    for g in labels:
        idx = np.where(groups == g)[0]
        if idx.size <= 1:
            continue
        x = draws[:, idx]
        gm = x.mean(axis=1, keepdims=True)
        pooled_num += ((x - gm) ** 2).sum(axis=1)
        pooled_den += idx.size - 1

    if pooled_den <= 0:
        if draws.shape[1] <= 1:
            return 0.0
        sd = np.std(draws, axis=1, ddof=1)
        return float(np.mean(sd))
    sd = np.sqrt(pooled_num / pooled_den)
    return float(np.mean(sd))


def compute_between_group_sd(draws: np.ndarray, groups: np.ndarray) -> float:
    labels = pd.unique(groups)
    if len(labels) <= 1:
        return 0.0
    group_means = []
    for g in labels:
        idx = np.where(groups == g)[0]
        group_means.append(draws[:, idx].mean(axis=1))
    group_means_arr = np.column_stack(group_means)
    sd = np.std(group_means_arr, axis=1, ddof=0)
    return float(np.mean(sd))


def resolve_rope_bounds(
    args: argparse.Namespace,
    p_edit_draws: np.ndarray,
    groups: np.ndarray,
) -> Tuple[float, float, str]:
    manual_bounds_provided = (args.rope_low is not None) or (args.rope_high is not None)
    mode = args.rope_mode
    if manual_bounds_provided and mode == "adaptive":
        mode = "manual"

    if mode == "manual":
        if args.rope_low is None or args.rope_high is None:
            raise ValueError("Manual ROPE requires both --rope_low and --rope_high.")
        return float(args.rope_low), float(args.rope_high), "manual"

    within_sd = compute_within_group_sd(p_edit_draws, groups)
    if within_sd < 1e-6:
        between_sd = compute_between_group_sd(p_edit_draws, groups)
        half_width = max(args.rope_sd_fraction * between_sd, args.rope_min_halfwidth)
        logging.warning(
            "Posterior within-group SD is near zero. Falling back to between-group SD (%.6f) for adaptive ROPE.",
            between_sd,
        )
        return (
            -half_width,
            half_width,
            f"adaptive_posterior_between(+/-{args.rope_sd_fraction:.3f}*SD_between)",
        )
    half_width = max(args.rope_sd_fraction * within_sd, args.rope_min_halfwidth)
    return (
        -half_width,
        half_width,
        f"adaptive_posterior_within(+/-{args.rope_sd_fraction:.3f}*SD_within)",
    )


def summarize_group_draws(
    group_draws: np.ndarray,
    group_labels: Sequence[str],
    group_counts: Sequence[int],
    rope_low: float,
    rope_high: float,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    group_means: Dict[str, np.ndarray] = {}
    group_rows = []
    for label, n_cells, g_draw in zip(group_labels, group_counts, group_draws.T):
        label_str = str(label)
        group_means[label_str] = np.asarray(g_draw, dtype=float)
        hdi = _compute_hdi_1d(g_draw, mass=0.95)
        group_rows.append(
            {
                "group": label_str,
                "n_cells": int(n_cells),
                "p_edit_mean": float(np.mean(g_draw)),
                "p_edit_median": float(np.median(g_draw)),
                "p_edit_sd": float(np.std(g_draw)),
                "hdi_2p5": hdi[0],
                "hdi_97p5": hdi[1],
            }
        )

    contrast_rows = []
    for a, b in itertools.combinations(sorted(group_means.keys()), 2):
        delta = group_means[a] - group_means[b]
        hdi = _compute_hdi_1d(delta, mass=0.95)
        p_gt0 = float(np.mean(delta > 0))
        pdirection = float(max(np.mean(delta > 0), np.mean(delta < 0)))
        p_in_rope = float(np.mean((delta >= rope_low) & (delta <= rope_high)))

        hdi_len = max(hdi[1] - hdi[0], 1e-12)
        overlap = max(0.0, min(hdi[1], rope_high) - max(hdi[0], rope_low))
        rope_overlap_pct = 100.0 * overlap / hdi_len

        contrast_rows.append(
            {
                "group_a": a,
                "group_b": b,
                "delta_mean": float(np.mean(delta)),
                "delta_median": float(np.median(delta)),
                "delta_sd": float(np.std(delta)),
                "hdi_2p5": hdi[0],
                "hdi_97p5": hdi[1],
                "P_delta_gt_0": p_gt0,
                "pd": pdirection,
                "P_in_ROPE": p_in_rope,
                "ROPE_overlap_pct_of_HDI": rope_overlap_pct,
            }
        )

    return pd.DataFrame(group_rows), pd.DataFrame(contrast_rows)


def summarize_group_effects(
    p_edit_draws: np.ndarray,
    groups: np.ndarray,
    rope_low: float,
    rope_high: float,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    labels = pd.unique(groups)
    group_counts = [int(np.sum(groups == g)) for g in labels]
    group_draws = np.column_stack(
        [p_edit_draws[:, np.where(groups == g)[0]].mean(axis=1) for g in labels]
    )
    summary_df, contrast_df = summarize_group_draws(
        group_draws, [str(g) for g in labels], group_counts, rope_low, rope_high
    )
    summary_df["estimand"] = "observed_mix_latent_cell_scei_mean"
    summary_df["marginalization"] = "none_observed_group_mix"
    contrast_df["estimand"] = "observed_mix_latent_cell_scei_delta"
    contrast_df["marginalization"] = "none_observed_group_mix"
    return summary_df, contrast_df


def summarize_group_effects_from_model(
    idata: az.InferenceData,
    cov: EncodedCovariates,
    df: pd.DataFrame,
    args: argparse.Namespace,
    rope_low: float,
    rope_high: float,
) -> Optional[GroupEffectSummary]:
    if not cov.has_group:
        return None

    post = flatten_posterior(idata)
    needed = {"eta_edit_intercept", "edit_group_effect"}
    if not needed.issubset(set(post)):
        return None

    group_labels = np.array(cov.group_labels)
    support_rows = [
        {
            "group": str(g_label),
            "n_cells": int(np.sum(cov.group_idx == g_idx)),
            "supported_in_data": int(np.any(cov.group_idx == g_idx)),
        }
        for g_idx, g_label in enumerate(cov.group_labels)
    ]
    support_df = pd.DataFrame(support_rows)
    if not support_df.empty:
        support_summary = (
            support_df.groupby("group", as_index=False)
            .agg(
                n_supported_group=("supported_in_data", "sum"),
                n_group_total=("supported_in_data", "count"),
                n_cells=("n_cells", "sum"),
            )
            .reset_index(drop=True)
        )
        support_summary["support_coverage"] = support_summary[
            "n_supported_group"
        ] / np.maximum(support_summary["n_group_total"], 1)
    else:
        support_summary = pd.DataFrame(
            {
                "group": np.asarray(cov.group_labels, dtype=object),
                "n_supported_group": np.nan,
                "n_group_total": np.nan,
                "n_cells": np.nan,
                "support_coverage": np.nan,
            }
        )
    group_draws = sigmoid(
        np.asarray(post["eta_edit_intercept"], dtype=float)[
        :, None
        ]
        + np.asarray(post["edit_group_effect"], dtype=float)
    )
    method = (
        "model_based_group_effect: sigmoid(eta_edit_intercept + edit_group_effect) "
        "from the fixed V02 eta_edit structure."
    )

    group_counts = [int(np.sum(cov.group_idx == gi)) for gi in range(len(group_labels))]
    group_summary_df, contrast_df = summarize_group_draws(
        group_draws, group_labels, group_counts, rope_low, rope_high
    )
    group_summary_df["estimand"] = "model_based_standardized_scei_mean"
    group_summary_df["marginalization"] = "none_v02_edit_group_only"
    contrast_df["estimand"] = "model_based_standardized_scei_delta"
    contrast_df["marginalization"] = "none_v02_edit_group_only"
    if not support_summary.empty:
        group_summary_df = group_summary_df.merge(
            support_summary, on="group", how="left"
        )
    return GroupEffectSummary(
        group_draws=group_draws,
        summary_df=group_summary_df,
        contrast_df=contrast_df,
        method=method,
        batch_weight_df=None,
        phase_weight_df=None,
        depth_weight_df=None,
        support_df=support_df,
        support_summary_df=support_summary,
    )


def _extract_ppc_stat(ppc_df: pd.DataFrame, statistic: str) -> float:
    row = ppc_df.loc[ppc_df["statistic"] == statistic, "observed"]
    if row.empty:
        return np.nan
    return float(row.iloc[0])


def _extract_ppc_pvalue(ppc_df: pd.DataFrame, statistic: str) -> float:
    row = ppc_df.loc[ppc_df["statistic"] == statistic, "ppc_pvalue_two_sided"]
    if row.empty:
        return np.nan
    return float(row.iloc[0])


def _loo_pit_summary_to_metrics(
    diag: Optional[LooPitDiagnostics], prefix: str
) -> Dict[str, Any]:
    if diag is None or diag.summary_df.empty:
        return {}
    loo_row = diag.summary_df.iloc[0]
    return {
        f"{prefix}_mean": float(loo_row["mean"]),
        f"{prefix}_var": float(loo_row["var"]),
        f"{prefix}_ks_stat": float(loo_row["ks_stat"]),
        f"{prefix}_ks_pvalue": float(loo_row["ks_pvalue"]),
        f"{prefix}_boundary_excess": float(loo_row["boundary_excess"]),
        f"{prefix}_max_abs_delta_ecdf": float(loo_row["max_abs_delta_ecdf"]),
        f"{prefix}_pareto_k_mean": float(loo_row["pareto_k_mean"]),
        f"{prefix}_pareto_k_max": float(loo_row["pareto_k_max"]),
        f"{prefix}_pareto_k_gt_0p7_fraction": float(loo_row["frac_pareto_k_gt_0p7"]),
    }


def _sensitivity_parameter_specs(args: argparse.Namespace) -> List[Dict[str, Any]]:
    specs: List[Dict[str, Any]] = []

    def add_prob_mean(name: str, label: str) -> None:
        baseline = float(getattr(args, name))
        delta = min(0.2, max(0.02, 0.5 * min(baseline, 1.0 - baseline)))
        values = sorted(
            {
                round(max(1e-4, baseline - delta), 6),
                baseline,
                round(min(1.0 - 1e-4, baseline + delta), 6),
            }
        )
        specs.append(
            {"parameter": name, "label": label, "baseline": baseline, "values": values}
        )

    def add_scale(name: str, label: str) -> None:
        baseline = float(getattr(args, name))
        # Keep the exact baseline even when 1.0 is absent from the requested scales.
        # Retain the established rounding of perturbations, but never round a
        # positive SD down to zero or round the baseline itself.
        values = sorted(
            {baseline} | {
                (baseline if factor == 1.0 else
                 round(baseline * factor, 6) or baseline * factor)
                for factor in args.sensitivity_scales
                if baseline * factor > 0
            }
        )
        specs.append(
            {"parameter": name, "label": label, "baseline": baseline, "values": values}
        )

    def add_shift(name: str, label: str, width: float) -> None:
        baseline = float(getattr(args, name))
        values = sorted(
            {round(baseline - width, 6), baseline, round(baseline + width, 6)}
        )
        specs.append(
            {"parameter": name, "label": label, "baseline": baseline, "values": values}
        )

    add_prob_mean("prior_edit_mean", "edit prior mean")
    add_scale("prior_edit_sd", "edit prior sd")
    add_prob_mean("prior_other_mean", "other prior mean")
    add_scale("prior_other_sd", "other prior sd")
    add_shift("eta_other_mt_prior_mean", "eta_other mt_frac prior mean", width=0.3)
    add_scale("eta_other_mt_prior_sd", "eta_other mt_frac prior sd")
    add_shift("eta_other_ribo_prior_mean", "eta_other ribo_frac prior mean", width=0.3)
    add_scale("eta_other_ribo_prior_sd", "eta_other ribo_frac prior sd")
    add_scale("eta_phase_prior_sd", "eta phase prior sd")
    add_shift("kappa_log_intercept_prior_mean", "kappa intercept prior mean", width=1.0)
    add_scale("kappa_log_intercept_prior_sd", "kappa intercept prior sd")
    add_shift(
        "kappa_log_library_depth_slope_prior_mean",
        "kappa library depth slope prior mean",
        width=0.5,
    )
    add_scale(
        "kappa_log_library_depth_slope_prior_sd", "kappa library depth slope prior sd"
    )
    if args.other_batch_random:
        add_scale("other_batch_prior_sd", "eta_other batch prior sd")
    return specs


def _extract_convergence_screen_metrics(idata: az.InferenceData) -> Dict[str, Any]:
    summary = (
        az.summary(idata, round_to=4)
        .reset_index()
        .rename(columns={"index": "parameter"})
    )
    rhat = summary.get("r_hat", pd.Series(dtype=float)).astype(float)
    ess_bulk = summary.get("ess_bulk", pd.Series(dtype=float)).astype(float)
    ess_tail = summary.get("ess_tail", pd.Series(dtype=float)).astype(float)
    return {
        "n_convergence_warnings": int(
            ((rhat > 1.01) | (ess_bulk < 400) | (ess_tail < 200)).fillna(False).sum()
        ),
        "rhat_max": float(rhat.max()) if not rhat.empty else np.nan,
        "n_rhat_gt_1p01": int((rhat > 1.01).fillna(False).sum())
        if not rhat.empty
        else 0,
        "ess_bulk_min": float(ess_bulk.min()) if not ess_bulk.empty else np.nan,
        "n_ess_bulk_lt_400": int((ess_bulk < 400).fillna(False).sum())
        if not ess_bulk.empty
        else 0,
        "ess_tail_min": float(ess_tail.min()) if not ess_tail.empty else np.nan,
        "n_ess_tail_lt_200": int((ess_tail < 200).fillna(False).sum())
        if not ess_tail.empty
        else 0,
    }


def _extract_loo_pareto_screen_metrics(idata: az.InferenceData) -> Dict[str, Any]:
    reff = _compute_psis_reff(idata)
    loo_res = az.loo(idata, pointwise=True, var_name="counts_obs", reff=reff)
    pareto_k = np.asarray(loo_res.pareto_k, dtype=float).ravel()
    finite_k = pareto_k[np.isfinite(pareto_k)]
    return {
        "reff": float(reff),
        "elpd_loo": float(getattr(loo_res, "elpd_loo", np.nan)),
        "elpd_loo_se": float(getattr(loo_res, "se", np.nan)),
        "p_loo": float(getattr(loo_res, "p_loo", np.nan)),
        "good_k_threshold": float(getattr(loo_res, "good_k", np.nan)),
        "pareto_k_mean": float(np.mean(finite_k)) if finite_k.size else np.nan,
        "pareto_k_max": float(np.max(finite_k)) if finite_k.size else np.nan,
        "n_pareto_k_gt_0p5": int(np.sum(finite_k > 0.5)),
        "n_pareto_k_gt_0p7": int(np.sum(finite_k > 0.7)),
        "n_pareto_k_gt_1p0": int(np.sum(finite_k > 1.0)),
        "frac_pareto_k_gt_0p7": float(np.mean(finite_k > 0.7))
        if finite_k.size
        else np.nan,
    }


def _screening_row_from_idata(
    idata: az.InferenceData,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    sens_args: argparse.Namespace,
    spec: Dict[str, Any],
    value: float,
) -> Dict[str, Any]:
    global_screen_draws, _, global_screen_chain_draws = (
        compute_conditional_scei_expectation_draws_chain_aware(
            idata,
            df,
            cov,
            sens_args,
            max_draws=min(
                sens_args.cell_posterior_draws,
                sens_args.sensitivity_draws * sens_args.chains,
            ),
        )
    )
    hdi = _compute_hdi_1d(global_screen_draws)
    row: Dict[str, Any] = {
        "parameter": spec["parameter"],
        "parameter_label": spec["label"],
        "baseline_value": float(spec["baseline"]),
        "test_value": float(value),
        "delta_from_baseline": float(value - spec["baseline"]),
        "is_baseline": bool(value == spec["baseline"]),
        "global_mean_p_edit_screen": float(np.mean(global_screen_draws)),
        "global_mean_p_edit_screen_sd": float(np.std(global_screen_draws)),
        "global_mean_p_edit_screen_hdi_2p5": hdi[0],
        "global_mean_p_edit_screen_hdi_97p5": hdi[1],
        "global_mean_p_edit_screen_mcse": _mcse_mean_from_draws(
            global_screen_chain_draws
        ),
        "global_mean_p_edit_screen_ess": _ess_mean_from_draws(
            global_screen_chain_draws
        ),
    }
    row.update(_extract_convergence_screen_metrics(idata))
    row.update(_extract_loo_pareto_screen_metrics(idata))
    return row


def _sanitize_sensitivity_run_label(parameter: str, value: float) -> str:
    return f"{parameter}_{str(value).replace('.', 'p').replace('-', 'm')}"


def _sensitivity_delta_threshold(n_cells: int) -> float:
    return max(0.02, 1.0 / max(int(n_cells), 1))


def _append_promotion_reason(reasons: List[str], reason: str) -> None:
    if reason not in reasons:
        reasons.append(reason)


def _promote_top_shift_with_ties(
    group_df: pd.DataFrame, out_reasons: Dict[str, List[str]]
) -> None:
    nonbaseline = group_df.loc[
        ~group_df["is_baseline"]
        & np.isfinite(group_df["abs_delta_global_mean_p_edit_screen"])
    ].copy()
    if nonbaseline.empty:
        return
    top_idx = nonbaseline["abs_delta_global_mean_p_edit_screen"].idxmax()
    top_row = nonbaseline.loc[top_idx]
    top_label = str(top_row["run_label"])
    _append_promotion_reason(out_reasons[top_label], "largest_abs_mean_shift")
    top_abs = float(top_row["abs_delta_global_mean_p_edit_screen"])
    top_mcse = float(top_row.get("delta_global_mean_p_edit_screen_mcse", np.nan))
    for _, row in nonbaseline.iterrows():
        label = str(row["run_label"])
        if label == top_label:
            continue
        diff = abs(float(row["abs_delta_global_mean_p_edit_screen"]) - top_abs)
        combined_mcse = math.sqrt(
            max(top_mcse, 0.0) ** 2
            + max(float(row.get("delta_global_mean_p_edit_screen_mcse", np.nan)), 0.0)
            ** 2
        )
        if np.isfinite(combined_mcse) and diff <= 2.0 * combined_mcse:
            _append_promotion_reason(
                out_reasons[label], "largest_abs_mean_shift_mcse_tie"
            )


def _select_sensitivity_pass2_candidates(
    pass1_df: pd.DataFrame, n_cells: int
) -> pd.DataFrame:
    if pass1_df.empty:
        return pass1_df
    df = pass1_df.copy()
    out_reasons: Dict[str, List[str]] = {
        str(label): [] for label in df["run_label"].tolist()
    }

    baseline_rows = df.loc[df["is_baseline"]].copy()
    for label in baseline_rows["run_label"].tolist():
        _append_promotion_reason(out_reasons[str(label)], "baseline")

    baseline_by_param = (
        baseline_rows.drop_duplicates("parameter").set_index("parameter")
        if not baseline_rows.empty
        else pd.DataFrame()
    )

    for parameter, group_df in df.groupby("parameter", observed=True):
        _promote_top_shift_with_ties(group_df, out_reasons)
        baseline_frac = np.nan
        baseline_kmax = np.nan
        if not baseline_by_param.empty and parameter in baseline_by_param.index:
            baseline_frac = float(
                baseline_by_param.loc[parameter, "frac_pareto_k_gt_0p7"]
            )
            baseline_kmax = float(baseline_by_param.loc[parameter, "pareto_k_max"])
        frac_threshold = _sensitivity_delta_threshold(n_cells)
        for _, row in group_df.iterrows():
            label = str(row["run_label"])
            if (
                int(row.get("n_rhat_gt_1p01", 0)) > 0
                or int(row.get("n_ess_bulk_lt_400", 0)) > 0
                or int(row.get("n_ess_tail_lt_200", 0)) > 0
            ):
                _append_promotion_reason(out_reasons[label], "convergence_red_flag")
            pareto_k_max = float(row.get("pareto_k_max", np.nan))
            if np.isfinite(pareto_k_max):
                if pareto_k_max > 0.7:
                    _append_promotion_reason(out_reasons[label], "pareto_k_max_gt_0p7")
                if np.isfinite(baseline_kmax) and baseline_kmax <= 0.7 < pareto_k_max:
                    _append_promotion_reason(
                        out_reasons[label], "pareto_k_max_crossed_0p7"
                    )
                if np.isfinite(baseline_kmax) and baseline_kmax <= 1.0 < pareto_k_max:
                    _append_promotion_reason(
                        out_reasons[label], "pareto_k_max_crossed_1p0"
                    )
            frac_bad = float(row.get("frac_pareto_k_gt_0p7", np.nan))
            if (
                np.isfinite(frac_bad)
                and np.isfinite(baseline_frac)
                and (frac_bad - baseline_frac) > frac_threshold
            ):
                _append_promotion_reason(
                    out_reasons[label], "pareto_k_fraction_increase"
                )

    df["promotion_reasons"] = [
        ";".join(out_reasons[str(label)]) for label in df["run_label"].tolist()
    ]
    df["promote_to_pass2"] = df["promotion_reasons"].astype(str).str.len() > 0
    return df


def _plot_sensitivity_pass1_screen(
    pass1_df: pd.DataFrame, out_dir: Path, fig_format: str, output_names: str = "scei"
) -> None:
    names = OutputNames(output_names)
    if pass1_df.empty:
        return
    fig, axes = plt.subplots(2, 1, figsize=(10.0, 8.0), sharex=False)
    plot_df = pass1_df.copy()
    plot_df["x_label"] = plot_df["parameter"] + "=" + plot_df["test_value"].astype(str)
    x = np.arange(len(plot_df))
    axes[0].errorbar(
        x,
        plot_df["delta_global_mean_p_edit_screen"],
        yerr=plot_df["delta_global_mean_p_edit_screen_mcse"],
        fmt="o",
        color="#4C78A8",
        ecolor="#9ECAE1",
        elinewidth=1.1,
        capsize=2,
    )
    axes[0].axhline(0.0, color="black", linewidth=1.0)
    axes[0].set_ylabel(names.text("Delta global scEI mean\n(screening)"))
    axes[0].set_title(names.text("Pass 1 screening: conditional-mean scEI shifts"))

    axes[1].plot(
        x, plot_df["pareto_k_max"], marker="o", color="#E45756", label="Pareto-k max"
    )
    axes[1].plot(
        x,
        plot_df["frac_pareto_k_gt_0p7"],
        marker="o",
        color="#54A24B",
        label="Frac Pareto-k > 0.7",
    )
    axes[1].axhline(0.7, color="#E45756", linestyle="--", linewidth=1.0)
    axes[1].set_ylabel("Pass 1 predictive stability")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(plot_df["x_label"], rotation=45, ha="right")
    axes[1].legend(loc="best")
    axes[1].set_title("Pass 1 screening: Pareto-k summaries")

    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"pass1_screening_overview.{fig_format}"))
    plt.close(fig)


def _collect_pass2_sensitivity_row(
    spec: Dict[str, Any],
    value: float,
    warning_df: pd.DataFrame,
    ppc_result: PosteriorPredictiveCheckResult,
    cell_post: PosteriorCellSummary,
) -> Dict[str, Any]:
    global_draw = cell_post.draws.mean(axis=1)
    global_hdi = _compute_hdi_1d(global_draw)
    row: Dict[str, Any] = {
        "parameter": spec["parameter"],
        "parameter_label": spec["label"],
        "baseline_value": float(spec["baseline"]),
        "test_value": float(value),
        "delta_from_baseline": float(value - spec["baseline"]),
        "run_label": _sanitize_sensitivity_run_label(spec["parameter"], value),
        "global_mean_p_edit": float(np.mean(global_draw)),
        "global_hdi_2p5": global_hdi[0],
        "global_hdi_97p5": global_hdi[1],
        "n_convergence_warnings": int(len(warning_df)),
    }
    if ppc_result.scorecard is not None:
        for key in ("bias_pvalue", "error_pvalue", "overall_status", "passed"):
            row[f"ppc_{key}"] = ppc_result.scorecard[key]
    ppc_df = ppc_result.summary_df
    row.update(
        {
            "ppc_zero_prop": _extract_ppc_stat(ppc_df, "zero_prop"),
            "ppc_zero_prop_pvalue": _extract_ppc_pvalue(ppc_df, "zero_prop"),
            "ppc_low_depth_mean_ratio": _extract_ppc_stat(
                ppc_df, "low_depth_mean_ratio"
            ),
            "ppc_low_depth_mean_ratio_pvalue": _extract_ppc_pvalue(
                ppc_df, "low_depth_mean_ratio"
            ),
            "ppc_low_depth_mean_other_ratio": _extract_ppc_stat(
                ppc_df, "low_depth_mean_other_ratio"
            ),
            "ppc_low_depth_mean_other_ratio_pvalue": _extract_ppc_pvalue(
                ppc_df, "low_depth_mean_other_ratio"
            ),
            "ppc_mean_other_ratio": _extract_ppc_stat(ppc_df, "mean_other_ratio"),
            "ppc_mean_other_ratio_pvalue": _extract_ppc_pvalue(
                ppc_df, "mean_other_ratio"
            ),
            "ppc_edit_other_spearman": _extract_ppc_stat(ppc_df, "edit_other_spearman"),
            "ppc_edit_other_spearman_pvalue": _extract_ppc_pvalue(
                ppc_df, "edit_other_spearman"
            ),
            "ppc_std_residual_abs_gt2": _extract_ppc_stat(
                ppc_df, "std_residual_abs_gt2"
            ),
            "ppc_deviance_target": _extract_ppc_stat(ppc_df, "deviance_target"),
            "ppc_deviance_target_pvalue": _extract_ppc_pvalue(
                ppc_df, "deviance_target"
            ),
        }
    )
    row.update(
        _loo_pit_summary_to_metrics(ppc_result.loo_pit, "loo_pit_edit_cond_refalt")
    )
    row.update(
        _loo_pit_summary_to_metrics(
            ppc_result.loo_pit_alt_marginal_total, "loo_pit_alt_marginal_total"
        )
    )
    row.update(
        _loo_pit_summary_to_metrics(
            ppc_result.loo_pit_other_marginal_total, "loo_pit_other_marginal_total"
        )
    )
    return row


def _plot_sensitivity_pass2_summary(
    pass2_df: pd.DataFrame, out_dir: Path, fig_format: str, output_names: str = "scei"
) -> None:
    names = OutputNames(output_names)
    if pass2_df.empty:
        return
    fig, ax = plt.subplots(figsize=(10.0, 5.0))
    plot_df = pass2_df.copy()
    plot_df["x_label"] = plot_df["parameter"] + "=" + plot_df["test_value"].astype(str)
    x = np.arange(len(plot_df))
    ax.errorbar(
        x,
        plot_df["global_mean_p_edit"],
        yerr=[
            plot_df["global_mean_p_edit"] - plot_df["global_hdi_2p5"],
            plot_df["global_hdi_97p5"] - plot_df["global_mean_p_edit"],
        ],
        fmt="o",
        color="#4C78A8",
        ecolor="#9ECAE1",
        elinewidth=1.2,
        capsize=3,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["x_label"], rotation=45, ha="right")
    ax.set_ylabel(names.text("Global scEI mean with 95% HDI"))
    ax.set_title("Pass 2 sensitivity confirmation")
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"pass2_summary.{fig_format}"))
    plt.close(fig)


def plot_group_distributions(
    p_edit_draws: np.ndarray,
    groups: np.ndarray,
    out_dir: Path,
    fig_format: str, output_names: str = "scei",
) -> None:
    names = OutputNames(output_names)
    rows = []
    for g in pd.unique(groups):
        idx = np.where(groups == g)[0]
        g_draw = p_edit_draws[:, idx].mean(axis=1)
        rows.append(pd.DataFrame({"group": str(g), "draw": g_draw}))
    long_df = pd.concat(rows, ignore_index=True)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.violinplot(
        data=long_df.sort_values("group"),
        x="group",
        y="draw",
        inner="quartile",
        linewidth=1.0,
        ax=ax,
    )
    ax.set_xlabel("Group")
    ax.set_ylabel(names.text("Posterior group-mean scEI"))
    ax.set_title("Group-Level Posterior Distributions (DM)")
    ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"group_posteriors.{fig_format}"))
    names.table(long_df).to_csv(names.path(out_dir / "group_posteriors.forplot.csv"), index=True)
    plt.close(fig)


def plot_cell_summary(
    cell_summary: pd.DataFrame, out_dir: Path, fig_format: str, output_names: str = "scei"
) -> None:
    names = OutputNames(output_names)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.histplot(cell_summary["p_edit_mean"], bins=80, color="#4C78A8", ax=ax)
    ax.set_xlabel(names.text("Adjusted scEI posterior mean"))
    ax.set_ylabel("Cell count")
    ax.set_title(names.text("Cell-Level Adjusted scEI Distribution (DM)"))
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"cell_adjusted_scei_distribution.{fig_format}"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.histplot(cell_summary["p_other_mean"], bins=80, color="#F58518", ax=ax)
    ax.set_xlabel("Posterior mean P(others)")
    ax.set_ylabel("Cell count")
    ax.set_title("Cell-Level Posterior P(others) Distribution (DM)")
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"cell_p_other_distribution.{fig_format}"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 5.0))
    ax.scatter(
        cell_summary["p_other_mean"],
        cell_summary["p_edit_mean"],
        s=12,
        alpha=0.35,
        color="#4C78A8",
    )
    ax.set_xlabel("Posterior mean P(others)")
    ax.set_ylabel(names.text("Posterior mean scEI"))
    ax.set_title("Posterior Editing vs P(others) Coupling")
    fig.tight_layout()
    fig.savefig(names.path(out_dir / f"cell_edit_vs_p_other.{fig_format}"))
    plt.close(fig)


def write_model_config(
    args: argparse.Namespace,
    out_path: Path,
    cov: Optional[EncodedCovariates] = None,
    df: Optional[pd.DataFrame] = None,
) -> None:
    names = OutputNames.from_args(args)
    if cov is not None:
        terms = active_formula_terms(cov, args)
        inactive_terms = inactive_formula_terms(cov, args)
    else:
        terms = {
            "eta_edit": ["intercept"],
            "eta_other": ["intercept", "mt_frac", "ribo_frac"],
            "log_kappa": ["intercept", "library_depth"],
        }
        inactive_terms = {}
    eta_edit_terms = list(terms["eta_edit"])
    eta_other_terms = list(terms["eta_other"])
    log_kappa_terms = list(terms["log_kappa"])

    d = dict(vars(args))
    if getattr(args, "lite", False):
        d.pop("ppc_target", None)
        d.pop("ppc_rate_tolerance", None)
    d["model"] = "dirichlet_multinomial_cell"
    d["model_version"] = "v5_v02_fixed_lite_capable"
    d["runtime"] = {
        "chains": args.chains,
        "cores": args.cores,
        "chain_method": "vectorized"
        if getattr(args, "chain_method_vectorized", False)
        else "parallel",
    }
    d["cei_definition" if names.mode == "legacy" else "scei_definition"] = names.text(scei_definition())
    d["software_version"] = __version__
    d["output_names"] = names.mode
    d["prior_edit_mean_semantics"] = (
        names.text("prior_edit_mean centers the eta_edit intercept on the edit-vs-ref probability scale within the non-others "
        "component; it is scEI-aligned but not a direct prior on all downstream scEI summaries.")
    )
    if cov is not None:
        d["model_formula_description"] = formula_terms_description(terms)
        d["phase_module_enabled"] = bool(cov.has_phase)
        d["group_module_enabled"] = bool(cov.has_group)
        d["batch_module_enabled"] = bool(cov.has_batch)
        d["other_batch_random_enabled"] = bool(args.other_batch_random and cov.has_batch)
    if df is not None:
        d["library_depth_definition"] = "z(log1p(total_counts))"
        d["mt_frac_definition"] = "z(total_counts_mt / total_counts)"
        d["ribo_frac_definition"] = "z(total_counts_ribo / total_counts)"
    d["editing_type"] = args.editing_type
    if args.editing_type in EDITING_TYPE_PRIOR_PRESETS:
        d["editing_type_prior_preset_applied"] = True
        d["editing_type_prior_preset_values"] = EDITING_TYPE_PRIOR_PRESETS[
            args.editing_type
        ]
    else:
        d["editing_type_prior_preset_applied"] = False
    d["group_effect_parameterization"] = (
        "eta_edit and eta_other use fixed zero-sum group offsets only when the encoded group column has multiple levels."
    )
    d["eta_mean_parameterization"] = (
        "V02 active terms for this analyzed data set: "
        f"eta_edit({', '.join(eta_edit_terms)}); "
        f"eta_other({', '.join(eta_other_terms)})."
    )
    d["dirichlet_concentration_parameterization"] = (
        f"log_kappa({', '.join(log_kappa_terms)}); "
        "alpha = probs * exp(log_kappa) + dm_alpha_offset."
    )
    d["cell_random_effect_parameterization"] = (
        "Collapsed likelihood is DirichletMultinomial. After fitting, cell-level latent compositions are recovered exactly "
        "by conjugacy: theta_i | counts_i, alpha_i ~ Dirichlet(alpha_i + counts_i)."
    )
    lite = bool(getattr(args, "lite", False))
    loo_pit_mode = "none" if lite else str(getattr(args, "loo_pit_mode", "primary"))
    loo_scope_phrase = {
        "none": "LOO-PIT diagnostics are disabled.",
        "primary": names.text("Primary scEI-targeted LOO-PIT is included."),
        "full": "Primary and secondary marginal LOO-PIT diagnostics are included.",
    }.get(loo_pit_mode, names.text("Primary scEI-targeted LOO-PIT is included."))
    if lite:
        d["ppc_noise_scope"] = (
            names.text("Lite mode skips prior predictive checks, log-likelihood computation, posterior predictive checks, "
            "and LOO-PIT. Posterior cell-level adjusted scEI and group contrasts are still generated.")
        )
    else:
        d["ppc_noise_scope"] = (
            names.text("PPC includes scEI-targeted alt|ref+alt calibration, P(others) calibration, editing-vs-P(others) coupling, scEI "
            "checks stratified by library_depth / mt_frac / ribo_frac bins, optional phase-stratified scEI and P(others) summaries. ")
            + loo_scope_phrase
        )
    if loo_pit_mode == "none":
        d["loo_pit_scope"] = "LOO-PIT diagnostics are disabled by --loo-pit-mode none."
    elif loo_pit_mode == "full":
        d["loo_pit_scope"] = (
            names.text("Primary LOO-PIT `loo_pit_edit_cond_refalt` uses the conditional Beta-Binomial alt|ref+alt likelihood induced by the DM hierarchy, directly targeting scEI = theta_alt / (theta_ref + theta_alt). Secondary diagnostics include `loo_pit_alt_marginal_total` and `loo_pit_other_marginal_total`. Full mode saves pointwise Pareto-k outputs plus stratified summaries/plots by library depth, group, batch, phase, others burden, and Pareto-k band when available.")
        )
    else:
        d["loo_pit_scope"] = (
            names.text("Primary LOO-PIT `loo_pit_edit_cond_refalt` uses the conditional Beta-Binomial alt|ref+alt likelihood induced by the DM hierarchy, directly targeting scEI = theta_alt / (theta_ref + theta_alt). Default primary mode writes summary/calibration and overview outputs without secondary marginal, pointwise, or stratified LOO-PIT artifacts.")
        )
    if loo_pit_mode != "none":
        d["loo_pit_scope"] += (
            " Each cell uses its own PSIS-weighted discrete CDF. Ties are randomized "
            "reproducibly using the run seed, diagnostic name and cell ID."
        )
    d["group_effect_estimand"] = (
        "Primary group contrasts are model-based V02 edit summaries: sigmoid(eta_edit_intercept + edit_group_effect)."
    )
    d["active_depth_mean_structure"] = {
        "eta_edit": eta_edit_terms,
        "eta_other": eta_other_terms,
        "log_kappa": log_kappa_terms,
    }
    d["inactive_formula_terms"] = inactive_terms
    d["variant_id"] = "V02_fixed_v5_lite_capable"
    d["active_formula_terms"] = {
        "eta_edit": eta_edit_terms,
        "eta_other": eta_other_terms,
        "log_kappa": log_kappa_terms,
    }
    d["lite_mode"] = lite
    if cov is not None and df is not None and not lite:
        d["ppc_output_plan"] = build_ppc_output_plan(args, cov, df).as_dict()
        d["same_cell_ppc"] = {
            "conditioning": "observed ref+alt depth and recovered cell editing probability",
            "primary_metrics": list(PPC_PRIMARY_METRICS),
            "absolute_rate_tolerance": d["ppc_output_plan"]["ppc_rate_tolerance"],
            "post_hoc": True,
            "two_sided": "twice the smaller inclusive paired tail, capped at one",
            "fail_below": PPC_FAIL_BELOW, "warn_below": PPC_WARN_BELOW,
            "scorecard": "ppc_scorecard.csv",
            "metrics": "ppc_same_cell_metrics.csv",
            "predictions": "ppc_same_cell_predictions.csv",
        }
    d["sensitivity_scope"] = (
        "Sensitivity analysis uses ADVI meanfield for both baseline and perturbation settings and basic PPC for promoted settings."
    )
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=2)


def _make_sensitivity_args(
    base_args: argparse.Namespace,
    spec: Dict[str, Any],
    value: float,
    pass_name: str,
) -> argparse.Namespace:
    sens_args = argparse.Namespace(**vars(base_args))
    setattr(sens_args, spec["parameter"], value)
    sens_args.advi = True
    sens_args.ppc_mode = "basic"
    sens_args.ppc_plots = "none"
    sens_args.cores = 1
    if pass_name == "pass1":
        sens_args.draws = base_args.sensitivity_draws
        sens_args.tune = base_args.sensitivity_tune
        sens_args.chains = max(2, min(base_args.chains, 2))
    return sens_args


def _sensitivity_task_failure(
    pass_name: str, spec: Dict[str, Any], value: float, exc: BaseException
) -> Dict[str, Any]:
    return {
        "ok": False,
        "pass": pass_name,
        "parameter": spec["parameter"],
        "value": float(value),
        "error": str(exc),
        "traceback": traceback.format_exc(),
    }


def _run_sensitivity_pass1_task_local(
    task: Tuple[Dict[str, Any], float],
    base_args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
) -> Dict[str, Any]:
    spec, value = task
    try:
        value = float(value)
        run_label = _sanitize_sensitivity_run_label(spec["parameter"], value)
        sens_args = _make_sensitivity_args(base_args, spec, value, "pass1")
        model = build_dirichlet_multinomial_model(df, cov, sens_args)
        idata = fit_model(model, sens_args)
        row = _screening_row_from_idata(idata, df, cov, sens_args, spec, value)
        row["run_label"] = run_label
        return {"ok": True, "row": row}
    except Exception as exc:
        return _sensitivity_task_failure("pass1", spec, float(value), exc)


def _run_sensitivity_pass2_task_local(
    task: Tuple[Dict[str, Any], float],
    base_args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    pass2_dir: Path,
) -> Dict[str, Any]:
    names = OutputNames.from_args(base_args)
    spec, value = task
    try:
        value = float(value)
        run_label = _sanitize_sensitivity_run_label(spec["parameter"], value)
        run_out_dir = pass2_dir / run_label
        run_out_dir.mkdir(parents=True, exist_ok=True)
        sens_args = _make_sensitivity_args(base_args, spec, value, "pass2")
        model = build_dirichlet_multinomial_model(df, cov, sens_args)
        idata = fit_model(model, sens_args)
        warning_df = evaluate_convergence(idata, run_out_dir, base_args.fig_format)
        cell_post = compute_cell_posterior_draws(idata, df, cov, sens_args)
        ppc_result = run_posterior_predictive_checks(
            model=model,
            idata=idata,
            df=df,
            args=sens_args,
            cell_post=cell_post,
            out_dir=run_out_dir,
            fig_format=base_args.fig_format,
            seed=base_args.seed,
            ppc_max_samples=base_args.ppc_max_samples,
            dm_alpha_offset=sens_args.dm_alpha_offset,
            cov=cov,
        )
        names.table(cell_post.summary_df).to_csv(
            names.path(run_out_dir / "cell_adjusted_scei_posterior.csv"), index=False
        )
        row = _collect_pass2_sensitivity_row(
            spec, value, warning_df, ppc_result, cell_post
        )
        return {"ok": True, "row": row}
    except Exception as exc:
        return _sensitivity_task_failure("pass2", spec, float(value), exc)


def _init_sensitivity_worker(
    base_args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    pass2_dir: Optional[Path],
) -> None:
    global _SENSITIVITY_WORKER_ARGS
    global _SENSITIVITY_WORKER_DF
    global _SENSITIVITY_WORKER_COV
    global _SENSITIVITY_WORKER_PASS2_DIR
    _SENSITIVITY_WORKER_ARGS = base_args
    _SENSITIVITY_WORKER_DF = df
    _SENSITIVITY_WORKER_COV = cov
    _SENSITIVITY_WORKER_PASS2_DIR = pass2_dir


def _run_sensitivity_pass1_task_worker(
    task: Tuple[Dict[str, Any], float],
) -> Dict[str, Any]:
    if (
        _SENSITIVITY_WORKER_ARGS is None
        or _SENSITIVITY_WORKER_DF is None
        or _SENSITIVITY_WORKER_COV is None
    ):
        raise RuntimeError("Sensitivity worker was not initialized.")
    return _run_sensitivity_pass1_task_local(
        task,
        _SENSITIVITY_WORKER_ARGS,
        _SENSITIVITY_WORKER_DF,
        _SENSITIVITY_WORKER_COV,
    )


def _run_sensitivity_pass2_task_worker(
    task: Tuple[Dict[str, Any], float],
) -> Dict[str, Any]:
    if (
        _SENSITIVITY_WORKER_ARGS is None
        or _SENSITIVITY_WORKER_DF is None
        or _SENSITIVITY_WORKER_COV is None
        or _SENSITIVITY_WORKER_PASS2_DIR is None
    ):
        raise RuntimeError("Sensitivity worker was not initialized.")
    return _run_sensitivity_pass2_task_local(
        task,
        _SENSITIVITY_WORKER_ARGS,
        _SENSITIVITY_WORKER_DF,
        _SENSITIVITY_WORKER_COV,
        _SENSITIVITY_WORKER_PASS2_DIR,
    )


def _execute_sensitivity_tasks(
    pass_name: str,
    tasks: List[Tuple[Dict[str, Any], float]],
    args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    pass2_dir: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    if not tasks:
        return []
    max_workers = min(max(int(args.cores), 1), len(tasks))
    if max_workers == 1:
        if pass_name == "pass1":
            return [
                _run_sensitivity_pass1_task_local(task, args, df, cov)
                for task in tasks
            ]
        if pass2_dir is None:
            raise ValueError("pass2_dir is required for pass2 sensitivity tasks.")
        return [
            _run_sensitivity_pass2_task_local(task, args, df, cov, pass2_dir)
            for task in tasks
        ]

    worker_fn = (
        _run_sensitivity_pass1_task_worker
        if pass_name == "pass1"
        else _run_sensitivity_pass2_task_worker
    )
    ctx = multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=max_workers,
        mp_context=ctx,
        initializer=_init_sensitivity_worker,
        initargs=(args, df, cov, pass2_dir),
    ) as executor:
        return list(executor.map(worker_fn, tasks))


def run_sensitivity(
    args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    out_dir: Path,
    baseline_idata: az.InferenceData,
    baseline_artifacts: SensitivityBaselineArtifacts,
) -> Optional[pd.DataFrame]:
    names = OutputNames.from_args(args)
    if not args.run_sensitivity:
        return None

    clean_managed_sensitivity_outputs(out_dir)
    sens_root = out_dir / "sensitivity"
    pass1_dir = sens_root / "pass1"
    pass2_dir = sens_root / "pass2"
    pass1_dir.mkdir(parents=True, exist_ok=True)
    pass2_dir.mkdir(parents=True, exist_ok=True)

    specs = _sensitivity_parameter_specs(args)
    pass1_tasks = [
        (spec, float(value)) for spec in specs for value in spec["values"]
    ]
    sensitivity_workers = min(max(int(args.cores), 1), max(len(pass1_tasks), 1))
    logging.info(
        "Running pass 1 sensitivity screening with %d task worker(s).",
        sensitivity_workers,
    )
    pass1_results = _execute_sensitivity_tasks(
        "pass1", pass1_tasks, args, df, cov
    )
    pass1_rows = []
    for result in pass1_results:
        if result.get("ok"):
            pass1_rows.append(result["row"])
            continue
        logging.warning(
            "Pass 1 sensitivity run failed for %s=%.6f: %s",
            result.get("parameter"),
            result.get("value", np.nan),
            result.get("error"),
        )
        logging.debug("Pass 1 sensitivity traceback:\n%s", result.get("traceback"))

    if not pass1_rows:
        return None

    pass1_df = (
        pd.DataFrame(pass1_rows)
        .sort_values(["parameter", "test_value"])
        .reset_index(drop=True)
    )
    baseline_means = (
        pass1_df.loc[
            pass1_df["is_baseline"],
            [
                "parameter",
                "global_mean_p_edit_screen",
                "global_mean_p_edit_screen_mcse",
            ],
        ]
        .drop_duplicates("parameter")
        .rename(
            columns={
                "global_mean_p_edit_screen": "baseline_global_mean_p_edit_screen",
                "global_mean_p_edit_screen_mcse": "baseline_global_mean_p_edit_screen_mcse",
            }
        )
    )
    pass1_df = pass1_df.merge(baseline_means, on="parameter", how="left")
    pass1_df["baseline_available"] = np.isfinite(
        pass1_df["baseline_global_mean_p_edit_screen"]
    )
    for parameter in pass1_df.loc[~pass1_df["baseline_available"], "parameter"].unique():
        logging.warning(
            "No finite pass-1 baseline for %s; mean-shift comparisons are unavailable. "
            "Other convergence and Pareto-k screening criteria remain active.", parameter,
        )
    pass1_df["delta_global_mean_p_edit_screen"] = (
        pass1_df["global_mean_p_edit_screen"]
        - pass1_df["baseline_global_mean_p_edit_screen"]
    ).where(pass1_df["baseline_available"])
    pass1_df["abs_delta_global_mean_p_edit_screen"] = np.abs(
        pass1_df["delta_global_mean_p_edit_screen"]
    )
    pass1_df["delta_global_mean_p_edit_screen_mcse"] = np.sqrt(
        np.square(pass1_df["global_mean_p_edit_screen_mcse"])
        + np.square(pass1_df["baseline_global_mean_p_edit_screen_mcse"])
    )
    pass1_df = _select_sensitivity_pass2_candidates(pass1_df, len(df))
    names.table(pass1_df).to_csv(names.path(pass1_dir / "pass1_screen_summary.csv"), index=False)
    names.table(pass1_df).to_csv(names.path(sens_root / "sensitivity_pass1_screen_summary.csv"), index=False)
    names.table(pass1_df.loc[pass1_df["promote_to_pass2"]]).to_csv(
        names.path(pass1_dir / "pass1_promotion_decisions.csv"), index=False
    )
    _plot_sensitivity_pass1_screen(pass1_df, pass1_dir, args.fig_format, output_names=names.mode)

    promoted_labels = set(
        pass1_df.loc[pass1_df["promote_to_pass2"], "run_label"].tolist()
    )
    pass2_tasks = []
    for spec in specs:
        for value in spec["values"]:
            run_label = _sanitize_sensitivity_run_label(spec["parameter"], float(value))
            if run_label in promoted_labels:
                pass2_tasks.append((spec, float(value)))
    if pass2_tasks:
        sensitivity_workers = min(max(int(args.cores), 1), len(pass2_tasks))
        logging.info(
            "Running pass 2 sensitivity confirmation with %d task worker(s).",
            sensitivity_workers,
        )
    pass2_results = _execute_sensitivity_tasks(
        "pass2", pass2_tasks, args, df, cov, pass2_dir=pass2_dir
    )
    pass2_rows: List[Dict[str, Any]] = []
    for result in pass2_results:
        if result.get("ok"):
            pass2_rows.append(result["row"])
            continue
        logging.warning(
            "Pass 2 sensitivity run failed for %s=%.6f: %s",
            result.get("parameter"),
            result.get("value", np.nan),
            result.get("error"),
        )
        logging.debug("Pass 2 sensitivity traceback:\n%s", result.get("traceback"))

    if pass2_rows:
        pass2_df = (
            pd.DataFrame(pass2_rows)
            .sort_values(["parameter", "test_value"])
            .reset_index(drop=True)
        )
        names.table(pass2_df).to_csv(names.path(pass2_dir / "pass2_summary.csv"), index=False)
        names.table(pass2_df).to_csv(names.path(sens_root / "sensitivity_summary.csv"), index=False)
        merged = pass2_df.merge(
            pass1_df[
                [
                    "run_label",
                    "global_mean_p_edit_screen",
                    "delta_global_mean_p_edit_screen",
                    "promotion_reasons",
                ]
            ],
            on="run_label",
            how="left",
        )
        names.table(merged).to_csv(names.path(pass2_dir / "pass2_vs_pass1_comparison.csv"), index=False)
        _plot_sensitivity_pass2_summary(pass2_df, pass2_dir, args.fig_format, output_names=names.mode)
        return pass2_df

    return pass1_df


def render_quick_report(
    args: argparse.Namespace,
    df: pd.DataFrame,
    cov: EncodedCovariates,
    warning_df: pd.DataFrame,
    ppc_df: pd.DataFrame,
    loo_pit_summary_df: Optional[pd.DataFrame],
    loo_pit_alt_marginal_total_summary_df: Optional[pd.DataFrame],
    loo_pit_other_marginal_total_summary_df: Optional[pd.DataFrame],
    group_contrast_df: Optional[pd.DataFrame],
    group_contrast_method: Optional[str],
    additional_notes: Optional[List[str]],
    out_path: Path,
    ppc_output_plan: Optional[PpcOutputPlan] = None,
    same_cell_card: Optional[pd.Series] = None,
) -> None:
    names = OutputNames.from_args(args)
    lines = []
    lines.append(_REPORT_TITLE)
    lines.append("")
    lines.append("## Data Summary")
    lines.append(f"- Cells analyzed: {len(df)}")
    lines.append("- Model: dirichlet_multinomial_cell")
    lines.append(f"- Target file: {args.input}")
    lines.append(
        f"- Group levels: {len(cov.group_labels)} ({', '.join(cov.group_labels[:8])})"
    )
    lines.append(
        f"- Batch levels: {len(cov.batch_labels)} ({', '.join(cov.batch_labels[:8])})"
    )
    lines.append(
        f"- Phase levels: {len(cov.phase_labels)} ({', '.join(cov.phase_labels[:8])})"
    )
    lines.append(f"- Editing type preset: {args.editing_type}")
    lines.append(f"- {names.text('scEI')} definition: {names.text(scei_definition())}")
    terms = active_formula_terms(cov, args)
    inactive_terms = inactive_formula_terms(cov, args)
    lines.append(f"- Active model terms: {formula_terms_description(terms)}")
    if inactive_terms:
        inactive_desc = "; ".join(
            f"{component}.{term}: {reason}"
            for component, terms_for_component in inactive_terms.items()
            for term, reason in terms_for_component.items()
        )
        lines.append(f"- Inactive model terms: {inactive_desc}")
    lines.append("")

    lines.append("## Convergence")
    if warning_df.empty:
        lines.append(
            "- No convergence threshold violations (R-hat/ESS) among summarized parameters."
        )
    else:
        lines.append(
            f"- {len(warning_df)} parameter(s) violated at least one convergence threshold."
        )
        for _, r in warning_df.head(10).iterrows():
            lines.append(
                f"  - {r['parameter']}: {r['warning']} (r_hat={r['r_hat']}, ess_bulk={r['ess_bulk']}, ess_tail={r['ess_tail']})"
            )
    lines.append(
        "- See `diagnostics/sampling_diagnostics.csv` for divergences, BFMI, tree depth, and mean acceptance rate."
    )
    lines.append("")

    lines.append("## Posterior Predictive Checks")
    if same_cell_card is not None:
        lines.extend([
            "",
            "### Same-cell repeat measurements (post hoc)",
            "",
            f"- Same-cell status **{same_cell_card['overall_status']}** "
            f"({same_cell_card['n_replicates']} replicates). "
            f"Conditional LOO status **{same_cell_card['loo_status']}**.",
            f"- Total editing count bias p = {same_cell_card['bias_pvalue']:.5g}. "
            f"Fraction of cells with absolute rate error at most {same_cell_card['rate_tolerance']:.5g} "
            f"has p = {same_cell_card['error_pvalue']:.5g}.",
            "- Simulated repeats use the fitted cells at their observed ref+alt depths. "
            "The error criterion was chosen after looking at data. This exploratory check "
            "cannot establish independent replication or overall model fit.",
            "- See `diagnostics/ppc_scorecard.csv` for the score, "
            "`diagnostics/ppc_same_cell_metrics.csv` for the paired statistics and "
            "`diagnostics/ppc_same_cell_predictions.csv` for predictive intervals.",
        ])
        if same_cell_card["invalid_count_log_likelihood"]:
            lines.append("- The count log likelihood was non-finite or exceeded zero beyond numerical tolerance.")
        if same_cell_card["loo_incomplete"]:
            lines.append("- Conditional LOO calibration was missing or incomplete.")
        lines.extend(["", "### Population diagnostics (unscored)", ""])
    lite = bool(getattr(args, "lite", False))
    if lite:
        lines.append(
            "- Skipped by `--lite`; prior predictive checks, log-likelihood computation, PPC, and LOO-PIT were not run."
        )
    elif ppc_df.empty:
        lines.append("- No PPC rows were generated.")
    else:
        for _, r in ppc_df.iterrows():
            p_upper = r.get("ppc_pvalue_upper", np.nan)
            p_two = r.get("ppc_pvalue_two_sided", np.nan)
            lines.append(
                f"- {names.token(r['statistic'])}: observed={r['observed']:.5f}, rep_mean={r['rep_mean']:.5f}, "
                f"p_upper={p_upper:.3f}, p_two_sided={p_two:.3f}"
            )
    if loo_pit_summary_df is not None and not loo_pit_summary_df.empty:
        lines.append(
            "- LOO-PIT and Pareto-k calibration metrics are in "
            "`diagnostics/loo_pit_calibration_summary.csv`. "
            "The output list is in `diagnostics/ppc_output_manifest.json`."
        )
    monitor_stats = [
        "obs_alt_nonfinite_prop",
        "obs_refalt_nonfinite_prop",
        "obs_refalt_nonpositive_prop",
        "obs_scei_nonfinite_prop",
        "rep_alt_nonfinite_prop",
        "rep_refalt_nonfinite_prop",
        "rep_refalt_nonpositive_prop",
        "rep_scei_nonfinite_prop",
    ]
    monitor_df = ppc_df.loc[
        ppc_df["statistic"].isin(monitor_stats), ["statistic", "observed"]
    ].copy()
    if not monitor_df.empty:
        lines.append(
            names.text("- PPC non-finite monitoring rows are included in `diagnostics/ppc_global_summary.csv` to separate undefined scEI from abnormal non-finite propagation.")
        )
        for _, row in monitor_df.iterrows():
            lines.append(f"  - {names.token(row['statistic'])}: {float(row['observed']):.6f}")
    loo_pit_mode = (
        "none"
        if lite
        else ("primary" if ppc_output_plan is None else str(ppc_output_plan.loo_pit_mode))
    )
    if loo_pit_mode == "none":
        lines.append("- LOO-PIT diagnostics were skipped by `--loo-pit-mode none`.")
    else:
        lines.append(
            names.text("- Primary LOO-PIT is `loo_pit_edit_cond_refalt`, a conditional alt|ref+alt check targeted to scEI = theta_alt / (theta_ref + theta_alt). Each cell uses its own PSIS-weighted discrete CDF. The run seed, diagnostic name and cell ID determine the position within ties. Pareto-k uses a chain-aware relative efficiency.")
        )
        if loo_pit_mode == "full":
            lines.append(
                names.text("- Secondary diagnostics include `loo_pit_alt_marginal_total` and `loo_pit_other_marginal_total`, while PPC checks P(others), editing-vs-P(others), and scEI behavior across library_depth / mt_frac / ribo_frac strata.")
            )
        else:
            lines.append(
                names.text("- Secondary marginal and stratified LOO-PIT artifacts are skipped in default primary mode; PPC still checks P(others), editing-vs-P(others), and scEI behavior across library_depth / mt_frac / ribo_frac strata.")
            )
    if ppc_output_plan is not None and ppc_output_plan.write_phase_summary:
        lines.append(
            "- Phase-stratified PPC table: `diagnostics/ppc_phase_summary.csv`."
        )
    if ppc_output_plan is not None and ppc_output_plan.write_phase_plot:
        lines.append(
            "- Phase-stratified PPC figure: `figures/ppc_phase_stratified.*`."
        )
    if loo_pit_summary_df is not None and not loo_pit_summary_df.empty:
        loo_row = loo_pit_summary_df.iloc[0]
        lines.append(
            "- "
            f"Primary `loo_pit_edit_cond_refalt` overview: KS={loo_row['ks_stat']:.4f}, boundary_excess={loo_row['boundary_excess']:.4f}, "
            f"max|Delta-ECDF|={loo_row['max_abs_delta_ecdf']:.4f}, Pareto-k>0.7 fraction={loo_row['frac_pareto_k_gt_0p7']:.3f}."
        )
    if (
        loo_pit_mode == "full"
        and
        loo_pit_alt_marginal_total_summary_df is not None
        and not loo_pit_alt_marginal_total_summary_df.empty
    ):
        loo_row = loo_pit_alt_marginal_total_summary_df.iloc[0]
        lines.append(
            "- "
            f"Secondary `loo_pit_alt_marginal_total` overview: KS={loo_row['ks_stat']:.4f}, boundary_excess={loo_row['boundary_excess']:.4f}, "
            f"max|Delta-ECDF|={loo_row['max_abs_delta_ecdf']:.4f}, Pareto-k>0.7 fraction={loo_row['frac_pareto_k_gt_0p7']:.3f}."
        )
    if (
        loo_pit_mode == "full"
        and
        loo_pit_other_marginal_total_summary_df is not None
        and not loo_pit_other_marginal_total_summary_df.empty
    ):
        loo_row = loo_pit_other_marginal_total_summary_df.iloc[0]
        lines.append(
            "- "
            f"Secondary `loo_pit_other_marginal_total` overview: KS={loo_row['ks_stat']:.4f}, boundary_excess={loo_row['boundary_excess']:.4f}, "
            f"max|Delta-ECDF|={loo_row['max_abs_delta_ecdf']:.4f}, Pareto-k>0.7 fraction={loo_row['frac_pareto_k_gt_0p7']:.3f}."
        )
    if loo_pit_mode == "full":
        lines.append(
            "- In full LOO-PIT mode, use `diagnostics/loo_pit_edit_cond_refalt_pointwise.csv` (mirrored to `diagnostics/loo_pit_pointwise.csv` for the primary diagnostic) and paired stratified LOO-PIT figures to localize miscalibration across library depth, group, batch, phase, or others-burden strata."
        )
        lines.append(
            names.text("- Compare against `diagnostics/loo_pit_alt_marginal_total_pointwise.csv` when you want to distinguish scEI miscalibration from total-depth / others-burden mismatch in marginal alt counts.")
        )

    if group_contrast_df is not None and not group_contrast_df.empty:
        lines.append("")
        lines.append("## Group Contrasts")
        if group_contrast_method:
            lines.append(f"- Contrast method: {group_contrast_method}")
        for _, r in group_contrast_df.head(20).iterrows():
            lines.append(
                "- "
                f"{r['group_a']} - {r['group_b']}: "
                f"mean Delta={r['delta_mean']:.4f}, "
                f"95% HDI=[{r['hdi_2p5']:.4f}, {r['hdi_97p5']:.4f}], "
                f"P(Delta>0)={r['P_delta_gt_0']:.3f}, pd={r['pd']:.3f}, "
                f"ROPE overlap={r['ROPE_overlap_pct_of_HDI']:.1f}%"
            )

    if additional_notes:
        lines.append("")
        lines.append("## Notes")
        for note in additional_notes:
            lines.append(f"- {note}")

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Bayesian hierarchical modeling for single-cell RNA editing counts "
            "with a collapsed Dirichlet-Multinomial fit and exact post hoc recovery of latent cell compositions."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("--version", action="version", version=f"redicat-model {__version__}")
    parser.add_argument("--output-names", choices=("scei", "legacy"), default="scei",
                        help="Output schema; legacy is supported until 0.4.4.")

    parser.add_argument(
        "--input",
        required=True,
        help=(
            "Target editing CSV (one row per cell). Required: ref, alt, others, "
            "total_counts, total_counts_mt, total_counts_ribo; explicit cell_id recommended. "
            "Optional columns can be used by --group, --batch_col, and --phase_col."
        ),
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        help="Output directory for all tables/figures/diagnostics.",
    )

    parser.add_argument(
        "--group",
        default="cell_type",
        help="Grouping column for between-group inference. Use 'none' to disable group effects.",
    )
    parser.add_argument(
        "--allow-missing-group",
        action="store_true",
        help="Explicitly allow a missing --group column and fit a single-group model.",
    )
    parser.add_argument(
        "--batch_col",
        default="batch",
        help="Batch column used by --other-batch-random.",
    )
    parser.add_argument(
        "--other-batch-random",
        dest="other_batch_random",
        action="store_true",
        help="Add a hierarchical zero-sum batch effect to eta_other only.",
    )
    parser.add_argument(
        "--phase_col",
        default="phase",
        help=(
            "Optional cell-state / phase column. Use 'none' to disable phase effects. "
            "When available, phase main effects are included in eta_other only."
        ),
    )
    parser.add_argument(
        "--allow-missing-phase",
        action="store_true",
        help="Explicitly allow a missing --phase_col column and fit without phase effects.",
    )
    parser.add_argument(
        "--editing_type",
        choices=["ag", "ct", "cu", "none"],
        default="none",
        help=(
            "Optional editing-type prior preset. 'ag' and 'cu' fill in edit/other and kappa prior defaults for any "
            "matching CLI arguments not supplied explicitly; explicit CLI prior arguments are preserved."
        ),
    )
    parser.add_argument(
        "--min_refalt_depth",
        type=int,
        default=1,
        help="Minimum ref+alt depth per cell required to include a cell in the fit.",
    )
    parser.add_argument(
        "--max_cells",
        type=int,
        default=None,
        help=(
            "Optional cap on number of analyzed cells. By default no cap is applied. "
            "If triggered, sampling is group-stratified when possible using proportional floor + largest-remainder "
            "allocation (exact max_cells budget, seeded tie-breaking) to better preserve group composition."
        ),
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=2026,
        help="Random seed for sampling and any subsampling.",
    )
    parser.add_argument(
        "--draws", type=int, default=1000, help="Posterior draws per chain."
    )
    parser.add_argument(
        "--tune", type=int, default=1000, help="NUTS warmup (tuning) draws per chain."
    )
    parser.add_argument(
        "--chains",
        type=int,
        default=DEFAULT_CHAINS,
        help="Number of MCMC chains.",
    )
    parser.add_argument(
        "--cores",
        type=int,
        default=DEFAULT_CHAINS,
        help=(
            "Number of CPU cores used by pm.sample for the primary fit, and maximum number of "
            "parallel sensitivity perturbation tasks when --run_sensitivity is enabled."
        ),
    )
    parser.add_argument(
        "--chain_method_vectorized",
        action="store_true",
        help=(
            "Use NumPyro chain method 'vectorized'. Default is 'parallel'. "
            "Sampling uses the explicit --cores setting."
        ),
    )
    parser.add_argument(
        "--target_accept",
        type=float,
        default=0.86,
        help="NUTS target acceptance rate; increase when divergences appear.",
    )
    parser.add_argument(
        "--advi",
        action="store_true",
        help="Use meanfield ADVI instead of default MCMC.",
    )
    parser.add_argument(
        "--advi_iterations",
        type=int,
        default=10000,
        help="Number of optimization steps for --advi.",
    )
    parser.add_argument(
        "--lite",
        action="store_true",
        help=(
            "Fast screening mode for very large datasets. Skips prior predictive checks, "
            "log-likelihood computation, posterior predictive checks, and LOO-PIT while "
            "preserving posterior sampling, cell-level adjusted scEI, and group contrasts."
        ),
    )

    parser.add_argument(
        "--prior_edit_mean",
        type=float,
        default=0.08,
        help=(
            "Centers eta_edit on the edit-vs-ref probability scale within the non-others component (logit-transformed "
            "internally); scEI-aligned but not a direct prior on all downstream scEI summaries."
        ),
    )
    parser.add_argument(
        "--prior_edit_sd",
        type=float,
        default=1.0,
        help="Prior SD for eta_edit intercept on logit scale.",
    )
    parser.add_argument(
        "--prior_other_mean",
        type=float,
        default=0.03,
        help="Prior center for eta_other on the probability scale for the others component.",
    )
    parser.add_argument(
        "--prior_other_sd",
        type=float,
        default=0.9,
        help="Prior SD for eta_other intercept on logit scale.",
    )
    parser.add_argument(
        "--eta_other_mt_prior_mean",
        type=float,
        default=0.0,
        help="Prior mean for eta_other mt_frac effect.",
    )
    parser.add_argument(
        "--eta_other_mt_prior_sd",
        type=float,
        default=0.25,
        help="Prior SD for eta_other mt_frac effect.",
    )
    parser.add_argument(
        "--eta_other_ribo_prior_mean",
        type=float,
        default=0.0,
        help="Prior mean for eta_other ribo_frac effect.",
    )
    parser.add_argument(
        "--eta_other_ribo_prior_sd",
        type=float,
        default=0.25,
        help="Prior SD for eta_other ribo_frac effect.",
    )
    parser.add_argument(
        "--eta_phase_prior_sd",
        type=float,
        default=0.2,
        help="Prior SD for zero-sum phase effects in eta_other.",
    )
    parser.add_argument(
        "--other_batch_prior_sd",
        type=float,
        default=0.5,
        help="Prior SD for eta_other batch offsets when enabled.",
    )
    parser.add_argument(
        "--kappa_log_intercept_prior_mean",
        type=float,
        default=-0.3,
        help=(
            "Prior mean for the DM concentration intercept on log scale. "
            "Together with kappa_log_library_depth_slope it defines log_kappa over library_depth."
        ),
    )
    parser.add_argument(
        "--kappa_log_intercept_prior_sd",
        type=float,
        default=0.7,
        help="Prior SD for the depth-dependent DM concentration intercept on log scale.",
    )
    parser.add_argument(
        "--kappa_log_library_depth_slope_prior_mean",
        type=float,
        default=0.0,
        help="Prior mean for library-depth slope in log_kappa.",
    )
    parser.add_argument(
        "--kappa_log_library_depth_slope_prior_sd",
        type=float,
        default=0.25,
        help="Prior SD for library-depth slope in log_kappa.",
    )
    parser.add_argument(
        "--kappa_log_library_depth_slope_max_abs",
        type=float,
        default=3.0,
        help="Sanity-check max for kappa library-depth slope prior SD.",
    )
    parser.add_argument(
        "--dm_alpha_offset",
        type=float,
        default=DEFAULT_DM_ALPHA_OFFSET,
        help=(
            "Small smooth pseudocount added to each Dirichlet concentration component: "
            "alpha = probs * exp(log_kappa) + dm_alpha_offset. This replaces hard clipping to keep "
            "gradients smooth for NUTS and is reused in PPC deviance calculations."
        ),
    )

    parser.add_argument(
        "--run_prior_predictive",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Run prior predictive checks before posterior sampling. This is enabled by default to guard "
            "against implausible scEI, P(others), alt-zero, others-tail, and kappa priors."
        ),
    )
    parser.add_argument(
        "--prior_predictive_samples",
        type=int,
        default=500,
        help="Number of prior predictive samples when --run_prior_predictive is enabled.",
    )
    parser.add_argument(
        "--ppc-max-samples",
        "--ppc_max_samples",
        dest="ppc_max_samples",
        type=int,
        default=200,
        help="Maximum posterior predictive replicates used for PPC.",
    )
    parser.add_argument(
        "--ppc-target",
        choices=["same-cell"],
        default="same-cell",
        help="Score repeat measurements for the fitted cells at their observed ref+alt depths.",
    )
    parser.add_argument(
        "--ppc-rate-tolerance",
        type=float,
        default=DEFAULT_PPC_RATE_TOLERANCE,
        help="Absolute editing rate error tolerance (default 0.001, or 0.1 percentage point).",
    )
    parser.add_argument(
        "--ppc-mode",
        choices=["basic", "full"],
        default="basic",
        help="PPC output depth.",
    )
    parser.add_argument(
        "--ppc-plots",
        choices=["basic", "full", "none"],
        default=None,
        help="PPC figure set. Defaults to the selected PPC mode.",
    )
    parser.add_argument(
        "--ppc-cell-chunk-size",
        dest="ppc_cell_chunk_size",
        type=int,
        default=5000,
        help="Number of cells processed per PPC generation chunk.",
    )
    parser.add_argument(
        "--loo-pit-mode",
        choices=["none", "primary", "full"],
        default="primary",
        help=(
            "LOO-PIT diagnostic scope. `none` skips LOO-PIT, `primary` runs only "
            "the scEI-targeted alt|ref+alt diagnostic with summary/overview outputs, "
            "and `full` also runs marginal alt/others diagnostics plus pointwise and "
            "stratified artifacts."
        ),
    )

    parser.add_argument(
        "--cell_posterior_draws",
        type=int,
        default=500,
        help="Maximum posterior draws retained for exact post hoc cell-level scEI and P(others) summaries.",
    )
    parser.add_argument(
        "--rope_mode",
        choices=["adaptive", "manual"],
        default="adaptive",
        help=(
            "ROPE definition for group contrasts. `adaptive` uses pooled posterior within-group SD of latent-cell scEI draws, "
            "with between-group fallback when the within-group SD is near zero."
        ),
    )
    parser.add_argument(
        "--rope_low",
        type=float,
        default=None,
        help="Manual ROPE lower bound for group contrasts.",
    )
    parser.add_argument(
        "--rope_high",
        type=float,
        default=None,
        help="Manual ROPE upper bound for group contrasts.",
    )
    parser.add_argument(
        "--rope_sd_fraction",
        type=float,
        default=0.1,
        help="Multiplier applied to the adaptive ROPE scale after estimating the posterior within-group or fallback between-group SD.",
    )
    parser.add_argument(
        "--rope_min_halfwidth",
        type=float,
        default=0.02,
        help="Minimum adaptive ROPE half-width floor to avoid degenerate zero-width ROPE.",
    )

    parser.add_argument(
        "--run_sensitivity",
        action="store_true",
        help=(
            "Run two-pass one-at-a-time sensitivity analysis across edit/other intercept priors, eta phase/QC priors, "
            "and kappa intercept/library-depth priors. "
            "Pass 1 screens all settings "
            "with ADVI, and pass 2 runs posterior recovery and basic PPC for promoted settings. "
            "LOO-PIT scope follows --loo-pit-mode."
        ),
    )
    parser.add_argument(
        "--sensitivity_scales",
        type=float,
        nargs="+",
        default=[0.5, 1.0, 2.0],
        help="Finite positive multipliers for SD-type sensitivity parameters; the exact baseline is always included.",
    )
    parser.add_argument(
        "--sensitivity_draws",
        type=int,
        default=500,
        help="Posterior draws per chain in pass-1 sensitivity screening runs.",
    )
    parser.add_argument(
        "--sensitivity_tune",
        type=int,
        default=500,
        help="Warmup draws per chain in pass-1 sensitivity screening runs.",
    )

    parser.add_argument(
        "--fig_format",
        choices=["png", "pdf"],
        default="png",
        help="Figure output format.",
    )
    parser.add_argument(
        "--verbose", action="store_true", help="Enable verbose logging."
    )

    parser_defaults = {
        action.dest: parser.get_default(action.dest)
        for action in parser._actions
        if getattr(action, "dest", None) not in {None, "help"}
    }
    prior_names = {name for preset in EDITING_TYPE_PRIOR_PRESETS.values() for name in preset}
    omitted = object()
    # argparse leaves pre-populated namespace fields untouched unless the option
    # is supplied. This also handles --option=value, abbreviations and repeats.
    args = parser.parse_args(namespace=argparse.Namespace(**dict.fromkeys(prior_names, omitted)))
    explicit_prior_names = {name for name in prior_names if getattr(args, name) is not omitted}
    for name in prior_names - explicit_prior_names:
        setattr(args, name, parser_defaults[name])
    args = apply_editing_type_prior_defaults(
        args, parser_defaults=parser_defaults, explicit_prior_names=explicit_prior_names
    )

    if args.chains < 2:
        raise ValueError("At least 2 chains are required for R-hat diagnostics.")
    if args.cores < 1:
        raise ValueError("--cores must be >= 1.")
    if args.min_refalt_depth < 1:
        raise ValueError("--min_refalt_depth must be >= 1.")
    if args.max_cells is not None and args.max_cells < 20:
        raise ValueError("--max_cells must be >= 20 when provided.")
    if args.draws <= 0 or args.tune <= 0:
        raise ValueError("--draws and --tune must be > 0.")
    if args.advi_iterations <= 0:
        raise ValueError("--advi_iterations must be > 0.")
    if not (0.0 < args.target_accept < 1.0):
        raise ValueError("--target_accept must be in (0, 1).")
    if not (0 < args.prior_edit_mean < 1):
        raise ValueError("--prior_edit_mean must be in (0, 1).")
    if not (0 < args.prior_other_mean < 1):
        raise ValueError("--prior_other_mean must be in (0, 1).")
    if args.prior_edit_sd <= 0 or args.prior_other_sd <= 0:
        raise ValueError("--prior_edit_sd and --prior_other_sd must be > 0.")
    if args.eta_other_mt_prior_sd <= 0 or args.eta_other_ribo_prior_sd <= 0:
        raise ValueError(
            "--eta_other_mt_prior_sd and --eta_other_ribo_prior_sd must be > 0."
        )
    if args.eta_phase_prior_sd <= 0:
        raise ValueError("--eta_phase_prior_sd must be > 0.")
    if args.other_batch_prior_sd <= 0:
        raise ValueError("--other_batch_prior_sd must be > 0.")
    if args.kappa_log_intercept_prior_sd <= 0:
        raise ValueError("--kappa_log_intercept_prior_sd must be > 0.")
    if args.kappa_log_library_depth_slope_prior_sd <= 0:
        raise ValueError("--kappa_log_library_depth_slope_prior_sd must be > 0.")
    if args.kappa_log_library_depth_slope_max_abs <= 0:
        raise ValueError("--kappa_log_library_depth_slope_max_abs must be > 0.")
    if (
        args.kappa_log_library_depth_slope_prior_sd
        > args.kappa_log_library_depth_slope_max_abs
    ):
        raise ValueError(
            "--kappa_log_library_depth_slope_prior_sd is implausibly large relative to --kappa_log_library_depth_slope_max_abs; "
            "this guardrail does not clip kappa slope draws; use stronger regularization instead."
        )
    if args.dm_alpha_offset <= 0:
        raise ValueError("--dm_alpha_offset must be > 0.")
    if args.prior_predictive_samples <= 0:
        raise ValueError("--prior_predictive_samples must be > 0.")
    if args.ppc_max_samples <= 0:
        raise ValueError("--ppc_max_samples must be > 0.")
    if not 0 < args.ppc_rate_tolerance < 1:
        raise ValueError("--ppc-rate-tolerance must be strictly between 0 and 1.")
    if args.ppc_plots is None:
        args.ppc_plots = args.ppc_mode
    if args.ppc_cell_chunk_size <= 0:
        raise ValueError("--ppc-cell-chunk-size must be positive.")
    if args.cell_posterior_draws <= 0:
        raise ValueError("--cell_posterior_draws must be > 0.")
    if args.rope_sd_fraction <= 0:
        raise ValueError("--rope_sd_fraction must be > 0.")
    if args.rope_min_halfwidth <= 0:
        raise ValueError("--rope_min_halfwidth must be > 0.")
    if args.lite and args.run_sensitivity:
        raise ValueError(
            "--lite is incompatible with --run_sensitivity because sensitivity pass 2 runs PPC."
        )

    one_rope_bound = (args.rope_low is None) != (args.rope_high is None)
    if one_rope_bound:
        raise ValueError("Specify both --rope_low and --rope_high, or neither.")
    if args.rope_mode == "manual":
        if args.rope_low is None or args.rope_high is None:
            raise ValueError("Manual ROPE mode requires --rope_low and --rope_high.")
    if args.rope_low is not None and args.rope_high is not None:
        if args.rope_low >= args.rope_high:
            raise ValueError("ROPE bounds must satisfy rope_low < rope_high.")
        if args.rope_mode == "adaptive":
            args.rope_mode = "manual"

    if args.sensitivity_draws <= 0 or args.sensitivity_tune <= 0:
        raise ValueError("--sensitivity_draws and --sensitivity_tune must be > 0.")
    if any(not np.isfinite(value) or value <= 0 for value in args.sensitivity_scales):
        raise ValueError("--sensitivity_scales must contain only finite positive multipliers.")

    return resolve_runtime_args(args)


def analyze(args: argparse.Namespace) -> None:
    names = OutputNames.from_args(args)
    output_root = Path(args.output_dir).resolve()
    out = ensure_output_dirs(output_root)
    configure_logging(output_root, args.verbose)
    set_plot_style()
    log_runtime_configuration(args)

    os.environ.setdefault("MPLCONFIGDIR", str((output_root / ".mpl_cache").resolve()))

    input_path = Path(args.input).resolve()
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    logging.info("Target file: %s", input_path)
    df = build_analysis_dataframe(
        target_path=input_path,
        group_col=args.group,
        batch_col=args.batch_col,
        phase_col=args.phase_col,
        min_refalt_depth=args.min_refalt_depth,
        seed=args.seed,
        max_cells=args.max_cells,
        allow_missing_group=args.allow_missing_group,
        allow_missing_phase=args.allow_missing_phase,
    )
    cov = encode_covariates(df)

    write_model_config(
        args,
        out["root"] / "run_config.json",
        cov=cov,
        df=df,
    )
    model = build_dirichlet_multinomial_model(df, cov, args)
    lite = bool(getattr(args, "lite", False))

    # Clean only after input/model validation, before generating this run's outputs.
    # Also remove stale optional tables and alternate figure formats on enabled runs.
    clean_managed_ppc_outputs(out["diagnostics"], out["figures"])
    report = out["root"] / "REPORT.md"
    if report.is_file() and not report.is_symlink():
        with report.open("rb") as f:
            generated_report = f.readline(len(_REPORT_TITLE) + 2).rstrip() == _REPORT_TITLE.encode()
        if generated_report:
            report.unlink(missing_ok=True)
    clean_managed_prior_predictive_outputs(out["diagnostics"], out["figures"])
    clean_managed_group_outputs(out["tables"], out["figures"])
    clean_managed_cell_outputs(out["tables"], out["figures"])
    clean_managed_sensitivity_outputs(out["diagnostics"])
    if lite:
        logging.info(
            "Lite mode enabled: skipping prior predictive checks, log-likelihood, PPC, and LOO-PIT."
        )
    elif args.run_prior_predictive:
        logging.info("Running prior predictive checks...")
        run_prior_predictive(
            model=model,
            observed=df,
            out_dir=out["diagnostics"],
            fig_format=args.fig_format,
            seed=args.seed,
            prior_samples=args.prior_predictive_samples, output_names=names.mode,
        )
    else:
        logging.warning(
            "Prior predictive checks were skipped (--no-run_prior_predictive). This is not recommended when concentration priors may induce strong over-dispersion."
        )

    logging.info(
        "Sampling posterior with %s...",
        "ADVI meanfield" if args.advi else "NumPyro NUTS",
    )
    idata = fit_model(model, args)
    idata.to_netcdf(out["root"] / "posterior_inference_data.nc")

    logging.info("Evaluating convergence...")
    warning_df = evaluate_convergence(idata, out["diagnostics"], args.fig_format)

    logging.info(names.text("Computing cell-level adjusted scEI posterior summaries..."))
    cell_post = compute_cell_posterior_draws(idata, df, cov, args)
    ppc_result: Optional[PosteriorPredictiveCheckResult] = None
    if lite:
        logging.info("Lite mode enabled: posterior predictive checks skipped.")
        ppc_df = pd.DataFrame(
            columns=[
                "statistic",
                "observed",
                "rep_mean",
                "rep_sd",
                "ppc_pvalue_upper",
                "ppc_pvalue_two_sided",
            ]
        )
    else:
        logging.info("Running posterior predictive checks...")
        ppc_result = run_posterior_predictive_checks(
            model=model,
            idata=idata,
            df=df,
            args=args,
            cell_post=cell_post,
            out_dir=out["diagnostics"],
            fig_format=args.fig_format,
            seed=args.seed,
            ppc_max_samples=args.ppc_max_samples,
            dm_alpha_offset=args.dm_alpha_offset,
            cov=cov,
        )
        ppc_df = ppc_result.summary_df

    names.table(cell_post.summary_df).to_csv(
        names.path(out["tables"] / "cell_adjusted_scei_posterior.csv"), index=False
    )
    plot_cell_summary(cell_post.summary_df, out["figures"], args.fig_format, output_names=names.mode)

    group_summary_df = None
    contrast_df = None
    contrast_method = None
    active_terms = active_formula_terms(cov, args)
    report_notes: List[str] = [
        "This DM cell workflow has no external background component. It uses the standard hierarchical representation theta_i ~ Dirichlet(alpha_i), y_i ~ Multinomial(n_i, theta_i), fit through the collapsed Dirichlet-Multinomial likelihood.",
        names.text("Cell-level scEI and p_other summaries are recovered exactly post hoc from the conjugate posterior theta_i | y_i, alpha_i ~ Dirichlet(alpha_i + y_i), without introducing a second dispersion layer beyond depth-varying kappa."),
        f"v5 uses the V02 structure with active terms for this analyzed data set: {formula_terms_description(active_terms)}.",
        "library_depth, mt_frac, and ribo_frac are standardized after count/depth filtering and max-cell subsampling, so coefficients are interpreted on the analyzed cell set.",
        names.text("Posterior summaries and PPC include p_other to assess P(others), editing-vs-P(others) coupling, and scEI/P(others) checks."),
        "Sampling diagnostics now additionally save `diagnostics/sampling_diagnostics.csv` with divergence counts, BFMI, tree-depth summaries, and mean acceptance rate.",
        "Sensitivity analysis uses ADVI meanfield for baseline and perturbation settings and runs basic PPC for promoted settings.",
    ]
    if lite:
        report_notes.append(
            names.text("Lite mode skipped prior predictive checks, log-likelihood computation, posterior predictive checks, and LOO-PIT; cell-level adjusted scEI and group contrasts were still generated from the fitted posterior.")
        )
    elif args.loo_pit_mode == "none":
        report_notes.append("LOO-PIT diagnostics were disabled by `--loo-pit-mode none`.")
    elif args.loo_pit_mode == "full":
        report_notes.append(
            "LOO-PIT outputs provide `loo_pit_edit_cond_refalt`, `loo_pit_alt_marginal_total`, and `loo_pit_other_marginal_total`, each with per-cell randomized PIT and Pareto-k gating."
        )
    else:
        report_notes.append(
            names.text("LOO-PIT outputs provide the primary scEI-targeted `loo_pit_edit_cond_refalt` diagnostic with per-cell randomized PIT and Pareto-k gating.")
        )
    report_notes.append(
        names.text("`tables/group_adjusted_scei_summary.csv` is model-based under the V02 edit structure, sigmoid(eta_edit_intercept + edit_group_effect). Observed-mix latent-cell summaries are also saved for descriptive comparison.")
    )

    if cov.has_group and args.group.lower() != "none":
        logging.info(
            "Computing group summaries and contrasts from model-based group effects..."
        )
        rope_low, rope_high, rope_desc = resolve_rope_bounds(
            args=args,
            p_edit_draws=cell_post.draws,
            groups=df["_group"].to_numpy(),
        )
        logging.info("ROPE bounds: [%.6f, %.6f] via %s", rope_low, rope_high, rope_desc)
        observed_mix_group_summary_df, observed_mix_contrast_df = (
            summarize_group_effects(
                p_edit_draws=cell_post.draws,
                groups=df["_group"].to_numpy(),
                rope_low=rope_low,
                rope_high=rope_high,
            )
        )
        model_group_summary = summarize_group_effects_from_model(
            idata=idata,
            cov=cov,
            df=df,
            args=args,
            rope_low=rope_low,
            rope_high=rope_high,
        )
        if model_group_summary is not None:
            group_summary_df = model_group_summary.summary_df
            contrast_df = model_group_summary.contrast_df
            contrast_method = model_group_summary.method
            if model_group_summary.batch_weight_df is not None:
                names.table(model_group_summary.batch_weight_df).to_csv(
                    names.path(out["tables"] / "group_contrast_batch_weights.csv"),
                    index=False,
                )
            if model_group_summary.phase_weight_df is not None:
                names.table(model_group_summary.phase_weight_df).to_csv(
                    names.path(out["tables"] / "group_contrast_phase_weights.csv"),
                    index=False,
                )
            if model_group_summary.depth_weight_df is not None:
                names.table(model_group_summary.depth_weight_df).to_csv(
                    names.path(out["tables"] / "group_contrast_depth_weights.csv"),
                    index=False,
                )
            if model_group_summary.support_df is not None:
                names.table(model_group_summary.support_df).to_csv(
                    names.path(out["tables"] / "group_contrast_support_grid.csv"),
                    index=False,
                )
            if model_group_summary.support_summary_df is not None:
                names.table(model_group_summary.support_summary_df).to_csv(
                    names.path(out["tables"] / "group_contrast_support_summary.csv"),
                    index=False,
                )
            plot_group_distributions(
                model_group_summary.group_draws,
                np.asarray(cov.group_labels),
                out["figures"],
                args.fig_format, output_names=names.mode,
            )
        else:
            group_summary_df = observed_mix_group_summary_df
            contrast_df = observed_mix_contrast_df
            plot_group_distributions(
                cell_post.draws,
                df["_group"].to_numpy(),
                out["figures"],
                args.fig_format, output_names=names.mode,
            )
            contrast_method = (
                names.text("latent_cell_posterior_based: empirical group mean of latent cell scEI draws sampled from "
                "theta_i | y_i, alpha_i ~ Dirichlet(alpha_i + y_i)")
            )
        contrast_method = (
            f"{contrast_method}; ROPE=[{rope_low:.6f}, {rope_high:.6f}] via {rope_desc}"
        )
        names.table(group_summary_df).to_csv(
            names.path(out["tables"] / "group_adjusted_scei_summary.csv"), index=False
        )
        names.table(contrast_df).to_csv(names.path(out["tables"] / "group_contrasts.csv"), index=False)
        names.table(observed_mix_group_summary_df).to_csv(
            names.path(out["tables"] / "group_adjusted_scei_summary_observed_mix.csv"), index=False
        )
        names.table(observed_mix_contrast_df).to_csv(
            names.path(out["tables"] / "group_contrasts_observed_mix.csv"), index=False
        )

    if args.run_sensitivity:
        logging.info("Running sensitivity analysis...")
        if ppc_result is None:
            raise RuntimeError(
                "Sensitivity analysis requires PPC artifacts and is incompatible with --lite."
            )
        baseline_artifacts = SensitivityBaselineArtifacts(
            warning_df=warning_df,
            ppc_result=ppc_result,
            cell_post=cell_post,
        )
        run_sensitivity(
            args,
            df,
            cov,
            out["diagnostics"],
            baseline_idata=idata,
            baseline_artifacts=baseline_artifacts,
        )

    render_quick_report(
        args=args,
        df=df,
        cov=cov,
        warning_df=warning_df,
        ppc_df=ppc_df,
        loo_pit_summary_df=None
        if ppc_result is None or ppc_result.loo_pit is None
        else ppc_result.loo_pit.summary_df,
        loo_pit_alt_marginal_total_summary_df=(
            None
            if ppc_result is None or ppc_result.loo_pit_alt_marginal_total is None
            else ppc_result.loo_pit_alt_marginal_total.summary_df
        ),
        loo_pit_other_marginal_total_summary_df=(
            None
            if ppc_result is None or ppc_result.loo_pit_other_marginal_total is None
            else ppc_result.loo_pit_other_marginal_total.summary_df
        ),
        group_contrast_df=contrast_df,
        group_contrast_method=contrast_method,
        additional_notes=report_notes,
        out_path=out["root"] / "REPORT.md",
        ppc_output_plan=None if ppc_result is None else ppc_result.output_plan,
        same_cell_card=None if ppc_result is None else ppc_result.scorecard,
    )

    logging.info("Analysis complete. Outputs written to: %s", out["root"])


def main() -> None:
    try:
        args = parse_args()
        ensure_required_backends()
        analyze(args)
    except KeyboardInterrupt:
        logging.error("Interrupted by user.")
        sys.exit(130)
    except Exception as exc:
        logging.exception("Fatal error: %s", exc)
        sys.exit(1)


if __name__ == "__main__":
    main()
