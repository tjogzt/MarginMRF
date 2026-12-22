#!/usr/bin/env python3
# Purpose: Run tau profile estimators (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP004: tau profile estimator and spacing sweep (marker score, anisotropic)."""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import MarginMRF
from marginmrf import marker_score
from marginmrf import simulate_margin
from marginmrf import estimate_signed_distance, fit_tau_profile

CONFIG_PATH = ROOT / "configs" / "EXP004_config_v01.json"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP004_tau_profile_metrics.csv"
SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP004_summary_v01.csv"
EXPERIMENT_DIR = ROOT / "experiments" / "EXP004_tau_profile"
WARNINGS_PATH = EXPERIMENT_DIR / "EXP004_warnings_v01.csv"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SOURCE = ROOT / "results" / "figures" / "source_data"

ESTIMATORS = [
    ("v0", "tau_v0_um"),
    ("corrected", "tau_corrected_um"),
    ("profile_mfield", "tau_profile_mfield_um"),
    ("profile_m0", "tau_profile_m0_um"),
    ("profile_true_s", "tau_profile_true_s_um"),
]

REQUIRED_METRIC_COLUMNS = [
    "geometry", "tau_true_um", "seed", "spacing_um", "n_nodes",
    "boundary_auc", "score_corr_mtrue", "n_band", "tau_v0_um",
    "tau_corrected_um", "tau_profile_mfield_um", "tau_profile_m0_um",
    "tau_profile_true_s_um", "profile_a", "profile_b", "profile_rmse",
    "profile_tau_se", "profile_status", "contour_mae_um",
]
EXTRA_METRIC_COLUMNS = [
    "median_gmag_band", "amplitude_est", "tau_status", "profile_n_used",
    "s_est_status", "profile_m0_status", "profile_true_s_status",
    "profile_true_s_n_used",
]
METRIC_COLUMNS = REQUIRED_METRIC_COLUMNS + EXTRA_METRIC_COLUMNS


def _targets(cfg):
    stem = FIG_MAIN / cfg["figure"]["name"]
    return {
        "metrics": METRICS_PATH,
        "summary": SUMMARY_PATH,
        "warnings": WARNINGS_PATH,
        "fig_pdf": Path(str(stem) + ".pdf"),
        "fig_png": Path(str(stem) + ".png"),
        "fig_source": FIG_SOURCE / (cfg["figure"]["name"] + "_source_data.csv"),
    }


def _guard_targets(targets):
    collisions = sorted(str(p) for p in targets.values() if p.exists())
    if collisions:
        print("REFUSING to overwrite existing EXP004 output paths:")
        for path in collisions:
            print("  COLLISION:", path)
        raise SystemExit(2)


def _finite_mean(values):
    arr = np.asarray(values, dtype=float)
    finite = np.isfinite(arr)
    return (float(arr[finite].mean()) if finite.any() else float("nan"),
            int(finite.sum()), int(arr.size))


# Patient-level percentile bootstrap with frozen seed and resample count.
def _bootstrap_ci(diffs, n_resamples, rng_seed, ci_level):
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) == 0:
        return float("nan"), float("nan")
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(rng_seed)
    idx = rng.integers(0, len(d), size=(n_resamples, len(d)))
    boots = d[idx].mean(axis=1)
    alpha = (1.0 - ci_level) / 2.0
    lo, hi = np.percentile(boots, [100.0 * alpha, 100.0 * (1.0 - alpha)])
    return float(lo), float(hi)


def run_fits(cfg):
    mp = cfg["model_params"]
    sp = cfg["simulation"]
    rows = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for spacing in cfg["spacings_um"]:
            for geometry in cfg["geometries"]:
                for tau in cfg["tau_true_um"]:
                    for seed in cfg["seeds"]:
                        sim = simulate_margin(
                            geometry=geometry, tau_um=float(tau),
                            spacing_um=float(spacing),
                            extent_um=float(cfg["extent_um"]),
                            n_genes=int(sp["n_genes"]), noise=float(sp["noise"]),
                            seed=int(seed),
                            fixed_loadings=bool(cfg["fixed_loadings"]))
                        if not cfg["fixed_loadings"]:
                            raise ValueError("EXP004 requires fixed_loadings=true")
                        n_nodes = len(sim["coords"])
                        if n_nodes != int(cfg["n_nodes_expected"][str(int(spacing))]):
                            raise AssertionError("n_nodes mismatch")
                        marker = marker_score(sim["X"], sim["tumor_marker_idx"],
                                              sim["stromal_marker_idx"])
                        out = MarginMRF(
                            n_domains=int(mp["n_domains"]),
                            beta0=float(mp["beta0"]),
                            kappa=float(mp["kappa"]),
                            lambda_couple=float(mp["lambda_couple"]),
                            anisotropic=True, n_iter=int(mp["n_iter"]),
                            seed=int(seed)
                        ).fit_predict(sim["X"], sim["coords"], marker)
                        if not np.isfinite(out["boundary_prob"]).all():
                            raise AssertionError(
                                f"non-finite boundary_prob: spacing={spacing} {geometry} "
                                f"tau={tau} seed={seed}")
                        if not np.isfinite(out["m_field"]).all():
                            raise AssertionError(
                                f"non-finite m_field: spacing={spacing} {geometry} "
                                f"tau={tau} seed={seed}")
                        if not np.isfinite(out["m0"]).all():
                            raise AssertionError("non-finite m0")
                        # Primary estimand: edge-level ROC-AUC against annotation truth.
                        boundary_auc = float(roc_auc_score(
                            sim["boundary_true"], out["boundary_prob"]))
                        score_corr = float(np.corrcoef(marker, sim["m_true"])[0, 1])
                        if not np.isfinite(boundary_auc) or not np.isfinite(score_corr):
                            raise AssertionError("non-finite boundary_auc or score_corr")
                        s_est, s_status = estimate_signed_distance(
                            sim["coords"], out["m_field"], float(spacing))
                        s_true = sim["signed_distance"]
                        if s_est is None:
                            contour_mae = float("nan")
                        else:
                            band = np.abs(s_true) <= float(cfg["contour_band_abs_s_true_le_um"])
                            contour_mae = float(np.mean(np.abs(s_est[band] - s_true[band])))
                        f_m = fit_tau_profile(s_est, out["m_field"],
                                              float(cfg["profile_s_max_um"]))
                        f_m0 = fit_tau_profile(s_est, out["m0"],
                                               float(cfg["profile_s_max_um"]))
                        f_t = fit_tau_profile(s_true, out["m_field"],
                                              float(cfg["profile_s_max_um"]))
                        rows.append({
                            "geometry": geometry,
                            "tau_true_um": int(tau),
                            "seed": int(seed),
                            "spacing_um": float(spacing),
                            "n_nodes": int(n_nodes),
                            "boundary_auc": boundary_auc,
                            "score_corr_mtrue": score_corr,
                            "n_band": int(out["n_band"]),
                            "tau_v0_um": float(out["tau_est_um"]),
                            "tau_corrected_um": float(out["tau_est_corrected_um"]),
                            "tau_profile_mfield_um": float(f_m["tau"]),
                            "tau_profile_m0_um": float(f_m0["tau"]),
                            "tau_profile_true_s_um": float(f_t["tau"]),
                            "profile_a": float(f_m["a"]),
                            "profile_b": float(f_m["b"]),
                            "profile_rmse": float(f_m["rmse"]),
                            "profile_tau_se": float(f_m["tau_se"]),
                            "profile_status": f_m["status"],
                            "contour_mae_um": contour_mae,
                            "median_gmag_band": float(out["median_gmag_band"]),
                            "amplitude_est": float(out["amplitude_est"]),
                            "tau_status": out["tau_status"],
                            "profile_n_used": int(f_m["n_used"]),
                            "s_est_status": s_status,
                            "profile_m0_status": f_m0["status"],
                            "profile_true_s_status": f_t["status"],
                            "profile_true_s_n_used": int(f_t["n_used"]),
                        })
    counts = Counter((w.category.__name__, str(w.message)) for w in caught)
    print(f"warnings captured: {sum(counts.values())} total")
    cats = Counter()
    for (category, _), n in counts.items():
        cats[category] += n
    print("warnings by category:", dict(sorted(cats.items())))
    print("warnings by category and message:")
    for (category, message), n in sorted(counts.items()):
        print(f"  {n:5d}  {category} | {message}")
    unexpected = [(c, m) for (c, m) in counts
                  if c != "RuntimeWarning" or "matmul" not in m]
    if unexpected:
        print("FINDING: unexpected warning category or message:", unexpected)
    return pd.DataFrame(rows), counts


def build_summary(metrics, cfg):
    rows = []
    # Patient-level percentile bootstrap with frozen seed and resample count.
    b = cfg["bootstrap"]
    for spacing in cfg["spacings_um"]:
        for tau in cfg["tau_true_um"]:
            block = metrics[(metrics["spacing_um"] == spacing)
                            & (metrics["tau_true_um"] == tau)]
            if len(block) != 30:
                raise AssertionError(f"expected 30 scenarios, got {len(block)}")
            ba_mean, ba_nf, ba_nt = _finite_mean(block["boundary_auc"])
            cm_mean, cm_nf, cm_nt = _finite_mean(block["contour_mae_um"])
            for estimator, col in ESTIMATORS:
                est = block[col].to_numpy(dtype=float)
                finite = np.isfinite(est)
                n_total = int(est.size)
                n_finite = int(finite.sum())
                if n_finite:
                    err = est[finite] - float(tau)
                    mean_est = float(est[finite].mean())
                    bias = float(err.mean())
                    mae = float(np.mean(np.abs(err)))
                    rmse = float(np.sqrt(np.mean(err * err)))
                    # Patient-level percentile bootstrap with frozen seed and resample count.
                    lo, hi = _bootstrap_ci(err, int(b["n_resamples"]),
                                           int(b["rng_seed"]), float(b["ci_level"]))
                else:
                    mean_est = bias = mae = rmse = lo = hi = float("nan")
                rows.append({
                    "spacing_um": float(spacing),
                    "tau_true_um": int(tau),
                    "estimator": estimator,
                    "n_total": n_total,
                    "n_finite": n_finite,
                    "n_nan": int(n_total - n_finite),
                    "mean_estimate_um": mean_est,
                    "bias_um": bias,
                    "mae_um": mae,
                    "rmse_um": rmse,
                    "bias_ci95_low_um": lo,
                    "bias_ci95_high_um": hi,
                    "mean_boundary_auc": ba_mean,
                    "boundary_auc_n_finite": ba_nf,
                    "boundary_auc_n_total": ba_nt,
                    "mean_contour_mae_um": cm_mean,
                    "contour_mae_n_finite": cm_nf,
                    "contour_mae_n_total": cm_nt,
                    # Patient-level percentile bootstrap with frozen seed and resample count.
                    "bootstrap_n_resamples": int(b["n_resamples"]),
                    "bootstrap_rng_seed": int(b["rng_seed"]),
                    "inferential_status": cfg["inferential_status"],
                })
    return pd.DataFrame(rows)


def validate_metrics(metrics, summary, cfg):
    if list(metrics.columns)[:len(REQUIRED_METRIC_COLUMNS)] != REQUIRED_METRIC_COLUMNS:
        raise AssertionError("required metric column order mismatch")
    if list(metrics.columns) != METRIC_COLUMNS:
        raise AssertionError("metric columns mismatch")
    if len(metrics) != int(cfg["n_fits"]):
        raise AssertionError("metrics row count mismatch")
    keys = ["geometry", "tau_true_um", "seed", "spacing_um"]
    if metrics.duplicated(keys).any():
        raise AssertionError("duplicate metric keys")
    for sp, expected in cfg["n_nodes_expected"].items():
        got = metrics.loc[metrics["spacing_um"] == float(sp), "n_nodes"].unique()
        if list(map(int, got)) != [int(expected)]:
            raise AssertionError("n_nodes mismatch by spacing")
    if not np.isfinite(metrics["boundary_auc"]).all():
        raise AssertionError("non-finite boundary_auc")
    if not np.isfinite(metrics["score_corr_mtrue"]).all():
        raise AssertionError("non-finite score_corr_mtrue")
    if not np.isfinite(metrics["n_band"]).all():
        raise AssertionError("non-finite n_band")
    ok = metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"]
    if not (metrics["tau_status"].to_numpy() == np.where(ok, "ok", "insufficient_band")).all():
        raise AssertionError("tau_status mismatch")
    v0_expected = np.where(ok, 1.0 / metrics["median_gmag_band"].to_numpy(dtype=float), np.nan)
    corr_expected = np.where(ok, metrics["amplitude_est"].to_numpy(dtype=float)
                             / metrics["median_gmag_band"].to_numpy(dtype=float), np.nan)
    if not np.allclose(metrics["tau_v0_um"].to_numpy(dtype=float), v0_expected, equal_nan=True):
        raise AssertionError("tau_v0_um formula mismatch")
    if not np.allclose(metrics["tau_corrected_um"].to_numpy(dtype=float), corr_expected, equal_nan=True):
        raise AssertionError("tau_corrected_um formula mismatch")
    print("validated metrics rows:", len(metrics))
    print("status counts:", metrics["profile_status"].value_counts().to_dict())
    print("s_est_status:", metrics["s_est_status"].value_counts().to_dict())
    print("NaN by estimator:", {name: int(metrics[col].isna().sum())
                               for name, col in ESTIMATORS})
    print("summary rows:", len(summary))
    return True


def make_figure(summary, cfg, targets):
    spacings = list(cfg["spacings_um"])
    taus = list(cfg["tau_true_um"])
    colours = {"v0": "#D55E00", "corrected": "#E69F00",
               "profile_mfield": "#0072B2", "profile_m0": "#009E73",
               "profile_true_s": "#CC79A7"}
    markers = {"v0": "o", "corrected": "s", "profile_mfield": "^",
               "profile_m0": "D", "profile_true_s": "v"}
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), constrained_layout=True)
    for ax, spacing in zip(axes, spacings):
        for estimator, _ in ESTIMATORS:
            g = summary[(summary["spacing_um"] == spacing)
                        & (summary["estimator"] == estimator)].sort_values("tau_true_um")
            ax.plot(taus, g["mean_estimate_um"], marker=markers[estimator],
                    color=colours[estimator], linewidth=1.3, markersize=4.5,
                    label=estimator)
        ax.plot(taus, taus, color="#555555", linewidth=1.2, linestyle="--",
                label="identity")
        ax.set_title(f"spacing {int(spacing)} um (n_nodes={int(cfg['n_nodes_expected'][str(int(spacing))])})",
                     fontsize=9)
        ax.set_xlabel("true tau (um)")
        ax.set_ylabel("mean estimated tau (um)")
        ax.set_xticks(taus)
        ax.grid(alpha=0.25, linewidth=0.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=6, fontsize=7,
               bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("EXP004 mean estimated tau vs true tau by estimator and spacing\n"
                 "marker score, anisotropic model; descriptive", fontsize=11)
    fig.savefig(str(targets["fig_pdf"]), bbox_inches="tight")
    fig.savefig(str(targets["fig_png"]), dpi=300, bbox_inches="tight")
    plt.close(fig)
    src = summary[["spacing_um", "tau_true_um", "estimator", "n_finite",
                   "n_total", "mean_estimate_um", "bias_um", "mae_um",
                   "rmse_um", "bias_ci95_low_um", "bias_ci95_high_um"]].copy()
    # Write deterministic output table for provenance tracking.
    src.to_csv(targets["fig_source"], index=False, float_format="%.12g")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    if int(cfg["n_fits"]) != (len(cfg["spacings_um"]) * len(cfg["geometries"])
                              * len(cfg["tau_true_um"]) * len(cfg["seeds"])):
        raise AssertionError("n_fits does not match design")
    if cfg["score_mode"] != "marker" or cfg["model"] != "anisotropic":
        raise AssertionError("EXP004 is marker + anisotropic only")
    targets = _targets(cfg)
    _guard_targets(targets)
    for p in (METRICS_PATH.parent, EXPERIMENT_DIR, FIG_MAIN, FIG_SOURCE):
        p.mkdir(parents=True, exist_ok=True)
    metrics, warning_counts = run_fits(cfg)
    summary = build_summary(metrics, cfg)
    validate_metrics(metrics, summary, cfg)
    warn_rows = [{"category": category, "message": message, "count": int(n)}
                 for (category, message), n in warning_counts.most_common()]
    warning_df = pd.DataFrame(warn_rows, columns=["category", "message", "count"])
    if args.dry_run:
        print("DRY-RUN complete; no output files written; rows", len(metrics),
              "summary rows", len(summary))
        return
    # Write deterministic output table for provenance tracking.
    metrics.to_csv(targets["metrics"], index=False, float_format="%.12g")
    summary.to_csv(targets["summary"], index=False, float_format="%.12g")
    warning_df.to_csv(targets["warnings"], index=False)
    make_figure(summary, cfg, targets)
    print("wrote:", ", ".join(str(p.relative_to(ROOT)) for p in targets.values()))
    print(f"elapsed_seconds: {time.time() - t0:.3f}")
    print("EXP004 complete")


if __name__ == "__main__":
    main()
