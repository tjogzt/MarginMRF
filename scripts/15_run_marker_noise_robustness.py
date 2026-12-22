#!/usr/bin/env python3
# Purpose: Run marker noise robustness (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP005: marker panel robustness under pre-registered degradations."""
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

CONFIG_PATH = ROOT / "configs" / "EXP005_config_v01.json"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP005_robustness_metrics.csv"
SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP005_summary_v01.csv"
EXPERIMENT_DIR = ROOT / "experiments" / "EXP005_marker_robustness"
WARNINGS_PATH = EXPERIMENT_DIR / "EXP005_warnings_v01.csv"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SOURCE = ROOT / "results" / "figures" / "source_data"

METRIC_COLUMNS = [
    "condition", "geometry", "tau_true_um", "seed", "model",
    "boundary_auc", "score_corr_mtrue", "n_band", "tau_v0_um",
    "tau_profile_mfield_um", "profile_status", "tau_status",
]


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
        print("REFUSING to overwrite existing EXP005 output paths:")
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
    conds = cfg["conditions"]
    rows = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for geometry in cfg["geometries"]:
            for tau in cfg["tau_true_um"]:
                for seed in cfg["seeds"]:
                    sim = simulate_margin(
                        geometry=geometry, tau_um=float(tau),
                        spacing_um=float(cfg["spacing_um"]),
                        extent_um=float(cfg["extent_um"]),
                        n_genes=int(sp["n_genes"]), noise=float(sp["noise"]),
                        seed=int(seed),
                        fixed_loadings=bool(cfg["fixed_loadings"]))
                    if not cfg["fixed_loadings"]:
                        raise ValueError("EXP005 requires fixed_loadings=true")
                    # Fixed random seed for deterministic reproduction.
                    unit_noise = np.random.default_rng(10000 + int(seed)).normal(
                        size=sim["X"].shape)
                    for c in conds:
                        name = c["condition"]
                        scale = float(c["noise_scale"])
                        Xc = sim["X"] if scale == 0.0 else (
                            sim["X"] + scale * unit_noise)
                        mscore = marker_score(Xc, np.asarray(c["tumor_idx"], dtype=int),
                                              np.asarray(c["stromal_idx"], dtype=int))
                        score_corr = float(np.corrcoef(mscore, sim["m_true"])[0, 1])
                        if not np.isfinite(score_corr):
                            raise AssertionError("non-finite score_corr_mtrue")
                        for model_name in cfg["models"]:
                            out = MarginMRF(
                                n_domains=int(mp["n_domains"]),
                                beta0=float(mp["beta0"]),
                                kappa=float(mp["kappa"]),
                                lambda_couple=float(mp["lambda_couple"]),
                                anisotropic=(model_name == "anisotropic"),
                                n_iter=int(mp["n_iter"]), seed=int(seed)
                            ).fit_predict(Xc, sim["coords"], mscore)
                            if not np.isfinite(out["boundary_prob"]).all():
                                raise AssertionError(
                                    f"non-finite boundary_prob: {name} {geometry} "
                                    f"tau={tau} seed={seed} {model_name}")
                            if not np.isfinite(out["m_field"]).all():
                                raise AssertionError(
                                    f"non-finite m_field: {name} {geometry} "
                                    f"tau={tau} seed={seed} {model_name}")
                            # Primary estimand: edge-level ROC-AUC against annotation truth.
                            boundary_auc = float(roc_auc_score(
                                sim["boundary_true"], out["boundary_prob"]))
                            if not np.isfinite(boundary_auc):
                                raise AssertionError("non-finite boundary_auc")
                            if model_name == "anisotropic":
                                s_est, _ = estimate_signed_distance(
                                    sim["coords"], out["m_field"],
                                    float(cfg["spacing_um"]))
                                prof = fit_tau_profile(
                                    s_est, out["m_field"],
                                    float(cfg["profile_s_max_um"]))
                                tau_profile = float(prof["tau"])
                                profile_status = prof["status"]
                            else:
                                tau_profile = float("nan")
                                profile_status = "not_applicable_isotropic"
                            rows.append({
                                "condition": name,
                                "geometry": geometry,
                                "tau_true_um": int(tau),
                                "seed": int(seed),
                                "model": model_name,
                                "boundary_auc": boundary_auc,
                                "score_corr_mtrue": score_corr,
                                "n_band": int(out["n_band"]),
                                "tau_v0_um": float(out["tau_est_um"]),
                                "tau_profile_mfield_um": tau_profile,
                                "profile_status": profile_status,
                                "tau_status": out["tau_status"],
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


def _summary_row(block, condition, tau_label, cfg):
    base = block[block["condition"] == condition]
    if tau_label != "all":
        base = base[base["tau_true_um"] == tau_label]
    wide = base.pivot(index=["geometry", "tau_true_um", "seed"],
                      columns="model", values="boundary_auc")
    if not {"anisotropic", "isotropic"}.issubset(wide.columns):
        raise AssertionError("missing model in summary block")
    if wide.isna().any().any():
        raise AssertionError("missing paired boundary_auc")
    diffs = (wide["anisotropic"] - wide["isotropic"]).to_numpy(dtype=float)
    n_total = int(diffs.size)
    finite = np.isfinite(diffs)
    n_finite = int(finite.sum())
    if n_finite:
        d = diffs[finite]
        d_mean = float(d.mean())
        d_median = float(np.median(d))
        frac_positive = float(np.mean(d > 0))
        # Patient-level percentile bootstrap with frozen seed and resample count.
        b = cfg["bootstrap"]
        ci_low, ci_high = _bootstrap_ci(
            d, int(b["n_resamples"]), int(b["rng_seed"]), float(b["ci_level"]))
    else:
        d_mean = d_median = frac_positive = ci_low = ci_high = float("nan")
    row = {
        "condition": condition,
        "aggregation_level": "overall" if tau_label == "all" else "per_tau",
        "tau_true_um": tau_label,
        "n_scenarios_total": n_total,
        "paired_auc_diff_mean": d_mean,
        "paired_auc_diff_median": d_median,
        "paired_auc_diff_fraction_positive": frac_positive,
        "paired_auc_diff_ci95_low": ci_low,
        "paired_auc_diff_ci95_high": ci_high,
        "paired_auc_diff_n_finite": n_finite,
        "paired_auc_diff_n_total": n_total,
    }
    for model_name in ("anisotropic", "isotropic"):
        sub = base[base["model"] == model_name]
        mean, nf, nt = _finite_mean(sub["boundary_auc"])
        row[f"mean_auc_{model_name}"] = mean
        row[f"auc_n_finite_{model_name}"] = nf
        row[f"auc_n_total_{model_name}"] = nt
    uniq = base.drop_duplicates(subset=["geometry", "tau_true_um", "seed"])
    sm, snf, snt = _finite_mean(uniq["score_corr_mtrue"])
    row["score_corr_mtrue_mean"] = sm
    row["score_corr_mtrue_n_finite"] = snf
    row["score_corr_mtrue_n_total"] = snt
    ap = base[base["model"] == "anisotropic"]
    est = ap["tau_profile_mfield_um"].to_numpy(dtype=float)
    tau = ap["tau_true_um"].to_numpy(dtype=float)
    f = np.isfinite(est)
    if f.any():
        err = est[f] - tau[f]
        row["tau_profile_bias_um_anisotropic"] = float(err.mean())
        row["tau_profile_mae_um_anisotropic"] = float(np.mean(np.abs(err)))
        row["mean_tau_profile_mfield_um_anisotropic"] = float(est[f].mean())
    else:
        row["tau_profile_bias_um_anisotropic"] = float("nan")
        row["tau_profile_mae_um_anisotropic"] = float("nan")
        row["mean_tau_profile_mfield_um_anisotropic"] = float("nan")
    row["tau_profile_n_finite_anisotropic"] = int(f.sum())
    row["tau_profile_n_total_anisotropic"] = int(est.size)
    # Patient-level percentile bootstrap with frozen seed and resample count.
    row["bootstrap_n_resamples"] = int(cfg["bootstrap"]["n_resamples"])
    row["bootstrap_rng_seed"] = int(cfg["bootstrap"]["rng_seed"])
    row["inferential_status"] = cfg["inferential_status"]
    return row


def build_summary(metrics, cfg):
    rows = []
    for c in cfg["conditions"]:
        cond = c["condition"]
        rows.append(_summary_row(metrics, cond, "all", cfg))
        for tau in cfg["tau_true_um"]:
            rows.append(_summary_row(metrics, cond, int(tau), cfg))
    return pd.DataFrame(rows)


def validate_metrics(metrics, summary, cfg):
    if list(metrics.columns) != METRIC_COLUMNS:
        raise AssertionError("metric columns mismatch")
    if len(metrics) != int(cfg["n_fits"]):
        raise AssertionError("metrics row count mismatch")
    keys = ["condition", "geometry", "tau_true_um", "seed", "model"]
    if metrics.duplicated(keys).any():
        raise AssertionError("duplicate metric keys")
    cond_names = [c["condition"] for c in cfg["conditions"]]
    if sorted(metrics["condition"].unique().tolist()) != sorted(cond_names):
        raise AssertionError("condition set mismatch")
    for cond in cond_names:
        if len(metrics[metrics["condition"] == cond]) != 240:
            raise AssertionError("condition row count mismatch")
    if not np.isfinite(metrics["boundary_auc"]).all():
        raise AssertionError("non-finite boundary_auc")
    if not np.isfinite(metrics["score_corr_mtrue"]).all():
        raise AssertionError("non-finite score_corr_mtrue")
    ok = metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"]
    if not (metrics["tau_status"].to_numpy() == np.where(ok, "ok", "insufficient_band")).all():
        raise AssertionError("tau_status mismatch")
    if not np.array_equal(np.isfinite(metrics["tau_v0_um"]).to_numpy(), ok.to_numpy()):
        raise AssertionError("tau_v0_um finite pattern mismatch with n_band threshold")
    aniso = metrics["model"] == "anisotropic"
    if not metrics.loc[~aniso, "tau_profile_mfield_um"].isna().all():
        raise AssertionError("profile populated for isotropic")
    if not (metrics.loc[~aniso, "profile_status"] == "not_applicable_isotropic").all():
        raise AssertionError("isotropic profile_status")
    if not metrics.loc[aniso, "profile_status"].isin(["ok", "insufficient_nodes",
                                                        "no_signed_distance"]).all():
        raise AssertionError("unexpected anisotropic profile_status")
    if len(summary) != 40:
        raise AssertionError("summary row count mismatch")
    print("validated metrics rows:", len(metrics))
    print("tau_status counts:", metrics["tau_status"].value_counts().to_dict())
    print("profile_status counts:", metrics["profile_status"].value_counts().to_dict())
    print("tau_profile NaN anisotropic:",
          int(metrics.loc[aniso, "tau_profile_mfield_um"].isna().sum()))
    print("summary rows:", len(summary))
    return True


def make_figure(summary, cfg, targets):
    order = [c["condition"] for c in cfg["conditions"]]
    x = np.arange(len(order))
    overall = summary[summary["aggregation_level"] == "overall"].copy()
    overall["condition"] = pd.Categorical(overall["condition"], categories=order, ordered=True)
    overall = overall.sort_values("condition")
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.7), constrained_layout=True)
    ax = axes[0]
    ax.plot(x, overall["mean_auc_anisotropic"], marker="o", color="#0072B2",
            linewidth=1.5, markersize=5, label="anisotropic")
    ax.plot(x, overall["mean_auc_isotropic"], marker="s", color="#D55E00",
            linewidth=1.5, markersize=5, label="isotropic")
    ax.set_ylabel("mean boundary AUC")
    ax.set_title("Mean boundary AUC by condition", fontsize=10)
    ax.legend(fontsize=7)
    ax2 = axes[1]
    mean = overall["paired_auc_diff_mean"].to_numpy(dtype=float)
    lo = overall["paired_auc_diff_ci95_low"].to_numpy(dtype=float)
    hi = overall["paired_auc_diff_ci95_high"].to_numpy(dtype=float)
    ax2.errorbar(x, mean, yerr=[mean - lo, hi - mean], fmt="o",
                 color="#CC79A7", ecolor="#444444", capsize=3, markersize=5,
                 linewidth=1.2)
    ax2.axhline(0.0, color="#666666", linewidth=0.8, linestyle="--")
    ax2.set_ylabel("paired AUC difference (anisotropic - isotropic)")
    ax2.set_title("Paired AUC difference by condition", fontsize=10)
    for a in axes:
        a.set_xticks(x)
        a.set_xticklabels(order, rotation=35, ha="right", fontsize=7.5)
        a.grid(alpha=0.25, linewidth=0.5)
        a.set_xlabel("condition (pre-registered order)")
    fig.suptitle(
        "EXP005 marker panel robustness: mean AUC and paired AUC difference by condition\n"
        # Patient-level percentile bootstrap with frozen seed and resample count.
        "120 paired scenarios per condition; whiskers: 95% bootstrap CI; descriptive",
        fontsize=11)
    fig.savefig(str(targets["fig_pdf"]), bbox_inches="tight")
    fig.savefig(str(targets["fig_png"]), dpi=300, bbox_inches="tight")
    plt.close(fig)
    src = overall[["condition", "n_scenarios_total", "mean_auc_anisotropic",
                   "mean_auc_isotropic", "paired_auc_diff_mean",
                   "paired_auc_diff_ci95_low", "paired_auc_diff_ci95_high",
                   "paired_auc_diff_fraction_positive"]].copy()
    # Write deterministic output table for provenance tracking.
    src.to_csv(targets["fig_source"], index=False, float_format="%.12g")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    expected = (len(cfg["conditions"]) * len(cfg["geometries"])
                * len(cfg["tau_true_um"]) * len(cfg["seeds"])
                * len(cfg["models"]))
    if int(cfg["n_fits"]) != expected:
        raise AssertionError("n_fits does not match design")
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
    print("EXP005 complete")


if __name__ == "__main__":
    main()
