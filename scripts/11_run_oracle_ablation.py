#!/usr/bin/env python3
# Purpose: Run oracle ablation (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP002: oracle-score ablation and tau estimator diagnostics."""
from __future__ import annotations

import json
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import MarginMRF
from marginmrf import simulate_margin

CONFIG_PATH = ROOT / "configs" / "EXP002_config_v01.json"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP002_ablation_metrics.csv"
SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP002_summary_v01.csv"
SUMMARY_OVERALL_PATH = ROOT / "results" / "metrics" / "EXP002_summary_overall_v01.csv"
TAU_DIAG_PATH = ROOT / "results" / "metrics" / "EXP002_tau_diagnostics_v01.csv"
EXPERIMENT_DIR = ROOT / "experiments" / "EXP002_oracle_ablation_diagnostics"
WARNINGS_PATH = EXPERIMENT_DIR / "EXP002_warnings_v01.csv"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SOURCE = ROOT / "results" / "figures" / "source_data"
EXAMPLE_STEM = FIG_MAIN / "FigEXP002_example_field_v01"
PAIRED_STEM = FIG_MAIN / "FigEXP002_paired_auc_diff_v01"
EXAMPLE_SOURCE = FIG_SOURCE / "FigEXP002_example_field_v01_source_data.csv"
PAIRED_SOURCE = FIG_SOURCE / "FigEXP002_paired_auc_diff_v01_source_data.csv"

METRIC_COLUMNS = [
    "geometry", "tau_true_um", "seed", "spacing_um", "score_mode",
    "model", "boundary_auc", "tau_est_um", "tau_est_corrected_um",
    "n_band", "median_gmag_band", "amplitude_est", "tau_status",
]


def _finite_mean(values):
    arr = np.asarray(values, dtype=float)
    finite = np.isfinite(arr)
    n_total = int(arr.size)
    n_finite = int(finite.sum())
    mean = float(arr[finite].mean()) if n_finite else float("nan")
    return mean, n_finite, n_total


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
    example = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for geometry in cfg["geometries"]:
            for tau in cfg["tau_true_um"]:
                for seed in cfg["seeds"]:
                    sim = simulate_margin(
                        geometry=geometry, tau_um=float(tau),
                        spacing_um=float(cfg["spacing_um"]),
                        extent_um=float(sp["extent_um"]),
                        n_genes=int(sp["n_genes"]), noise=float(sp["noise"]),
                        seed=int(seed))
                    for score_mode in cfg["score_modes"]:
                        if score_mode == "oracle":
                            malignant_score = sim["malignant_score"]
                        elif score_mode == "pc1":
                            malignant_score = None
                        else:
                            raise ValueError(f"unknown score_mode: {score_mode}")
                        for model_name in cfg["models"]:
                            out = MarginMRF(
                                n_domains=int(mp["n_domains"]),
                                beta0=float(mp["beta0"]),
                                kappa=float(mp["kappa"]),
                                lambda_couple=float(mp["lambda_couple"]),
                                anisotropic=(model_name == "anisotropic"),
                                n_iter=int(mp["n_iter"]), seed=int(seed)
                            ).fit_predict(sim["X"], sim["coords"],
                                         malignant_score=malignant_score)
                            if not np.isfinite(out["boundary_prob"]).all():
                                raise AssertionError(
                                    f"non-finite boundary_prob: {geometry} tau={tau} seed={seed} "
                                    f"score_mode={score_mode} model={model_name}")
                            if not np.isfinite(out["m_field"]).all():
                                raise AssertionError(
                                    f"non-finite m_field: {geometry} tau={tau} seed={seed} "
                                    f"score_mode={score_mode} model={model_name}")
                            # Primary estimand: edge-level ROC-AUC against annotation truth.
                            boundary_auc = float(roc_auc_score(
                                sim["boundary_true"], out["boundary_prob"]))
                            if not np.isfinite(boundary_auc):
                                raise AssertionError("non-finite boundary_auc")
                            row = {
                                "geometry": geometry,
                                "tau_true_um": int(tau),
                                "seed": int(seed),
                                "spacing_um": float(cfg["spacing_um"]),
                                "score_mode": score_mode,
                                "model": model_name,
                                "boundary_auc": boundary_auc,
                                "tau_est_um": float(out["tau_est_um"]),
                                "tau_est_corrected_um": float(out["tau_est_corrected_um"]),
                                "n_band": int(out["n_band"]),
                                "median_gmag_band": float(out["median_gmag_band"]),
                                "amplitude_est": float(out["amplitude_est"]),
                                "tau_status": out["tau_status"],
                            }
                            rows.append(row)
                            fe = cfg["figure_example"]
                            if (geometry == fe["geometry"]
                                    and int(tau) == int(fe["tau_true_um"])
                                    and int(seed) == int(fe["seed"])
                                    and score_mode == fe["score_mode"]
                                    and model_name == fe["model"]):
                                example = {"sim": sim, "out": out,
                                           "boundary_auc": boundary_auc}
    counts = Counter((w.category.__name__, str(w.message)) for w in caught)
    print(f"warnings captured: {sum(counts.values())} total")
    cats = Counter()
    for (category, message), n in counts.items():
        cats[category] += n
    print("warnings by category:", dict(sorted(cats.items())))
    print("warnings by category and message:")
    for (category, message), n in sorted(counts.items()):
        print(f"  {n:5d}  {category} | {message}")
    unexpected = [(c, m) for (c, m) in counts if c != "RuntimeWarning" or "matmul" not in m]
    if unexpected:
        print("FINDING: unexpected warning category or message:", unexpected)
    return pd.DataFrame(rows), counts, example


def _summary_row(block, score_mode, tau_label, cfg):
    base = block[block["score_mode"] == score_mode]
    if tau_label != "all":
        base = base[base["tau_true_um"] == tau_label]
    wide = base.pivot(index=["geometry", "tau_true_um", "seed"], columns="model",
                      values="boundary_auc")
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
        "score_mode": score_mode,
        "tau_true_um": tau_label,
        "aggregation_level": "all_tau" if tau_label == "all" else "per_tau",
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
        row[f"auc_mean_{model_name}"] = mean
        row[f"auc_n_finite_{model_name}"] = nf
        row[f"auc_n_total_{model_name}"] = nt
    for model_name in ("anisotropic", "isotropic"):
        sub = base[base["model"] == model_name]
        for kind, col in (("v0", "tau_est_um"),
                          ("corrected", "tau_est_corrected_um")):
            bias = (sub[col].to_numpy(dtype=float)
                    - sub["tau_true_um"].to_numpy(dtype=float))
            mean, nf, nt = _finite_mean(bias)
            row[f"tau_bias_{kind}_mean_{model_name}"] = mean
            row[f"tau_bias_{kind}_n_finite_{model_name}"] = nf
            row[f"tau_bias_{kind}_n_total_{model_name}"] = nt
    # Patient-level percentile bootstrap with frozen seed and resample count.
    row["bootstrap_n_resamples"] = int(cfg["bootstrap"]["n_resamples"])
    row["bootstrap_rng_seed"] = int(cfg["bootstrap"]["rng_seed"])
    row["inferential_status"] = cfg["inferential_status"]
    return row


def build_summaries(metrics, cfg):
    per_tau = []
    for score_mode in cfg["score_modes"]:
        for tau in cfg["tau_true_um"]:
            per_tau.append(_summary_row(metrics, score_mode, int(tau), cfg))
    overall = []
    for score_mode in cfg["score_modes"]:
        overall.append(_summary_row(metrics, score_mode, "all", cfg))
    return pd.DataFrame(per_tau), pd.DataFrame(overall)


def build_tau_diagnostics(metrics):
    rows = []
    for (score_mode, tau, model_name), g in metrics.groupby(
            ["score_mode", "tau_true_um", "model"], sort=True):
        nb = g["n_band"].to_numpy(dtype=float)
        finite_tau = np.isfinite(g["tau_est_um"].to_numpy(dtype=float))
        finite_corr = np.isfinite(g["tau_est_corrected_um"].to_numpy(dtype=float))
        finite_amp = np.isfinite(g["amplitude_est"].to_numpy(dtype=float))
        finite_gmag = np.isfinite(g["median_gmag_band"].to_numpy(dtype=float))
        rows.append({
            "score_mode": score_mode, "tau_true_um": int(tau),
            "model": model_name, "n_total": int(len(g)),
            "n_band_mean": float(np.mean(nb)),
            "n_band_q25": float(np.percentile(nb, 25)),
            "n_band_median": float(np.median(nb)),
            "n_band_q75": float(np.percentile(nb, 75)),
            "n_band_min": int(np.min(nb)), "n_band_max": int(np.max(nb)),
            "n_band_lt10": int(np.sum(nb < 10)),
            "n_finite_tau_est_um": int(finite_tau.sum()),
            "n_nan_tau_est_um": int((~finite_tau).sum()),
            "n_finite_tau_est_corrected_um": int(finite_corr.sum()),
            "n_nan_tau_est_corrected_um": int((~finite_corr).sum()),
            "n_finite_amplitude_est": int(finite_amp.sum()),
            "mean_amplitude_est": float(g["amplitude_est"].to_numpy(dtype=float)[finite_amp].mean()) if finite_amp.any() else float("nan"),
            "n_finite_median_gmag_band": int(finite_gmag.sum()),
            "mean_median_gmag_band": float(g["median_gmag_band"].to_numpy(dtype=float)[finite_gmag].mean()) if finite_gmag.any() else float("nan"),
        })
    return pd.DataFrame(rows)


def _add_scale_bar(ax, length_um, lim):
    x0 = lim * 0.52
    y0 = lim * 0.86
    ax.plot([x0, x0 + length_um], [y0, y0], color="black", linewidth=3.0,
            solid_capstyle="butt",
            path_effects=[patheffects.withStroke(linewidth=5, foreground="white")],
            zorder=5, clip_on=False)
    ax.text(x0 + length_um / 2.0, y0 + lim * 0.02, "500 um",
            ha="center", va="bottom", fontsize=8, zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=1.5))


def make_example_figure(example, example_row, cfg):
    sim = example["sim"]
    out = example["out"]
    coords = sim["coords"]
    lim = float(np.max(np.abs(coords)) + 100.0)
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), constrained_layout=True)
    panels = [
        (sim["m_true"], "True malignant field", "PuOr_r", -1.0, 1.0),
        (out["m_field"], "MarginMRF field", "PuOr_r", -1.0, 1.0),
        (out["boundary_prob"], "Boundary probability", "magma", 0.0,
         float(np.max(out["boundary_prob"]))),
    ]
    for ax, (vals, title, cmap, vmin, vmax) in zip(axes, panels):
        sc = ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=14,
                        cmap=cmap, vmin=vmin, vmax=vmax, linewidths=0)
        ax.set_title(title, fontsize=9)
        ax.set_aspect("equal")
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xlabel("um", fontsize=8)
        ax.set_ylabel("um", fontsize=8)
        ax.tick_params(labelsize=7)
        fig.colorbar(sc, ax=ax, shrink=0.85, pad=0.02)
        _add_scale_bar(ax, float(cfg["scale_bar_um"]), lim)
    fe = cfg["figure_example"]
    fig.suptitle(
        f"EXP002 example: {fe['geometry']}, tau={fe['tau_true_um']} um, "
        f"seed={fe['seed']}, {fe['score_mode']}, {fe['model']} "
        f"(boundary AUC={example_row['boundary_auc']:.4f})",
        fontsize=10)
    fig.savefig(str(EXAMPLE_STEM) + ".pdf")
    fig.savefig(str(EXAMPLE_STEM) + ".png", dpi=300)
    plt.close(fig)
    src = pd.DataFrame({
        "geometry": fe["geometry"], "tau_true_um": int(fe["tau_true_um"]),
        "seed": int(fe["seed"]), "score_mode": fe["score_mode"],
        "model": fe["model"], "x_um": coords[:, 0], "y_um": coords[:, 1],
        "m_true": sim["m_true"], "m_field": out["m_field"],
        "boundary_prob": out["boundary_prob"],
        "signed_distance_um": sim["signed_distance"],
        "boundary_true": sim["boundary_true"],
    })
    # Write deterministic output table for provenance tracking.
    src.to_csv(EXAMPLE_SOURCE, index=False, float_format="%.12g")


def make_paired_auc_figure(metrics, summary, cfg):
    taus = list(cfg["tau_true_um"])
    colours = {"oracle": "#D55E00", "pc1": "#0072B2"}
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.3), sharey=True,
                             constrained_layout=True)
    for ax, score_mode in zip(axes, cfg["score_modes"]):
        color = colours.get(score_mode, "#333333")
        for i, tau in enumerate(taus):
            sub = metrics[(metrics["score_mode"] == score_mode)
                          & (metrics["tau_true_um"] == tau)]
            wide = sub.pivot(index=["geometry", "seed"], columns="model",
                             values="boundary_auc")
            d = (wide["anisotropic"] - wide["isotropic"]).to_numpy(dtype=float)
            offsets = np.linspace(-0.14, 0.14, len(d))
            ax.scatter(np.full(len(d), i) + offsets, d, s=16, alpha=0.55,
                       color=color, linewidths=0, zorder=2)
            row = summary[(summary["score_mode"] == score_mode)
                          & (summary["tau_true_um"] == tau)].iloc[0]
            mean = float(row["paired_auc_diff_mean"])
            lo = float(row["paired_auc_diff_ci95_low"])
            hi = float(row["paired_auc_diff_ci95_high"])
            ax.errorbar(i, mean, yerr=[[mean - lo], [hi - mean]], fmt="D",
                        color="black", ecolor="black", elinewidth=1.2,
                        capsize=3, markersize=5.5, zorder=4)
        ax.axhline(0, color="#666666", linewidth=0.8, linestyle="--")
        ax.set_xticks(range(len(taus)))
        ax.set_xticklabels([str(t) for t in taus])
        ax.set_xlabel("tau_true_um (um)")
        ax.set_title(f"{score_mode} score", fontsize=10)
        # Patient-level percentile bootstrap with frozen seed and resample count.
        ax.text(0.02, 0.97, "dots: 30 paired scenarios per tau\ndiamond: mean; whisker: 95% bootstrap CI",
                transform=ax.transAxes, fontsize=6.8, va="top", ha="left")
    axes[0].set_ylabel("Boundary AUC difference\n(anisotropic - isotropic)")
    fig.suptitle(
        "EXP002 paired boundary AUC difference by tau and score mode\n"
        "descriptive; seeds reused across geometries and tau; not confirmatory",
        fontsize=11)
    fig.savefig(str(PAIRED_STEM) + ".pdf")
    fig.savefig(str(PAIRED_STEM) + ".png", dpi=300)
    plt.close(fig)

    wide = metrics.pivot(index=["score_mode", "tau_true_um", "geometry", "seed"],
                         columns="model", values="boundary_auc").reset_index()
    wide = wide.rename(columns={"anisotropic": "anisotropic_boundary_auc",
                                "isotropic": "isotropic_boundary_auc"})
    wide["paired_auc_diff"] = (wide["anisotropic_boundary_auc"]
                                - wide["isotropic_boundary_auc"])
    wide["spacing_um"] = float(cfg["spacing_um"])
    cols = ["paired_auc_diff_mean", "paired_auc_diff_median",
            "paired_auc_diff_fraction_positive", "paired_auc_diff_ci95_low",
            "paired_auc_diff_ci95_high", "paired_auc_diff_n_finite",
            "paired_auc_diff_n_total"]
    wide = wide.merge(summary[["score_mode", "tau_true_um"] + cols],
                      on=["score_mode", "tau_true_um"], how="left")
    wide = wide[["score_mode", "tau_true_um", "geometry", "seed",
                 "spacing_um", "anisotropic_boundary_auc",
                 "isotropic_boundary_auc", "paired_auc_diff"] + cols]
    # Write deterministic output table for provenance tracking.
    wide.to_csv(PAIRED_SOURCE, index=False, float_format="%.12g")


def validate_outputs(metrics, summary, diag, cfg):
    if list(metrics.columns) != METRIC_COLUMNS:
        raise AssertionError(f"metrics columns mismatch: {list(metrics.columns)}")
    if len(metrics) != int(cfg["n_fits"]):
        raise AssertionError(f"metrics row count {len(metrics)} != {cfg['n_fits']}")
    keys = ["geometry", "tau_true_um", "seed", "score_mode", "model"]
    if metrics.duplicated(keys).any():
        raise AssertionError("duplicate metric keys")
    if not np.isfinite(metrics["boundary_auc"]).all():
        raise AssertionError("non-finite boundary_auc in metrics")
    expect_status = np.where(metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"],
                             "ok", "insufficient_band")
    if not (metrics["tau_status"].to_numpy() == expect_status).all():
        raise AssertionError("tau_status inconsistent with n_band")
    expected_corrected = np.where(
        metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"],
        metrics["amplitude_est"].to_numpy() / metrics["median_gmag_band"].to_numpy(),
        np.nan)
    if not np.allclose(metrics["tau_est_corrected_um"].to_numpy(dtype=float),
                       expected_corrected, equal_nan=True):
        raise AssertionError("tau_est_corrected_um inconsistent with formula")
    expected_v0 = np.where(
        metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"],
        1.0 / metrics["median_gmag_band"].to_numpy(dtype=float), np.nan)
    if not np.allclose(metrics["tau_est_um"].to_numpy(dtype=float),
                       expected_v0, equal_nan=True):
        raise AssertionError("v0 tau_est_um inconsistent with stored diagnostic")
    print("validated metrics rows:", len(metrics))
    print("NaN tau_est_um:", int(metrics["tau_est_um"].isna().sum()),
          "NaN tau_est_corrected_um:", int(metrics["tau_est_corrected_um"].isna().sum()))
    print("n_band<10 rows:", int((metrics["n_band"] < 10).sum()))
    print("summary rows:", len(summary), "overall rows: see file",
          "tau diagnostic rows:", len(diag))


def main():
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    for p in (METRICS_PATH.parent, EXPERIMENT_DIR, FIG_MAIN, FIG_SOURCE):
        p.mkdir(parents=True, exist_ok=True)
    metrics, warning_counts, example = run_fits(cfg)
    if example is None:
        raise AssertionError("figure example fit was not captured")
    # Write deterministic output table for provenance tracking.
    metrics.to_csv(METRICS_PATH, index=False, float_format="%.12g")
    summary, summary_overall = build_summaries(metrics, cfg)
    summary.to_csv(SUMMARY_PATH, index=False, float_format="%.12g")
    # Write deterministic output table for provenance tracking.
    summary_overall.to_csv(SUMMARY_OVERALL_PATH, index=False, float_format="%.12g")
    diag = build_tau_diagnostics(metrics)
    diag.to_csv(TAU_DIAG_PATH, index=False, float_format="%.12g")
    warn_rows = [{"category": category, "message": message, "count": int(n)}
                 for (category, message), n in warning_counts.most_common()]
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(warn_rows, columns=["category", "message", "count"]).to_csv(
        WARNINGS_PATH, index=False)
    validate_outputs(metrics, summary, diag, cfg)
    fe = cfg["figure_example"]
    exmask = ((metrics["geometry"] == fe["geometry"])
              & (metrics["tau_true_um"] == fe["tau_true_um"])
              & (metrics["seed"] == fe["seed"])
              & (metrics["score_mode"] == fe["score_mode"])
              & (metrics["model"] == fe["model"]))
    example_row = metrics.loc[exmask].iloc[0]
    if not np.isclose(example["boundary_auc"], example_row["boundary_auc"]):
        raise AssertionError("example boundary_auc mismatch")
    make_example_figure(example, example_row, cfg)
    make_paired_auc_figure(metrics, summary, cfg)
    print("metrics:", METRICS_PATH.relative_to(ROOT))
    print("summary:", SUMMARY_PATH.relative_to(ROOT))
    print("summary_overall:", SUMMARY_OVERALL_PATH.relative_to(ROOT))
    print("tau_diagnostics:", TAU_DIAG_PATH.relative_to(ROOT))
    print("warnings_summary:", WARNINGS_PATH.relative_to(ROOT))
    print("figures:", EXAMPLE_STEM.relative_to(ROOT), PAIRED_STEM.relative_to(ROOT))
    print(f"elapsed_seconds: {time.time() - t0:.3f}")
    print("EXP002 complete")


if __name__ == "__main__":
    main()
