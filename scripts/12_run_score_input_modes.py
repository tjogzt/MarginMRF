#!/usr/bin/env python3
# Purpose: Run score input modes (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP003: score construction with fixed gene loadings and provenance guards."""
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
from marginmrf import encoder_embedding, marker_score, select_pc_score
from marginmrf import simulate_margin

CONFIG_PATH = ROOT / "configs" / "EXP003_config_v01.json"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP003_score_metrics.csv"
SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP003_summary_v01.csv"
SUMMARY_OVERALL_PATH = ROOT / "results" / "metrics" / "EXP003_summary_overall_v01.csv"
CHOSEN_PC_PATH = ROOT / "results" / "metrics" / "EXP003_chosen_pc_v01.csv"
EXPERIMENT_DIR = ROOT / "experiments" / "EXP003_score_construction"
WARNINGS_PATH = EXPERIMENT_DIR / "EXP003_warnings_v01.csv"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SOURCE = ROOT / "results" / "figures" / "source_data"

METRIC_COLUMNS = [
    "geometry", "tau_true_um", "seed", "spacing_um", "score_mode", "model",
    "boundary_auc", "tau_est_um", "tau_est_corrected_um", "n_band",
    "median_gmag_band", "amplitude_est", "tau_status", "score_corr_mtrue",
    "chosen_pc",
]


def _targets(cfg):
    fig_stem = FIG_MAIN / cfg["figure"]["name"]
    return {
        "metrics": METRICS_PATH,
        "summary": SUMMARY_PATH,
        "summary_overall": SUMMARY_OVERALL_PATH,
        "chosen_pc": CHOSEN_PC_PATH,
        "warnings": WARNINGS_PATH,
        "fig_pdf": Path(str(fig_stem) + ".pdf"),
        "fig_png": Path(str(fig_stem) + ".png"),
        "fig_source": FIG_SOURCE / (cfg["figure"]["name"] + "_source_data.csv"),
    }


def _guard_targets(targets):
    collisions = sorted(str(p) for p in targets.values() if p.exists())
    if collisions:
        print("REFUSING to overwrite existing EXP003 output paths:")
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
        for geometry in cfg["geometries"]:
            for tau in cfg["tau_true_um"]:
                for seed in cfg["seeds"]:
                    sim = simulate_margin(
                        geometry=geometry, tau_um=float(tau),
                        spacing_um=float(cfg["spacing_um"]),
                        extent_um=float(sp["extent_um"]),
                        n_genes=int(sp["n_genes"]), noise=float(sp["noise"]),
                        seed=int(seed),
                        fixed_loadings=bool(cfg["fixed_loadings"]))
                    if not cfg["fixed_loadings"]:
                        raise ValueError("EXP003 requires fixed_loadings=true")
                    if len(sim["tumor_marker_idx"]) != int(cfg["marker_panel_size"]):
                        raise AssertionError("marker panel size mismatch")
                    H = encoder_embedding(sim["X"], sim["coords"])
                    marker = marker_score(sim["X"], sim["tumor_marker_idx"],
                                          sim["stromal_marker_idx"])
                    sel_score, chosen_pc, _ = select_pc_score(sim["X"], sim["coords"])
                    for score_mode in cfg["score_modes"]:
                        if score_mode == "oracle":
                            model_score = sim["malignant_score"]
                            corr_score = sim["malignant_score"]
                        elif score_mode == "pc1":
                            model_score = None
                            corr_score = H[:, 0]
                        elif score_mode == "marker":
                            model_score = marker
                            corr_score = marker
                        elif score_mode == "pc_selected":
                            model_score = sel_score
                            corr_score = sel_score
                        else:
                            raise ValueError(f"unknown score_mode: {score_mode}")
                        score_corr = float(np.corrcoef(corr_score, sim["m_true"])[0, 1])
                        if not np.isfinite(score_corr):
                            raise AssertionError("non-finite score_corr_mtrue")
                        chosen_value = int(chosen_pc) if score_mode == "pc_selected" else None
                        for model_name in cfg["models"]:
                            out = MarginMRF(
                                n_domains=int(mp["n_domains"]),
                                beta0=float(mp["beta0"]),
                                kappa=float(mp["kappa"]),
                                lambda_couple=float(mp["lambda_couple"]),
                                anisotropic=(model_name == "anisotropic"),
                                n_iter=int(mp["n_iter"]), seed=int(seed)
                            ).fit_predict(sim["X"], sim["coords"],
                                         malignant_score=model_score)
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
                            rows.append({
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
                                "score_corr_mtrue": score_corr,
                                "chosen_pc": chosen_value,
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


def _summary_row(block, score_mode, tau_label, cfg):
    base = block[block["score_mode"] == score_mode]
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
    uniq_score = base.drop_duplicates(subset=["geometry", "tau_true_um", "seed"])
    sm, snf, snt = _finite_mean(uniq_score["score_corr_mtrue"])
    row["score_corr_mtrue_mean"] = sm
    row["score_corr_mtrue_n_finite"] = snf
    row["score_corr_mtrue_n_total"] = snt
    nb_mean, nb_nf, nb_nt = _finite_mean(base["n_band"])
    row["n_band_mean"] = nb_mean
    row["n_band_n_finite"] = nb_nf
    row["n_band_n_total"] = nb_nt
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


def build_chosen_pc_table(metrics, cfg):
    sel = metrics[metrics["score_mode"] == "pc_selected"].drop_duplicates(
        subset=["geometry", "tau_true_um", "seed"])
    rows = []
    for tau in cfg["tau_true_um"]:
        sub = sel[sel["tau_true_um"] == tau]
        n = len(sub)
        for pc in range(int(cfg["model_params"]["n_components"])):
            rows.append({"score_mode": "pc_selected", "tau_true_um": int(tau),
                         "chosen_pc": pc,
                         "n_scenarios": int((sub["chosen_pc"] == pc).sum()),
                         "fraction": float((sub["chosen_pc"] == pc).mean())
                         if n else float("nan")})
    for pc in range(int(cfg["model_params"]["n_components"])):
        rows.append({"score_mode": "pc_selected", "tau_true_um": "all",
                     "chosen_pc": pc,
                     "n_scenarios": int((sel["chosen_pc"] == pc).sum()),
                     "fraction": float((sel["chosen_pc"] == pc).mean())
                     if len(sel) else float("nan")})
    return pd.DataFrame(rows)


def validate_metrics(metrics, cfg):
    if list(metrics.columns) != METRIC_COLUMNS:
        raise AssertionError(f"metrics columns mismatch: {list(metrics.columns)}")
    if len(metrics) != int(cfg["n_fits"]):
        raise AssertionError(f"metrics row count {len(metrics)} != {cfg['n_fits']}")
    keys = ["geometry", "tau_true_um", "seed", "score_mode", "model"]
    if metrics.duplicated(keys).any():
        raise AssertionError("duplicate metric keys")
    if not np.isfinite(metrics["boundary_auc"]).all():
        raise AssertionError("non-finite boundary_auc")
    if not np.isfinite(metrics["score_corr_mtrue"]).all():
        raise AssertionError("non-finite score_corr_mtrue")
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
        raise AssertionError("corrected tau inconsistent with formula")
    expected_v0 = np.where(
        metrics["n_band"] >= cfg["diagnostics"]["min_band_nodes"],
        1.0 / metrics["median_gmag_band"].to_numpy(dtype=float), np.nan)
    if not np.allclose(metrics["tau_est_um"].to_numpy(dtype=float),
                       expected_v0, equal_nan=True):
        raise AssertionError("v0 tau inconsistent with stored diagnostic")
    sel = metrics["score_mode"] == "pc_selected"
    if not metrics.loc[sel, "chosen_pc"].notna().all():
        raise AssertionError("missing chosen_pc for pc_selected")
    if not metrics.loc[~sel, "chosen_pc"].isna().all():
        raise AssertionError("chosen_pc present for non-pc_selected mode")
    cp = metrics.loc[sel, "chosen_pc"].to_numpy(dtype=float)
    if not np.isfinite(cp).all() or cp.min() < 0 or cp.max() >= 6:
        raise AssertionError("chosen_pc out of range")
    print("validated metrics rows:", len(metrics))
    print("NaN tau_est_um:", int(metrics["tau_est_um"].isna().sum()),
          "NaN tau_est_corrected_um:", int(metrics["tau_est_corrected_um"].isna().sum()))
    print("n_band<10 rows:", int((metrics["n_band"] < 10).sum()))
    print("selected pc distribution:", metrics.loc[sel].drop_duplicates(
        subset=["geometry", "tau_true_um", "seed"])["chosen_pc"].value_counts().sort_index().to_dict())
    return True


def make_figure(metrics, summary, cfg, targets):
    taus = list(cfg["tau_true_um"])
    x = np.arange(len(taus))
    score_modes = list(cfg["score_modes"])
    colours = {"oracle": "#D55E00", "pc1": "#0072B2", "marker": "#009E73",
               "pc_selected": "#CC79A7"}
    markers = {"oracle": "o", "pc1": "s", "marker": "^", "pc_selected": "D"}
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    for sm in score_modes:
        g = summary[summary["score_mode"] == sm].sort_values("tau_true_um")
        axes[0].plot(x, g["auc_mean_anisotropic"], marker=markers.get(sm, "o"),
                     color=colours.get(sm, "#333333"), linewidth=1.6,
                     markersize=5, label=sm)
        axes[1].errorbar(x, g["paired_auc_diff_mean"],
                         yerr=[g["paired_auc_diff_mean"] - g["paired_auc_diff_ci95_low"],
                               g["paired_auc_diff_ci95_high"] - g["paired_auc_diff_mean"]],
                         marker=markers.get(sm, "o"), color=colours.get(sm, "#333333"),
                         linewidth=1.4, capsize=2.5, markersize=4.5, label=sm)
    axes[0].set_title("Mean boundary AUC (anisotropic)", fontsize=10)
    axes[0].set_ylabel("Mean boundary AUC")
    axes[1].set_title("Paired AUC difference by score mode", fontsize=10)
    axes[1].set_ylabel("AUC difference (anisotropic - isotropic)")
    axes[1].axhline(0, color="#666666", linewidth=0.8, linestyle="--")
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels([str(int(t)) for t in taus])
        ax.set_xlabel("tau_true_um (um)")
        ax.grid(alpha=0.25, linewidth=0.5)
    axes[0].legend(fontsize=7, title="score_mode", title_fontsize=7)
    axes[1].legend(fontsize=7, title="score_mode", title_fontsize=7)
    fig.suptitle(
        "EXP003 score construction with fixed loadings: AUC by tau and paired difference\n"
        # Patient-level percentile bootstrap with frozen seed and resample count.
        "descriptive; seeds reused across geometries and tau; whiskers: 95% bootstrap CI",
        fontsize=11)
    fig.savefig(str(targets["fig_pdf"]))
    fig.savefig(str(targets["fig_png"]), dpi=300)
    plt.close(fig)
    src_rows = []
    for sm in score_modes:
        for tau in taus:
            r = summary[(summary["score_mode"] == sm)
                        & (summary["tau_true_um"] == tau)].iloc[0]
            src_rows.append({
                "score_mode": sm, "tau_true_um": int(tau),
                "n_scenarios_total": int(r["n_scenarios_total"]),
                "mean_boundary_auc_anisotropic": float(r["auc_mean_anisotropic"]),
                "paired_auc_diff_mean": float(r["paired_auc_diff_mean"]),
                "paired_auc_diff_ci95_low": float(r["paired_auc_diff_ci95_low"]),
                "paired_auc_diff_ci95_high": float(r["paired_auc_diff_ci95_high"]),
                "paired_auc_diff_fraction_positive": float(r["paired_auc_diff_fraction_positive"]),
            })
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(src_rows).to_csv(targets["fig_source"], index=False,
                                  float_format="%.12g")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    if int(cfg["n_fits"]) != (len(cfg["geometries"]) * len(cfg["tau_true_um"])
                              * len(cfg["seeds"]) * len(cfg["score_modes"])
                              * len(cfg["models"])):
        raise AssertionError("n_fits does not match design")
    targets = _targets(cfg)
    _guard_targets(targets)
    for p in (METRICS_PATH.parent, EXPERIMENT_DIR, FIG_MAIN, FIG_SOURCE):
        p.mkdir(parents=True, exist_ok=True)
    metrics, warning_counts = run_fits(cfg)
    summary, summary_overall = build_summaries(metrics, cfg)
    chosen_pc = build_chosen_pc_table(metrics, cfg)
    validate_metrics(metrics, cfg)
    warn_rows = [{"category": category, "message": message, "count": int(n)}
                 for (category, message), n in warning_counts.most_common()]
    warning_df = pd.DataFrame(warn_rows, columns=["category", "message", "count"])

    if args.dry_run:
        print("DRY-RUN complete; no files written; rows", len(metrics),
              "summary rows", len(summary), "chosen rows", len(chosen_pc))
        return
    # Write deterministic output table for provenance tracking.
    metrics.to_csv(targets["metrics"], index=False, float_format="%.12g")
    summary.to_csv(targets["summary"], index=False, float_format="%.12g")
    summary_overall.to_csv(targets["summary_overall"], index=False, float_format="%.12g")
    # Write deterministic output table for provenance tracking.
    chosen_pc.to_csv(targets["chosen_pc"], index=False, float_format="%.12g")
    warning_df.to_csv(targets["warnings"], index=False)
    make_figure(metrics, summary, cfg, targets)
    print("wrote:", ", ".join(str(p.relative_to(ROOT)) for p in targets.values()))
    print(f"elapsed_seconds: {time.time() - t0:.3f}")
    print("EXP003 complete")


if __name__ == "__main__":
    main()
