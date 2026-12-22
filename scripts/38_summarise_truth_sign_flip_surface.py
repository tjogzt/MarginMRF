#!/usr/bin/env python3
# Purpose: Summarise truth sign flip surface (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP014 / TASK014 summary: flip surfaces, sign-flip counts, factor effect share,
proxy-branch decision and flip-surface figure.  Reads only the simulation outputs."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP014_simulation_causal_moderators"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SRC = ROOT / "results" / "figures" / "source_data"
CFG = json.loads((ROOT / "configs" / "EXP014_config_v01.json").read_text(encoding="utf-8"))

GEOMETRIES = ["compact", "infiltrative", "multifocal"]
LABEL_VARIANTS = ["truth_sign", "exclude_band_100", "exclude_band_200"]
SNR_LEVELS = ["high", "medium", "low"]
TAUS = [25, 75, 150, 300]
FACTORS = {"tau_um": TAUS, "score_snr_level": SNR_LEVELS, "geometry": GEOMETRIES,
           "label_variant": LABEL_VARIANTS}
CONTRASTS = {"P_minus_D": "mean_P_minus_D_auc", "D_minus_C": "mean_D_minus_C_auc"}


def build_flip_surface(w):
    keys = ["label_variant", "band_um", "geometry", "score_snr_level", "quality_lambda", "tau_um"]
    g = w.groupby(keys, sort=False).agg(
        n_seeds=("seed", "nunique"),
        n_labelled=("n_labelled", "first"), n_edges=("n_edges", "first"),
        n_positive_edges=("n_positive_edges", "first"),
        mean_boundary_edge_prevalence=("boundary_edge_prevalence", "mean"),
        mean_label_prevalence=("label_prevalence", "mean"),
        mean_score_tumour_auc=("score_tumour_auc", "mean"),
        mean_score_corr_mtrue=("score_corr_mtrue", "mean"),
        mean_marker_score_gradient_auc=("marker_score_gradient_auc", "mean"),
        mean_m_field_q_aniso_gradient_auc=("m_field_q_aniso_gradient_auc", "mean"),
        mean_affinity_range=("affinity_range", "mean"),
        mean_D_auc=("D_auc", "mean"), mean_A_auc=("A_auc", "mean"),
        mean_P_auc=("P_auc", "mean"), mean_C_auc=("C_auc", "mean"),
        mean_D_auprc=("D_auprc", "mean"), mean_A_auprc=("A_auprc", "mean"),
        mean_P_auprc=("P_auprc", "mean"), mean_C_auprc=("C_auprc", "mean"),
        mean_P_minus_D_auc=("P_minus_D_auc", "mean"),
        mean_D_minus_C_auc=("D_minus_C_auc", "mean"),
        mean_P_minus_D_auprc=("P_minus_D_auprc", "mean"),
        mean_D_minus_C_auprc=("D_minus_C_auprc", "mean"),
        n_seeds_P_minus_D_positive=("P_minus_D_auc", lambda s: int((s > 0).sum())),
        n_seeds_D_minus_C_positive=("D_minus_C_auc", lambda s: int((s > 0).sum())),
        n_seeds_P_minus_D_negative=("P_minus_D_auc", lambda s: int((s < 0).sum())),
        n_seeds_D_minus_C_negative=("D_minus_C_auc", lambda s: int((s < 0).sum())),
    ).reset_index()
    g["sign_P_minus_D"] = np.sign(g.mean_P_minus_D_auc).astype(int)
    g["sign_D_minus_C"] = np.sign(g.mean_D_minus_C_auc).astype(int)
    # stable order: label variant, geometry, snr high->medium->low, tau
    order = {v: i for i, v in enumerate(LABEL_VARIANTS)}
    g["_o"] = g.label_variant.map(order); g["_os"] = g.score_snr_level.map({v: i for i, v in enumerate(SNR_LEVELS)})
    g["_og"] = g.geometry.map({v: i for i, v in enumerate(GEOMETRIES)})
    g = g.sort_values(["_o", "_og", "_os", "tau_um"]).drop(columns=["_o", "_os", "_og"]).reset_index(drop=True)
    # Write deterministic output table for provenance tracking.
    g.to_csv(OUT / "EXP014_flip_surface_v01.csv", index=False)
    return g


def sign_flip_summary(fc):
    rows = []
    for con, col in CONTRASTS.items():
        for factor, levels in FACTORS.items():
            others = [k for k in ["geometry", "label_variant", "score_snr_level", "tau_um"] if k != factor]
            strata = [g for _, g in fc.groupby(others, sort=False) if len(g) == len(levels)]
            n_adj = 0; n_net = 0; n_any = 0; spans = []
            for g in strata:
                v = g.set_index(factor)[col].reindex(levels).to_numpy(dtype=float)
                s = np.sign(v)
                ch = int(np.sum(s[:-1] != s[1:]))
                n_adj += ch
                if ch > 0: n_any += 1
                if (v.min() < 0 < v.max()) or (v.max() < 0 < v.min()):
                    n_net += 1
                spans.append(float(v.max() - v.min()))
            rows.append({"contrast": con, "factor": factor, "n_levels": len(levels),
                         "n_strata": len(strata), "n_strata_with_any_adjacent_sign_change": int(n_any),
                         "n_adjacent_sign_changes": int(n_adj),
                         "n_strata_with_both_positive_and_negative_levels": int(n_net),
                         "max_level_span": float(max(spans)) if spans else np.nan,
                         "mean_level_span": float(np.mean(spans)) if spans else np.nan})
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP014_sign_flip_summary_v01.csv", index=False)
    return out


def factor_effect(fc):
    rows = []
    for con, col in CONTRASTS.items():
        grand = float(fc[col].mean()); sst = float(((fc[col] - grand) ** 2).sum())
        for factor, levels in FACTORS.items():
            gm = fc.groupby(factor)[col].mean().reindex(levels)
            cnt = fc.groupby(factor)[col].size().reindex(levels).astype(float)
            ss = float((cnt * (gm - grand) ** 2).sum())
            rows.append({"contrast": con, "factor": factor, "n_levels": len(levels),
                         "eta_squared_cell_means": ss / sst if sst > 0 else np.nan,
                         "grand_mean": grand, "min_level_mean": float(gm.min()),
                         "max_level_mean": float(gm.max()),
                         "level_means": json.dumps({str(k): float(v) for k, v in gm.items()})})
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP014_factor_effect_v01.csv", index=False)
    return out


def make_figure(fc):
    # Long source data: mean over three geometries (30 datasets per cell).
    src = []
    for con in ["P_minus_D", "D_minus_C"]:
        for lv in LABEL_VARIANTS:
            for snr in SNR_LEVELS:
                for tau in TAUS:
                    d = fc[(fc.label_variant == lv) & (fc.score_snr_level == snr) & (fc.tau_um == tau)]
                    src.append({"figure_panel": con, "label_variant": lv, "score_snr_level": snr,
                                "quality_lambda": float(d.quality_lambda.iloc[0]), "tau_um": int(tau),
                                "mean_contrast_auc_across_geometries": float(d[CONTRASTS[con]].mean()),
                                "n_datasets": int(d.n_seeds.sum()),
                                "n_datasets_positive": int(d.apply(
                                    lambda r: (r.n_seeds_P_minus_D_positive if con == "P_minus_D" else r.n_seeds_D_minus_C_positive), axis=1).sum())})
    src = pd.DataFrame(src)
    # Write deterministic output table for provenance tracking.
    src.to_csv(FIG_SRC / "FigEXP014_flip_surface_v01_source_data.csv", index=False)

    # 3 label variants (rows) x 2 contrasts (columns); average over geometry.
    vals = {}
    for con in ["P_minus_D", "D_minus_C"]:
        for lv in LABEL_VARIANTS:
            a = src[(src.figure_panel == con) & (src.label_variant == lv)]
            M = a.pivot(index="score_snr_level", columns="tau_um", values="mean_contrast_auc_across_geometries").reindex(index=SNR_LEVELS, columns=TAUS)
            vals[(con, lv)] = M
    vmax = max(np.nanmax(np.abs(v.to_numpy())) for v in vals.values())
    fig, axes = plt.subplots(3, 2, figsize=(10.2, 10.2), sharex=True, sharey=True)
    for i, lv in enumerate(LABEL_VARIANTS):
        for j, con in enumerate(["P_minus_D", "D_minus_C"]):
            ax = axes[i, j]; M = vals[(con, lv)].to_numpy(dtype=float)
            im = ax.imshow(M, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax), aspect="auto")
            for r in range(M.shape[0]):
                for c in range(M.shape[1]):
                    ax.text(c, r, ("%+.3f" % M[r, c]).replace("+0.000", "0.000"),
                            ha="center", va="center", fontsize=7.8,
                            color="white" if abs(M[r, c]) > 0.6 * vmax else "black")
            ax.set_xticks(range(len(TAUS))); ax.set_xticklabels([str(t) for t in TAUS])
            ax.set_yticks(range(len(SNR_LEVELS))); ax.set_yticklabels([s + " (" + str(q) + ")" for s, q in zip(SNR_LEVELS, [0.6, 1.2, 2.0])])
            ax.set_title(("A" if con == "P_minus_D" else "B") + ". " + ("P − D" if con == "P_minus_D" else "D − C") + " | " + lv, loc="left", fontsize=9.5)
            if i == 2:
                ax.set_xlabel("tau (µm)")
            if j == 0:
                ax.set_ylabel("score SNR (quality λ)")
    cbar = fig.colorbar(im, ax=axes, location="right", shrink=0.75, pad=0.02)
    cbar.set_label("mean AUC contrast (10 seeds × 3 geometries)", fontsize=8.5)
    fig.suptitle("EXP014: sign surfaces of P−D and D−C across tau × score SNR × label variant (mean over geometry)",
                 fontsize=11.5, y=0.995)
    fig.text(0.5, 0.005, "Descriptive simulation only; no winner selection. Each cell = mean over 10 seeds × 3 geometries; values in source CSV.",
             ha="center", va="bottom", fontsize=8.2, color="#555555")
    fig.savefig(FIG_MAIN / "FigEXP014_flip_surface_v01.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG_MAIN / "FigEXP014_flip_surface_v01.pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote flip figure/source", src.shape)


def main():
    # Read frozen source data or metrics from the project root.
    w = pd.read_csv(OUT / "EXP014_factorial_metrics_wide_v01.csv")
    fc = build_flip_surface(w)
    sf = sign_flip_summary(fc)
    fe = factor_effect(fc)
    make_figure(fc)
    print("flip surface", fc.shape)
    print("sign flip summary\n", sf.to_string(index=False))
    print("factor effect\n", fe.to_string(index=False))


if __name__ == "__main__":
    main()
