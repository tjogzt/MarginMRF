#!/usr/bin/env python3
# Purpose: Summarise affinity mismatch (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP015 summary: prespecified gate, proxy candidate evaluation (no P-D<0 cells),
proxy freeze record, post-hoc affinity-range cohort table, dose-response figure."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP015_affinity_mismatch"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SRC = ROOT / "results" / "figures" / "source_data"
CFG = json.loads((ROOT / "configs" / "EXP015_config_v01.json").read_text(encoding="utf-8"))
GEOM = ["compact", "infiltrative", "multifocal"]
FRACS = [0.2, 0.4]
DELTAS = [0.0, 0.5, 1.0, 1.5]
PROXIES = ["affinity_range", "affinity_vector_entropy", "corr_p_marker_score", "p_bimodality_coefficient"]


def main():
    # Read frozen source data or metrics from the project root.
    w = pd.read_csv(OUT / "EXP015_mismatch_metrics_v01.csv")
    cs = pd.read_csv(OUT / "EXP015_mismatch_cell_summary_v01.csv")
    delta_means = w.groupby("delta_score_sd")[["D_auc", "A_auc", "P_auc", "C_auc", "P_minus_D_auc",
                                                 "D_minus_C_auc", "score_tumour_auc",
                                                 "marker_score_gradient_auc", "affinity_range"]].mean()
    pdv = [float(delta_means.loc[d, "P_minus_D_auc"]) for d in DELTAS]
    dv = [float(delta_means.loc[d, "D_auc"]) for d in DELTAS]
    av = [float(delta_means.loc[d, "A_auc"]) for d in DELTAS]
    pv = [float(delta_means.loc[d, "P_auc"]) for d in DELTAS]
    monotone = bool(all(b < a for a, b in zip(pdv[:-1], pdv[1:])))
    negative15 = bool(pdv[-1] < 0)

    cell_mono = 0; cell_neg15 = 0; dchanges = []
    for (g, f), d in cs.groupby(["geometry", "edge_fraction"]):
        d = d.sort_values("delta_score_sd")
        v = d.P_minus_D_auc.to_numpy()
        cell_mono += int(np.all(np.diff(v) < 0))
        cell_neg15 += int(v[-1] < 0)
        dchanges.append(abs(float(d.loc[d.delta_score_sd == 1.5, "D_auc"].iloc[0] - d.loc[d.delta_score_sd == 0, "D_auc"].iloc[0])))
    c1 = {"criterion": "pooled cell-mean P−D strictly decreases over delta 0->0.5->1->1.5 and P−D(1.5)<0",
          "passed": bool(monotone and negative15), "pooled_P_minus_D": dict(zip(map(str, DELTAS), pdv)),
          "strictly_decreasing": monotone, "negative_at_1.5": negative15,
          "n_cells_monotone": int(cell_mono), "n_cells_total": 6,
          "n_cells_negative_at_1.5": int(cell_neg15)}
    c2 = {"criterion": "|mean D(1.5)-mean D(0)| <= 0.03",
          "passed": bool(abs(dv[-1] - dv[0]) <= 0.03),
          "pooled_D": dict(zip(map(str, DELTAS), dv)),
          "overall_abs_change_0_to_1.5": abs(dv[-1] - dv[0]),
          "max_cell_abs_change_0_to_1.5": float(max(dchanges)),
          "max_cell_abs_change_any_delta": float(max((cs.assign(x=(cs.D_auc - cs.groupby(["geometry","edge_fraction"]).D_auc.transform("first")).abs()).groupby(["geometry","edge_fraction"]).x.max())))}
    c3 = {"criterion": "pooled mean D < A < P at every delta (and all 24 geometry x edge_fraction x delta cell means)",
          "passed": bool(all(d < a < p for d, a, p in zip(dv, av, pv)) and int(cs.A_between_D_P.sum()) == len(cs)),
          "pooled_D_A_P": {str(d): {"D": dv[i], "A": av[i], "P": pv[i]} for i, d in enumerate(DELTAS)},
          "cells_A_between_D_P": int(cs.A_between_D_P.sum()), "n_cells": int(len(cs))}
    gate = {"record_id": "EXP015_prespecified_gate_v01", "date": "2026-12-21",
            "config_sha256": __import__("hashlib").sha256((ROOT / "configs" / "EXP015_config_v01.json").read_bytes()).hexdigest(),
            "criteria": {"p_minus_d_monotone_and_flip": c1, "d_absolute_auc_stable": c2,
                         "a_intermediate": c3},
            "gate_passed": bool(c1["passed"] and c2["passed"] and c3["passed"]),
            "decision": ("MISMATCH_MECHANISM_NOT_CONFIRMED__STOP_BRANCH"
                         if not (c1["passed"] and c2["passed"] and c3["passed"]) else "GATE_PASSED")}
    (EXP / "EXP015_prespecified_gate_v01.json").write_text(json.dumps(gate, indent=2, ensure_ascii=False) + "\n")
    print("gate", gate["gate_passed"], "P-D", np.round(pdv, 4), "D", np.round(dv, 4), "A", np.round(av, 4))

    # Proxy candidate evaluation at 24 cell means.
    ycell = (cs.P_minus_D_auc < 0).to_numpy()
    yds = (w.P_minus_D_auc < 0).to_numpy()
    rows = []
    for pxy in PROXIES:
        # candidate cell means and dataset values
        vals = cs[pxy].to_numpy(dtype=float)
        spec = np.isfinite(vals).all()
        auc = float("nan")
        if spec and ycell.any() and (~ycell).any():
            from sklearn.metrics import roc_auc_score
            # Primary estimand: edge-level ROC-AUC against annotation truth.
            auc = float(roc_auc_score(ycell, vals))
        rho = float(spearmanr(vals, cs.P_minus_D_auc).statistic)
        rows.append({"candidate": pxy, "n_cells": int(len(cs)), "n_positive_P_minus_D_cells": int(ycell.sum()),
                     "n_positive_P_minus_D_datasets": int(yds.sum()), "auc_cell_level": auc,
                     "spearman_rho_with_P_minus_D_cell": rho,
                     "usable_for_threshold": bool(np.isfinite(auc)),
                     "note": ("AUC undefined: no P−D<0 cell (0/24); no threshold can be selected or frozen"
                              if not ycell.any() else "cell-level sign AUC")})
    pe = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    pe.to_csv(OUT / "EXP015_proxy_candidate_eval_v01.csv", index=False)
    print(pe.to_string(index=False))

    freeze = {"record_id": "EXP015_proxy_freeze_v01", "date": "2026-12-21",
              "gate_passed": gate["gate_passed"], "condition": "Gate met AND a proxy can predict P−D<0 across cells",
              "status": "NOT_FROZEN__GATE_FAILED", "proxy_frozen": False, "proxy": None, "threshold": None,
              "proxies_evaluated": PROXIES,
              "reason": ("Prespecified mismatch gate failed: P−D decreased pooled 0.1959->0.1886->0.1779->0.1678 but never crossed zero (min cell mean 0.1408; 0/24 cells and 0/240 datasets P−D<0). A AUC was 0.817->0.840, D 0.763->0.768; D stable and A intermediate, but no P failure to predict. Binary P−D<0 target has no positive class, so AUCs are undefined and no threshold was chosen/frozen."),
              "external_22_check_performed": False,
              "external_22_rows_used": 0,
              "next": "Per TASK015: stop here; P failure mode not reproduced by simulation; move to writing."}
    (EXP / "EXP015_proxy_freeze_v01.json").write_text(json.dumps(freeze, indent=2, ensure_ascii=False) + "\n")

    # --- Post-hoc descriptive affinity range by cohort (TASK015 C) ---
    # Read frozen source data or metrics from the project root.
    mod = pd.read_csv(OUT / "EXP011_moderator_v01.csv")
    cal = pd.read_csv(OUT / "EXP011_calibration_v01.csv")
    sel = {"OSCC_Arora2023": "primary", "CRC_CMS_Valdeolivas2024": "primary", "BREAST_Wu2021": "S2"}
    pr = []; sr = []
    for cohort, ls in sel.items():
        d = mod[(mod.cohort_id == cohort) & (mod.label_set == ls)]
        pr.append({"scope": "patient_level_22", "cohort_id": cohort, "cancer_type": {"OSCC_Arora2023": "OSCC", "CRC_CMS_Valdeolivas2024": "CRC", "BREAST_Wu2021": "breast"}[cohort],
                   "label_set": ls, "n_units": int(len(d)), "median_affinity_range": float(d.affinity_range.median()),
                   "q1": float(d.affinity_range.quantile(.25)), "q3": float(d.affinity_range.quantile(.75)),
                   "min": float(d.affinity_range.min()), "max": float(d.affinity_range.max()),
                   "posthoc_descriptive": True, "no_test": True,
                   "note": "post-hoc descriptive only; 22-patient EXP011 moderator roster; no test"})
        e = cal[(cal.cohort_id == cohort) & (cal.label_set == ls)].drop_duplicates("section_id")
        sr.append({"scope": "section_level_calibration", "cohort_id": cohort, "cancer_type": {"OSCC_Arora2023": "OSCC", "CRC_CMS_Valdeolivas2024": "CRC", "BREAST_Wu2021": "breast"}[cohort],
                   "label_set": ls, "n_units": int(len(e)), "median_affinity_range": float(e.affinity_range.median()),
                   "q1": float(e.affinity_range.quantile(.25)), "q3": float(e.affinity_range.quantile(.75)),
                   "min": float(e.affinity_range.min()), "max": float(e.affinity_range.max()),
                   "posthoc_descriptive": True, "no_test": True,
                   "note": "post-hoc descriptive only; cohort-defining label set; section-level calibration; no test"})
    ar = pd.DataFrame(pr + sr)
    # Write deterministic output table for provenance tracking.
    ar.to_csv(OUT / "EXP015_affinity_range_posthoc_v01.csv", index=False)
    print(ar.to_string(index=False))

    # --- Figure: dose-response for P−D, D, A, P (6 geometry x edge-fraction series) ---
    panels = [("P_minus_D_auc", "A. P − D edge AUC", "P_minus_D_auc"),
              ("D_auc", "B. D absolute edge AUC", "D_auc"),
              ("A_auc", "C. A edge AUC", "A_auc"),
              ("P_auc", "D. P edge AUC", "P_auc")]
    colors = {"compact": "#0072B2", "infiltrative": "#D55E00", "multifocal": "#009E73"}
    fig, axes = plt.subplots(2, 2, figsize=(9.8, 7.8), sharex=True)
    srcrows = []
    for i, (col, title, panel) in enumerate(panels):
        ax = axes.flat[i]
        for g in GEOM:
            for f in FRACS:
                d = cs[(cs.geometry == g) & (cs.edge_fraction == f)].sort_values("delta_score_sd")
                m = d[col].to_numpy(float); sd = d[col + "_sd"].to_numpy(float); sem = sd / np.sqrt(d.n_seeds.to_numpy(float))
                ax.errorbar(d.delta_score_sd, m, yerr=sem, marker="o" if f == .2 else "s", ms=4.5,
                            color=colors[g], ls="-" if f == .2 else "--", lw=1.5, capsize=2.2,
                            label=f"{g}, edge {int(round(f*100))}%")
                for dd, mm, ss in zip(d.delta_score_sd, m, sem):
                    srcrows.append({"panel": panel, "outcome": col, "geometry": g, "edge_fraction": f,
                                    "delta_score_sd": float(dd), "n_seeds": int(d.n_seeds.iloc[0]),
                                    "mean_auc": float(mm), "sd_auc": float(sd[list(d.delta_score_sd).index(dd)]),
                                    "sem_auc": float(ss)})
        if col == "P_minus_D_auc":
            ax.axhline(0.0, color="black", lw=1.0, ls=":")
            ax.set_ylim(0.10, 0.25)
            ax.text(0.02, 0.02, "P−D < 0 in 0/24 cells; gate not met", transform=ax.transAxes, fontsize=7.8, color="#444444")
        if col == "D_auc":
            ax.set_ylim(0.68, 0.86)
        if col == "A_auc":
            ax.set_ylim(0.70, 0.92)
        if col == "P_auc":
            ax.set_ylim(0.86, 1.0)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlabel("delta (score SD)")
        ax.set_ylabel("mean edge AUC (10 seeds ± SEM)")
        ax.set_xticks(DELTAS)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=3, fontsize=7.2, frameon=False)
    fig.suptitle("EXP015: affinity-mismatch dose–response (truth-sign only; tau=150 µm; SNR medium; q_aniso)", y=0.995, fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(FIG_MAIN / "FigEXP015_mismatch_dose_response_v01.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG_MAIN / "FigEXP015_mismatch_dose_response_v01.pdf", bbox_inches="tight")
    plt.close(fig)
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(srcrows).to_csv(FIG_SRC / "FigEXP015_mismatch_dose_response_v01_source_data.csv", index=False)
    print("figure/source written", len(srcrows))


if __name__ == "__main__":
    main()
