#!/usr/bin/env python3
# Purpose: Run moderator analysis (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP013 / TASK013: post-hoc moderator analysis and absolute/panel summaries.

Uses only accepted EXP011/EXP008/EXP007 CSV outputs. No model fits and no refits.
Descriptive / hypothesis-generating only; no winner selection or redesign ranking."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "metrics"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SRC = ROOT / "results" / "figures" / "source_data"
EXP = ROOT / "experiments" / "EXP013_external_moderator"
CFG = json.loads((ROOT / "configs" / "EXP013_config_v01.json").read_text(encoding="utf-8"))

COHORTS = ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"]
LABEL_SETS = ["primary", "S1", "S2", "S3"]
DAPC = ["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]
BASE = ["marker_score_gradient", "m_field_q_aniso_gradient"]
CONTRASTS = ["A-C", "D-C", "P-D", "A-D"]
MODERATORS = ["marker_score_tumour_auc", "m_field_q_aniso_tumour_auc",
              "affinity_range", "boundary_edge_prevalence", "label_prevalence"]
MODERATOR_TARGETS = [
    {"cohort_id": "OSCC_Arora2023", "label_set": "primary", "cohort_label": "OSCC_primary", "n_patients": 10,
     "estimand": "primary: pure tumour vs non-tumour"},
    {"cohort_id": "CRC_CMS_Valdeolivas2024", "label_set": "primary", "cohort_label": "CRC_primary", "n_patients": 6,
     "estimand": "primary: pure tumour vs non-tumour"},
    {"cohort_id": "BREAST_Wu2021", "label_set": "S2", "cohort_label": "BREAST_S2", "n_patients": 6,
     "estimand": "S2: tumour-containing vs non-tumour (pre-specified breast sensitivity; NOT breast primary)"},
]


def r(name):
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(OUT / name)


PM = r("EXP011_patient_metrics_v01.csv")
CAL = r("EXP011_calibration_v01.csv")
CON = r("EXP011_contrasts_v01.csv")
EL = r("EXP011_eligibility_v01.csv")
HER = r("EXP011_her2st_reference_v01.csv")
E7 = r("EXP007_her2st_baselines_metrics.csv")
E8 = r("EXP008_her2st_metrics.csv")


# ---------------------------------------------------------------------------
# 1. Absolute-value full tables
# ---------------------------------------------------------------------------
def absolute_tables():
    rows, lrows = [], []
    for cid in COHORTS:
        for ls in LABEL_SETS:
            panels = ["epithelial_primary"] + (["breast_erbb2_sensitivity"] if cid == "BREAST_Wu2021" else [])
            for panel in panels:
                d = PM[(PM.cohort_id == cid) & (PM.label_set == ls) & (PM.panel == panel) &
                       (PM.level == "edge") & (PM.aggregation == "edge")].copy()
                # q_aniso D/A/P/C plus the two baseline scores (baseline marker has q_source=marker_score)
                sel = d[((d.edge_score.isin(DAPC)) & (d.q_source == "q_aniso")) |
                        ((d.edge_score.isin(BASE)) & (d.is_baseline == "yes"))].copy()
                if len(sel) != 6 * sel.patient_id.nunique():
                    raise AssertionError("absolute table group not complete: " + str((cid, ls, panel, len(sel))))
                npat = int(sel.patient_id.nunique())
                nsec = int(EL[(EL.cohort_id == cid) & (EL.label_set == ls) & (EL.eligible == "yes")].section_id.nunique())
                piv_a = sel.pivot_table(index="patient_id", columns="edge_score", values="auc", aggfunc="mean")
                piv_p = sel.pivot_table(index="patient_id", columns="edge_score", values="auprc", aggfunc="mean")
                if len(piv_a) != npat:
                    raise AssertionError("patient repeat rows in absolute pivot")
                out = {"cohort_id": cid, "label_set": ls, "panel": panel, "n_patients": npat, "n_sections": nsec}
                for sc, short in zip(DAPC, ["D", "A", "P", "C"]):
                    out[short + "_auc"] = float(piv_a[sc].mean())
                    out[short + "_auprc"] = float(piv_p[sc].mean())
                for sc, short in zip(BASE, ["marker_grad", "m_field_grad"]):
                    out[short + "_auc"] = float(piv_a[sc].mean())
                    out[short + "_auprc"] = float(piv_p[sc].mean())
                rows.append(out)
                for sc in DAPC + BASE:
                    for metric, piv in [("auc", piv_a), ("auprc", piv_p)]:
                        lrows.append({"cohort_id": cid, "label_set": ls, "panel": panel,
                                      "n_patients": npat, "n_sections": nsec, "edge_score": sc,
                                      "is_baseline": "yes" if sc in BASE else "no", "metric": metric,
                                      "patient_mean": float(piv[sc].mean()),
                                      "patient_median": float(piv[sc].median())})
    wide = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    wide.to_csv(OUT / "EXP013_absolute_values_v01.csv", index=False)
    pd.DataFrame(lrows).to_csv(OUT / "EXP013_absolute_values_long_v01.csv", index=False)
    print("absolute wide", wide.shape, "long", len(lrows))
    return wide


# ---------------------------------------------------------------------------
# 2. Moderator patient-level dataset and Spearman analysis
# ---------------------------------------------------------------------------
def moderator_table():
    parts = []
    for t in MODERATOR_TARGETS:
        cid, ls = t["cohort_id"], t["label_set"]
        c = CAL[(CAL.panel == "epithelial_primary") & (CAL.cohort_id == cid) & (CAL.label_set == ls)].copy()
        if c.empty:
            raise AssertionError("no calibration rows for " + cid + " " + ls)
        c["section_id"] = c["section_id"].astype(str)
        g = c.groupby("patient_id").agg(
            n_sections=("section_id", "nunique"),
            section_ids=("section_id", lambda s: ";".join(sorted(s.astype(str)))),
            marker_score_tumour_auc=("marker_score_tumour_auc", "mean"),
            m_field_q_aniso_tumour_auc=("m_field_q_aniso_tumour_auc", "mean"),
            affinity_range=("affinity_range", "mean"),
            boundary_edge_prevalence=("boundary_edge_prevalence", "mean"),
            label_prevalence=("label_prevalence", "mean"),
        ).reset_index()
        d = PM[(PM.panel == "epithelial_primary") & (PM.cohort_id == cid) & (PM.label_set == ls) &
               (PM.level == "edge") & (PM.aggregation == "edge")].copy()
        sel = d[((d.edge_score.isin(DAPC)) & (d.q_source == "q_aniso")) |
                ((d.edge_score.isin(BASE)) & (d.is_baseline == "yes"))].copy()
        piv_a = sel.pivot_table(index="patient_id", columns="edge_score", values="auc", aggfunc="mean")
        piv_p = sel.pivot_table(index="patient_id", columns="edge_score", values="auprc", aggfunc="mean")
        m = g.merge(piv_a.add_prefix("AUC_").reset_index(), on="patient_id", how="left")
        m = m.merge(piv_p.add_prefix("AUPRC_").reset_index(), on="patient_id", how="left")
        if len(m) != t["n_patients"] or m.isna().any().any():
            raise AssertionError("moderator table missing/mismatch " + cid + " " + ls)
        # readability columns
        m["cohort_id"] = cid; m["label_set"] = ls; m["cohort_label"] = t["cohort_label"]
        m["estimand_note"] = t["estimand"]
        m["D_auc"] = m["AUC_D_disagreement"]; m["A_auc"] = m["AUC_A_affinity_expected"]
        m["P_auc"] = m["AUC_P_tumour_state"]; m["C_auc"] = m["AUC_C_current_product"]
        m["D_auprc"] = m["AUPRC_D_disagreement"]; m["A_auprc"] = m["AUPRC_A_affinity_expected"]
        m["P_auprc"] = m["AUPRC_P_tumour_state"]; m["C_auprc"] = m["AUPRC_C_current_product"]
        m["marker_score_gradient_auc"] = m["AUC_marker_score_gradient"]
        m["m_field_q_aniso_gradient_auc"] = m["AUC_m_field_q_aniso_gradient"]
        for c, a, b in [("A_minus_C", "A_affinity_expected", "C_current_product"),
                        ("D_minus_C", "D_disagreement", "C_current_product"),
                        ("P_minus_D", "P_tumour_state", "D_disagreement"),
                        ("A_minus_D", "A_affinity_expected", "D_disagreement")]:
            m[c + "_auc"] = m["AUC_" + a] - m["AUC_" + b]
            m[c + "_auprc"] = m["AUPRC_" + a] - m["AUPRC_" + b]
        parts.append(m)
    mod = pd.concat(parts, ignore_index=True)
    # enforce cohort order
    order = {"OSCC_Arora2023": 0, "CRC_CMS_Valdeolivas2024": 1, "BREAST_Wu2021": 2}
    mod["_o"] = mod.cohort_id.map(order)
    mod = mod.sort_values(["_o", "patient_id"]).drop(columns="_o").reset_index(drop=True)
    cols = ["cohort_id", "label_set", "cohort_label", "patient_id", "n_sections", "section_ids",
            "marker_score_tumour_auc", "m_field_q_aniso_tumour_auc", "affinity_range",
            "boundary_edge_prevalence", "label_prevalence",
            "D_auc", "A_auc", "P_auc", "C_auc", "marker_score_gradient_auc", "m_field_q_aniso_gradient_auc",
            "A_minus_C_auc", "D_minus_C_auc", "P_minus_D_auc", "A_minus_D_auc",
            "D_auprc", "A_auprc", "P_auprc", "C_auprc",
            "A_minus_C_auprc", "D_minus_C_auprc", "P_minus_D_auprc", "A_minus_D_auprc",
            "estimand_note"]
    mod = mod[cols]
    if len(mod) != 22:
        raise AssertionError("moderator rows !=22: " + str(len(mod)))
    # Write deterministic output table for provenance tracking.
    mod.to_csv(OUT / "EXP011_moderator_v01.csv", index=False)
    print("moderator rows", len(mod), "cohort counts", mod.cohort_id.value_counts().to_dict())
    return mod


def moderator_spearman(mod):
    out = []
    scopes = [("pooled_22_mixed_label_sets", "ALL_COHORTS_MIXED", "OSCC=primary; CRC=primary; BREAST=S2", mod)]
    for t in MODERATOR_TARGETS:
        sub = mod[mod.cohort_id == t["cohort_id"]].copy()
        scopes.append(("within_cohort", t["cohort_id"], t["label_set"], sub))
    for scope, cid, ls, d in scopes:
        for mv in MODERATORS:
            for con in CONTRASTS:
                col = con.replace("-", "_minus_") + "_auc"
                rr, pp = spearmanr(d[mv].to_numpy(), d[col].to_numpy())
                out.append({"scope": scope, "cohort_id": cid, "label_set": ls,
                            "n_patients": int(len(d)), "moderator": mv, "contrast": con,
                            "spearman_rho": float(rr), "p_value_two_sided_unadjusted": float(pp),
                            "evidence_role": ("hypothesis_generating_only; pooled mixes cohorts/label sets"
                                              if scope == "pooled_22_mixed_label_sets" else
                                              "hypothesis_generating_only; within-cohort descriptive")})
    sp = pd.DataFrame(out)
    # Write deterministic output table for provenance tracking.
    sp.to_csv(OUT / "EXP013_moderator_spearman_v01.csv", index=False)

    # sign-group summary: directly asks whether score AUC differs by contrast sign
    sg = []
    for con in CONTRASTS:
        col = con.replace("-", "_minus_") + "_auc"
        pos = mod[mod[col] > 0]; neg = mod[mod[col] < 0]; zero = mod[mod[col] == 0]
        sg.append({"contrast": con, "n_positive": len(pos), "n_negative": len(neg), "n_zero": len(zero),
                   "median_score_auc_positive": float(pos.marker_score_tumour_auc.median()) if len(pos) else np.nan,
                   "mean_score_auc_positive": float(pos.marker_score_tumour_auc.mean()) if len(pos) else np.nan,
                   "median_score_auc_negative": float(neg.marker_score_tumour_auc.median()) if len(neg) else np.nan,
                   "mean_score_auc_negative": float(neg.marker_score_tumour_auc.mean()) if len(neg) else np.nan,
                   "median_mfield_auc_positive": float(pos.m_field_q_aniso_tumour_auc.median()) if len(pos) else np.nan,
                   "median_mfield_auc_negative": float(neg.m_field_q_aniso_tumour_auc.median()) if len(neg) else np.nan})
    sg = pd.DataFrame(sg)
    # Write deterministic output table for provenance tracking.
    sg.to_csv(OUT / "EXP013_moderator_sign_groups_v01.csv", index=False)
    print("spearman rows", len(sp), "focus:")
    print(sp[sp.moderator.eq("marker_score_tumour_auc") & sp.contrast.isin(["P-D", "D-C"])][
        ["scope", "cohort_id", "n_patients", "contrast", "spearman_rho", "p_value_two_sided_unadjusted"]].to_string(index=False))
    return sp, sg


# ---------------------------------------------------------------------------
# 3. S1 test
# ---------------------------------------------------------------------------
def s1_tables():
    rows = []
    for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024"]:
        for ls in ["primary", "S1"]:
            d = PM[(PM.panel == "epithelial_primary") & (PM.cohort_id == cid) & (PM.label_set == ls) &
                   (PM.level == "edge") & (PM.aggregation == "edge")].copy()
            sel = d[((d.edge_score.isin(DAPC)) & (d.q_source == "q_aniso")) |
                    ((d.edge_score.isin(BASE)) & (d.is_baseline == "yes"))].copy()
            rows.append((cid, ls, sel))
    # score-level comparisons
    srows = []
    for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024"]:
        for sc in DAPC + BASE:
            a0 = [x[2] for x in rows if x[0] == cid and x[1] == "primary" and (x[2].edge_score == sc).any()][0]
            a1 = [x[2] for x in rows if x[0] == cid and x[1] == "S1" and (x[2].edge_score == sc).any()][0]
            x0 = a0[a0.edge_score == sc]; x1 = a1[a1.edge_score == sc]
            srows.append({"cohort_id": cid, "edge_score": sc,
                          "n_patients": int(x0.patient_id.nunique()),
                          "auc_primary": float(x0.auc.mean()), "auc_s1": float(x1.auc.mean()),
                          "auc_s1_minus_primary": float(x1.auc.mean() - x0.auc.mean()),
                          "auprc_primary": float(x0.auprc.mean()), "auprc_s1": float(x1.auprc.mean()),
                          "auprc_s1_minus_primary": float(x1.auprc.mean() - x0.auprc.mean())})
    scdf = pd.DataFrame(srows)
    # Write deterministic output table for provenance tracking.
    scdf.to_csv(OUT / "EXP013_s1_score_comparison_v01.csv", index=False)

    # contrast comparison (AUC and AUPRC)
    cc = CON[(CON.panel == "epithelial_primary") & (CON.label_set.isin(["primary", "S1"])) &
             (CON.metric.isin(["auc", "auprc"])) & (CON.contrast.isin(CONTRASTS))].copy()
    crows = []
    for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024"]:
        for con in CONTRASTS:
            for metric in ["auc", "auprc"]:
                a = cc[(cc.cohort_id == cid) & (cc.contrast == con) & (cc.metric == metric) & (cc.label_set == "primary")]
                b = cc[(cc.cohort_id == cid) & (cc.contrast == con) & (cc.metric == metric) & (cc.label_set == "S1")]
                if len(a) != 1 or len(b) != 1:
                    raise AssertionError("S1 contrast row missing " + str((cid, con, metric)))
                a = a.iloc[0]; b = b.iloc[0]
                crows.append({"cohort_id": cid, "contrast": con, "metric": metric,
                              "n_patients": int(a.n_patients),
                              # Patient-level percentile bootstrap with frozen seed and resample count.
                              "primary_mean": float(a.patient_mean), "primary_ci_low": float(a.bootstrap_ci_low),
                              "primary_ci_high": float(a.bootstrap_ci_high), "primary_n_positive": int(a.n_positive),
                              "s1_mean": float(b.patient_mean), "s1_ci_low": float(b.bootstrap_ci_low),
                              # Patient-level percentile bootstrap with frozen seed and resample count.
                              "s1_ci_high": float(b.bootstrap_ci_high), "s1_n_positive": int(b.n_positive),
                              "s1_minus_primary": float(b.patient_mean - a.patient_mean)})
    ccdf = pd.DataFrame(crows)
    # Write deterministic output table for provenance tracking.
    ccdf.to_csv(OUT / "EXP013_s1_contrast_comparison_v01.csv", index=False)

    # calibration comparison: score AUC strength between primary and S1 labels
    crows2 = []
    for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024"]:
        for ls in ["primary", "S1"]:
            c = CAL[(CAL.panel == "epithelial_primary") & (CAL.cohort_id == cid) & (CAL.label_set == ls)]
            pm = c.groupby("patient_id").marker_score_tumour_auc.mean()
            crows2.append({"cohort_id": cid, "label_set": ls, "n_sections": int(c.section_id.nunique()),
                           "n_patients": int(c.patient_id.nunique()),
                           "marker_score_auc_section_median": float(c.marker_score_tumour_auc.median()),
                           "marker_score_auc_section_mean": float(c.marker_score_tumour_auc.mean()),
                           "marker_score_auc_patient_mean": float(pm.mean()),
                           "marker_score_auc_patient_median": float(pm.median()),
                           "label_prevalence_median": float(c.label_prevalence.median()),
                           "boundary_edge_prevalence_median": float(c.boundary_edge_prevalence.median()),
                           "affinity_range_median": float(c.affinity_range.median())})
    cdf = pd.DataFrame(crows2)
    # Write deterministic output table for provenance tracking.
    cdf.to_csv(OUT / "EXP013_s1_calibration_comparison_v01.csv", index=False)
    print("S1 files written", scdf.shape, ccdf.shape, cdf.shape)
    return scdf, ccdf, cdf


# ---------------------------------------------------------------------------
# 4. Secondary summaries
# ---------------------------------------------------------------------------
def q_source_summary():
    d = PM[(PM.level == "edge") & (PM.aggregation == "edge") & (PM.edge_score.isin(DAPC)) &
           (PM.q_source.isin(["q_aniso", "q_iso", "q_init"]))].copy()
    # patient-level q source mean across DAPC is computed per patient first below via group means of patient_metrics
    rows = []
    for (cid, ls, panel), g in d.groupby(["cohort_id", "label_set", "panel"], sort=True):
        mp = g.groupby("q_source").auc.mean().to_dict()
        mpa = g.groupby("q_source").auprc.mean().to_dict()
        # per-score winner counts for q_aniso among 4 DAPC scores (patient-mean AUC)
        sc = g.pivot_table(index="edge_score", columns="q_source", values="auc", aggfunc="mean")
        n_best = 0
        for es in DAPC:
            if sc.loc[es].idxmax() == "q_aniso":
                n_best += 1
        rows.append({"cohort_id": cid, "label_set": ls, "panel": panel,
                     "n_patients": int(g.patient_id.nunique()),
                     "q_aniso_mean_DAPC_auc": mp["q_aniso"], "q_iso_mean_DAPC_auc": mp["q_iso"],
                     "q_init_mean_DAPC_auc": mp["q_init"],
                     "q_aniso_minus_q_iso": mp["q_aniso"] - mp["q_iso"],
                     "q_aniso_minus_q_init": mp["q_aniso"] - mp["q_init"],
                     "q_aniso_best_of_4_scores": int(n_best),
                     "q_aniso_mean_DAPC_auprc": mpa["q_aniso"], "q_iso_mean_DAPC_auprc": mpa["q_iso"],
                     "q_init_mean_DAPC_auprc": mpa["q_init"]})
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP013_q_source_summary_v01.csv", index=False)
    return out


def node_summary():
    d = PM[(PM.level == "node") & (PM.panel == "epithelial_primary") & (PM.q_source == "q_aniso")].copy()
    # only node rows are q_aniso; each patient x edge_score x aggregation
    rows = []
    for (cid, ls), g in d.groupby(["cohort_id", "label_set"], sort=True):
        rec = {"cohort_id": cid, "label_set": ls, "n_patients": int(g.patient_id.nunique())}
        for agg in ["mean_k6", "max_k6"]:
            for sc, short in zip(DAPC, ["D", "A", "P", "C"]):
                rec[agg + "_" + short + "_auc"] = float(g[(g.aggregation == agg) & (g.edge_score == sc)].auc.mean())
        rows.append(rec)
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP013_node_adjacency_summary_v01.csv", index=False)
    return out


def auprc_concordance():
    c = CON[CON.contrast.isin(CONTRASTS)].copy()
    p = c.pivot_table(index=["cohort_id", "label_set", "panel", "contrast"], columns="metric",
                      values="patient_mean", aggfunc="first").reset_index()
    p["sign_agree"] = np.sign(p["auc"]) == np.sign(p["auprc"])
    p["direction_auc"] = np.where(p["auc"] > 0, "positive", np.where(p["auc"] < 0, "negative", "zero"))
    p["direction_auprc"] = np.where(p["auprc"] > 0, "positive", np.where(p["auprc"] < 0, "negative", "zero"))
    p["notes"] = np.where(p["sign_agree"], "", "AUC and AUPRC contrast signs disagree")
    # Write deterministic output table for provenance tracking.
    p.to_csv(OUT / "EXP013_auprc_concordance_v01.csv", index=False)
    return p


# ---------------------------------------------------------------------------
# 5. HER2ST panel comparisons
# ---------------------------------------------------------------------------
def her2st_panels():
    h = HER[(HER.level == "edge") & (HER.q_source == "q_aniso") &
            (HER.edge_score.isin(DAPC))].copy()
    hs = h.groupby(["panel", "label_set", "edge_score"]).auc.agg(["count", "mean", "median"]).reset_index()
    hp = h.groupby(["panel", "label_set", "edge_score"]).auprc.agg(["mean", "median"]).reset_index()
    comp = hs.merge(hp, on=["panel", "label_set", "edge_score"], how="left")
    comp = comp.rename(columns={"count": "n_sections", "mean_x": "mean_auc", "median_x": "median_auc",
                                "mean_y": "mean_auprc", "median_y": "median_auprc"})
    # Write deterministic output table for provenance tracking.
    comp.to_csv(OUT / "EXP013_her2st_panel_comparison_v01.csv", index=False)

    rows = []
    for lab in ["primary", "sensitivity"]:
        for a, b, nm in [("epithelial_primary", "her2st_original_panel", "epithelial_primary_minus_her2st_original_panel"),
                         ("breast_erbb2_sensitivity", "her2st_original_panel", "breast_erbb2_sensitivity_minus_her2st_original_panel"),
                         ("breast_erbb2_sensitivity", "epithelial_primary", "breast_erbb2_sensitivity_minus_epithelial_primary")]:
            for sc in DAPC:
                x = h[(h.panel == a) & (h.label_set == lab) & (h.edge_score == sc)].set_index("section_id")
                y = h[(h.panel == b) & (h.label_set == lab) & (h.edge_score == sc)].set_index("section_id")
                idx = x.index.intersection(y.index)
                da = x.loc[idx, "auc"] - y.loc[idx, "auc"]
                dp = x.loc[idx, "auprc"] - y.loc[idx, "auprc"]
                rows.append({"comparison": nm, "label_set": lab, "edge_score": sc, "n_sections": int(len(idx)),
                             "mean_auc_a": float(x.loc[idx, "auc"].mean()), "mean_auc_b": float(y.loc[idx, "auc"].mean()),
                             "mean_delta_auc": float(da.mean()), "median_delta_auc": float(da.median()),
                             "min_delta_auc": float(da.min()), "max_delta_auc": float(da.max()),
                             "n_positive_delta_auc": int((da > 0).sum()), "n_negative_delta_auc": int((da < 0).sum()),
                             "mean_auprc_a": float(x.loc[idx, "auprc"].mean()), "mean_auprc_b": float(y.loc[idx, "auprc"].mean()),
                             "mean_delta_auprc": float(dp.mean())})
    d = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    d.to_csv(OUT / "EXP013_her2st_panel_deltas_v01.csv", index=False)

    # originals-only baseline values from EXP007 (new-panel baselines were not saved by TASK012 and are NOT refit)
    brow = []
    for lab, a, p in [("primary", "boundary_auc_primary", "boundary_auprc_primary"),
                      ("sensitivity", "boundary_auc_sensitivity", "boundary_auprc_sensitivity")]:
        for method, name in [("marker_gradient", "marker_score_gradient"),
                             ("aniso_mfield_gradient", "m_field_q_aniso_gradient")]:
            x = E7[E7.method == method]
            brow.append({"panel": "her2st_original_panel", "label_set": lab, "edge_score": name,
                         "n_sections": int(x.shape[0]), "mean_auc": float(x[a].mean()),
                         "median_auc": float(x[a].median()), "mean_auprc": float(x[p].mean()),
                         "median_auprc": float(x[p].median()),
                         "source": "EXP007_her2st_baselines_metrics.csv",
                         "notes": "baseline available for EXP008 original panel only; external-panel baselines were not saved by TASK012 and were not recomputed (TASK013 no-refit rule)"})
    bdf = pd.DataFrame(brow)
    # Write deterministic output table for provenance tracking.
    bdf.to_csv(OUT / "EXP013_her2st_baseline_reference_v01.csv", index=False)
    print("HER2ST panels:", comp.shape, "deltas", d.shape, "baselines", bdf.shape)
    return comp, d, bdf


# ---------------------------------------------------------------------------
# 6. Moderator scatter figure and source data
# ---------------------------------------------------------------------------
def make_moderator_figure(mod, sp):
    colors = {"OSCC_Arora2023": "#0072B2", "CRC_CMS_Valdeolivas2024": "#D55E00", "BREAST_Wu2021": "#009E73"}
    labels = {"OSCC_Arora2023": "OSCC primary (n=10)", "CRC_CMS_Valdeolivas2024": "CRC primary (n=6)",
              "BREAST_Wu2021": "Breast S2 (n=6)"}
    markers = {"OSCC_Arora2023": "o", "CRC_CMS_Valdeolivas2024": "o", "BREAST_Wu2021": "^"}
    panels = [("P_minus_D", "P_minus_D_auc", "P − D  (AUC difference)"),
              ("D_minus_C", "D_minus_C_auc", "D − C  (AUC difference)")]
    src = []
    for panel_name, ycol, ylab in panels:
        for _, row in mod.iterrows():
            src.append({"figure_panel": panel_name, "cohort_id": row.cohort_id, "label_set": row.label_set,
                        "cohort_label": row.cohort_label, "patient_id": row.patient_id,
                        "n_sections": int(row.n_sections),
                        "x_marker_score_tumour_auc": float(row.marker_score_tumour_auc),
                        "y_contrast_auc": float(row[ycol])})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(src).to_csv(FIG_SRC / "FigEXP011_moderator_v01_source_data.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.7), sharex=True)
    for ax, (pname, ycol, ylab) in zip(axes, panels):
        for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"]:
            d = mod[mod.cohort_id == cid]
            ax.scatter(d.marker_score_tumour_auc, d[ycol], s=52, c=colors[cid], marker=markers[cid],
                       edgecolors="white", linewidths=0.8, label=labels[cid], alpha=0.95, zorder=3)
        ax.axhline(0.0, color="#555555", lw=0.9, ls="--", zorder=1)
        # pooled OLS line, descriptive only
        b1, b0 = np.polyfit(mod.marker_score_tumour_auc.to_numpy(), mod[ycol].to_numpy(), 1)
        xx = np.linspace(mod.marker_score_tumour_auc.min(), mod.marker_score_tumour_auc.max(), 50)
        ax.plot(xx, b0 + b1 * xx, color="#444444", lw=1.2, ls=":", label="all-22 OLS trend (descriptive)", zorder=2)
        # put key Spearman numbers in the panel
        rr = sp[(sp.scope == "pooled_22_mixed_label_sets") & (sp.moderator == "marker_score_tumour_auc") & (sp.contrast == pname.replace("_minus_", "-"))].iloc[0]
        byc = sp[(sp.scope == "within_cohort") & (sp.moderator == "marker_score_tumour_auc") & (sp.contrast == pname.replace("_minus_", "-"))]
        txt = "pooled Spearman  $\\rho$ = {:.3f} (p = {:.3f}, n=22)\n".format(rr.spearman_rho, rr.p_value_two_sided_unadjusted)
        txt += "within: OSCC $\\rho$ = {:+.2f}; CRC $\\rho$ = {:+.2f}; Breast S2 $\\rho$ = {:+.2f}".format(
            byc[byc.cohort_id == "OSCC_Arora2023"].spearman_rho.iloc[0],
            byc[byc.cohort_id == "CRC_CMS_Valdeolivas2024"].spearman_rho.iloc[0],
            byc[byc.cohort_id == "BREAST_Wu2021"].spearman_rho.iloc[0])
        ax.text(0.02, 0.99, txt, transform=ax.transAxes, va="top", ha="left", fontsize=8.2,
                bbox={"facecolor": "white", "edgecolor": "#bbbbbb", "boxstyle": "round,pad=0.25", "alpha": 0.9})
        ax.set_xlabel("Patient-level marker-score tumour AUC", fontsize=10)
        ax.set_ylabel(ylab, fontsize=10)
        ax.set_title(("A" if pname == "P_minus_D" else "B") + ".  Score calibration moderator", loc="left", fontsize=11)
        ax.grid(True, color="#eeeeee", lw=0.6)
    handles, labs = axes[0].get_legend_handles_labels()
    # add legend below plot
    fig.legend(handles, labs, loc="lower center", ncol=4, frameon=False, fontsize=8.6, bbox_to_anchor=(0.5, -0.015))
    fig.text(0.5, 0.005, "Hypothesis-generating only: pooled n=22 mixes label sets (OSCC/CRC primary; Breast S2). No p-value is confirmatory; no winner selection.",
             ha="center", va="bottom", fontsize=8.2, color="#555555")
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(FIG_MAIN / "FigEXP011_moderator_v01.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG_MAIN / "FigEXP011_moderator_v01.pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote moderator figure and source data", len(src), "rows")


def main():
    FIG_MAIN.mkdir(parents=True, exist_ok=True); FIG_SRC.mkdir(parents=True, exist_ok=True); EXP.mkdir(parents=True, exist_ok=True)
    absd = absolute_tables()
    mod = moderator_table()
    sp, sg = moderator_spearman(mod)
    s1_tables()
    qs = q_source_summary()
    ns = node_summary()
    ac = auprc_concordance()
    comp, deltas, bases = her2st_panels()
    make_moderator_figure(mod, sp)
    print("DONE EXP013")


if __name__ == "__main__":
    main()
