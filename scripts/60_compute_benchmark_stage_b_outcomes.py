#!/usr/bin/env python3
# Purpose: Compute benchmark stage b outcomes (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage B outcomes, blinding-gated: compute AUC/contrasts/bootstrap only after all 228 fits are terminal."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, adjusted_rand_score

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
INP = SB / "inputs"
TRUTH = SB / "truth"
ATTEMPTS = SB / "attempts"
LABELS = SB / "labels"
PROBS = SB / "prob"
OUT = ROOT / "results" / "metrics"
FIGS = ROOT / "results" / "figures" / "source_data"
METHODS = ["BayesSpace", "SpaGCN", "GraphST"]
VERSION = {"BayesSpace": "1.18.4", "SpaGCN": "1.2.2", "GraphST": "1.1.1"}
TERMINAL = {"success", "failed", "invalid_output", "timeout"}


def scope_of(cohort):
    return "her2st" if cohort == "HER2ST" else "external"


def read_all_records(tasks):
    missing = []; notterminal = []
    recs = []
    for tid in tasks.task_id:
        p = ATTEMPTS / (tid + ".json")
        if not p.exists(): missing.append(tid); continue
        r = json.loads(p.read_text())
        if r.get("status") not in TERMINAL: notterminal.append((tid, r.get("status")))
        recs.append(r)
    if missing or notterminal:
        raise SystemExit("NOT ALL TERMINAL: missing=%d notterminal=%d" % (len(missing), len(notterminal)))
    return pd.DataFrame(recs)


def edge_eval(y, s):
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    if len(y) == 0: return "no_eval_edges", np.nan, np.nan
    if not np.isfinite(s).all(): return "nonfinite_score", np.nan, np.nan
    if y.all() or (not y.any()): return "undefined_single_truth_class", np.nan, np.nan
    if np.unique(s).size < 2: return "undefined_single_score_class", np.nan, np.nan
    # Primary estimand: edge-level ROC-AUC against annotation truth.
    return "ok", float(roc_auc_score(y, s)), float(average_precision_score(y, s))


def main():
    # Read frozen source data or metrics from the project root.
    tasks = pd.read_csv(SB / "tasks_v01.csv")
    cat = pd.read_csv(INP / "catalog_v01.csv")
    assert len(tasks) == 228 and tasks.task_id.is_unique and len(cat) == 38
    recdf = read_all_records(tasks)
    print("ALL TERMINAL", len(recdf), recdf.status.value_counts().to_dict(), flush=True)

    sec_rows = []; ari_rows = []
    for _, t in tasks.iterrows():
        r = recdf[recdf.task_id == t.task_id].iloc[0]
        scope = scope_of(t.cohort_id)
        base = {
            "task_id": t.task_id, "scope": scope, "cohort_id": t.cohort_id, "section_id": t.section_id,
            "patient_id": t.patient_id, "label_set": t.label_set,
            "panel": "her2st_original_panel" if scope == "her2st" else "epithelial_primary",
            "method": t.method, "method_version": VERSION[t.method], "K": int(t.K),
            "K_role": "primary" if int(t.K) == 4 else "sensitivity", "seed": int(t.seed),
            "status": r.status, "failure_reason": r.get("failure_reason", ""),
            "n_fit_spots": int(t.n_spots), "n_labelled": int(cat.loc[cat.section_key == t.section_key, "n_labelled"].iloc[0]),
            "n_eval_edges": int(t.n_eval_edges), "n_boundary_edges": int(t.n_boundary_edges),
            "boundary_prevalence": float(t.n_boundary_edges) / float(t.n_eval_edges) if t.n_eval_edges else np.nan,
            "n_domains": r.get("n_domains", np.nan), "runtime_sec": r.get("runtime_sec", np.nan),
            "peak_rss_mb": r.get("peak_rss_mb", np.nan), "labels_sha256": r.get("labels_sha256", ""),
        }
        truth = np.load(TRUTH / (t.section_key + ".npz"), allow_pickle=False)
        ei = truth["edge_i"]; ej = truth["edge_j"]; y = truth["edge_y"].astype(bool); lab_truth = truth["label_int"]
        assert len(ei) == int(t.n_eval_edges) and int(y.sum()) == int(t.n_boundary_edges)
        if r.status == "success":
            # Read frozen source data or metrics from the project root.
            lf = pd.read_csv(LABELS / (t.task_id + ".csv"))
            coords = pd.read_csv(INP / "sections" / t.section_key / "coords.tsv", sep="\t", usecols=["spot_id"])
            assert list(lf["spot_id"].astype(str)) == list(coords["spot_id"].astype(str))
            labels = lf["domain"].astype(str).to_numpy()
            s = (labels[ei] != labels[ej]).astype(float)
            auc_status, auc, auprc = edge_eval(y, s)
            row = {**base, "n_disagreement_edges": int(s.sum()), "n_agreement_edges": int(len(s) - s.sum()),
                   "n_score_levels": int(np.unique(s).size), "auc_status": auc_status, "auc": auc, "auprc": auprc}
            valid = lab_truth >= 0
            assert len(labels) == len(lab_truth)
            ari = float(adjusted_rand_score(lab_truth[valid] > 0, labels[valid]))
            ari_rows.append({**base, "n_spots_used": int(valid.sum()),
                             "n_primary_positive": int((lab_truth[valid] == 1).sum()), "ari": ari})
        else:
            row = {**base, "n_disagreement_edges": np.nan, "n_agreement_edges": np.nan,
                   "n_score_levels": np.nan, "auc_status": "not_computed_fit_not_success", "auc": np.nan, "auprc": np.nan}
            ari_rows.append({**base, "n_spots_used": np.nan, "n_primary_positive": np.nan, "ari": np.nan})
        sec_rows.append(row)

    sm = pd.DataFrame(sec_rows)
    # Write deterministic output table for provenance tracking.
    sm.to_csv(OUT / "EXP016_section_metrics_v01.csv", index=False)
    ari = pd.DataFrame(ari_rows); ari.to_csv(OUT / "EXP016_ari_section_v01.csv", index=False)

    # Patient-level external aggregate (only complete patients get a mean; no imputation).
    pm_rows = []
    ext_tasks = tasks[tasks.cohort_id != "HER2ST"].copy()
    for (cid, pid, m, k), g in sm[sm.scope == "external"].groupby(["cohort_id", "patient_id", "method", "K"], sort=False):
        allrows = g.sort_values("section_id")
        n_expected = int(len(allrows))
        n_succ = int((allrows.status == "success").sum())
        n_def = int(((allrows.status == "success") & allrows.auc.notna()).sum())
        n_fail = int((allrows.status != "success").sum())
        n_undef = int(((allrows.status == "success") & allrows.auc.isna()).sum())
        complete = (n_succ == n_expected) and (n_def == n_expected) and (n_fail == 0) and (n_undef == 0)
        row = {"cohort_id": cid, "patient_id": pid, "label_set": allrows.label_set.iloc[0],
               "panel": "epithelial_primary", "method": m, "method_version": VERSION[m], "K": int(k),
               "seed": 0, "n_sections_expected": n_expected,
               "section_ids": ";".join(allrows.section_id.astype(str).tolist()),
               "n_sections_success": n_succ, "n_sections_failed": n_fail, "n_sections_undefined": n_undef,
               "patient_status": "complete" if complete else "incomplete",
               "patient_mean_auc": float(allrows.auc.mean()) if complete else np.nan,
               "patient_mean_auprc": float(allrows.auprc.mean()) if complete else np.nan,
               "patient_min_auc": float(allrows.auc.min()) if complete else np.nan,
               "patient_max_auc": float(allrows.auc.max()) if complete else np.nan}
        pm_rows.append(row)
    pm = pd.DataFrame(pm_rows)
    # Write deterministic output table for provenance tracking.
    pm.to_csv(OUT / "EXP016_patient_metrics_v01.csv", index=False)

    # Cell summaries: every method x cohort x K, with failure/undefined counts and absolute AUC summarised.
    cell_rows = []
    groups = [("her2st", "HER2ST", "primary")] + [
        ("external", "OSCC_Arora2023", "primary"), ("external", "CRC_CMS_Valdeolivas2024", "primary"),
        ("external", "BREAST_Wu2021", "S2")]
    for scope, cid, ls in groups:
        for m in METHODS:
            for k in [4, 2]:
                z = sm[(sm.cohort_id == cid) & (sm.method == m) & (sm.K == k)]
                assert len(z) > 0
                if scope == "her2st":
                    vals = z.auc.dropna().to_numpy(dtype=float); unit = "section"
                    n_exp_units = int(len(z)); n_units = int(len(vals))
                    n_succ_sections = int((z.status == "success").sum()); n_fail_sections = int((z.status != "success").sum())
                    n_undef = int(((z.status == "success") & z.auc.isna()).sum())
                else:
                    pz = pm[(pm.cohort_id == cid) & (pm.method == m) & (pm.K == k)]
                    vals = pz.patient_mean_auc.dropna().to_numpy(dtype=float); unit = "patient"
                    n_exp_units = int(len(pz)); n_units = int(len(vals))
                    n_succ_sections = int((z.status == "success").sum()); n_fail_sections = int((z.status != "success").sum())
                    n_undef = int(((z.status == "success") & z.auc.isna()).sum())
                cell_rows.append({"scope": scope, "cohort_id": cid, "label_set": ls, "method": m,
                                  "method_version": VERSION[m], "K": int(k), "unit": unit,
                                  "n_expected_units": n_exp_units, "n_units_with_auc": n_units,
                                  "n_expected_sections": int(len(z)), "n_success_sections": n_succ_sections,
                                  "n_failed_sections": n_fail_sections, "n_undefined_auc_sections": n_undef,
                                  "mean_auc": float(np.mean(vals)) if len(vals) else np.nan,
                                  "median_auc": float(np.median(vals)) if len(vals) else np.nan,
                                  "min_auc": float(np.min(vals)) if len(vals) else np.nan,
                                  "max_auc": float(np.max(vals)) if len(vals) else np.nan})
    cell = pd.DataFrame(cell_rows)
    assert len(cell) == 24
    # Write deterministic output table for provenance tracking.
    cell.to_csv(OUT / "EXP016_cell_summary_v01.csv", index=False)

    # Frozen comparators and contrasts.
    # Read frozen source data or metrics from the project root.
    hd = pd.read_csv(OUT / "EXP008_her2st_metrics.csv")
    dd = hd[(hd.scope == "her2st") & (hd.label_set == "primary") & (hd.level == "edge") &
            (hd.q_source == "q_aniso") & (hd.edge_score == "D_disagreement") & (hd.aggregation == "edge")]
    dd = dd.set_index("section_id")["auc"]
    # Read frozen source data or metrics from the project root.
    hb = pd.read_csv(OUT / "EXP007_her2st_baselines_metrics.csv")
    hbg = hb[hb.method == "aniso_mfield_gradient"].set_index("section_id")["boundary_auc_primary"]
    hmark = hb[hb.method == "marker_gradient"].set_index("section_id")["boundary_auc_primary"]
    assert len(dd) == 8 and len(hbg) == 8 and len(hmark) == 8
    assert float(hbg.mean()) > float(hmark.mean())

    # Read frozen source data or metrics from the project root.
    pmets = pd.read_csv(OUT / "EXP011_patient_metrics_v01.csv")
    pmets = pmets[(pmets.panel == "epithelial_primary") & (pmets.level == "edge") & (pmets.aggregation == "edge")]
    comps = {}
    for cid, ls, best_es, best_q in [("OSCC_Arora2023", "primary", "m_field_q_aniso_gradient", "q_aniso"),
                                      ("CRC_CMS_Valdeolivas2024", "primary", "m_field_q_aniso_gradient", "q_aniso"),
                                      ("BREAST_Wu2021", "S2", "marker_score_gradient", "marker_score")]:
        z = pmets[(pmets.cohort_id == cid) & (pmets.label_set == ls)]
        d = z[(z.q_source == "q_aniso") & (z.edge_score == "D_disagreement")].set_index("patient_id")["auc"]
        b = z[(z.q_source == best_q) & (z.edge_score == best_es)].set_index("patient_id")["auc"]
        comps[cid] = {"D": d, "BG": b}
    # Verify against the accepted EXP013 absolute table.
    # Read frozen source data or metrics from the project root.
    absv = pd.read_csv(OUT / "EXP013_absolute_values_v01.csv")
    for cid, ls in [("OSCC_Arora2023", "primary"), ("CRC_CMS_Valdeolivas2024", "primary"), ("BREAST_Wu2021", "S2")]:
        ar = absv[(absv.cohort_id == cid) & (absv.label_set == ls) & (absv.panel == "epithelial_primary")].iloc[0]
        bgcol = "m_field_grad_auc" if cid != "BREAST_Wu2021" else "marker_grad_auc"
        assert np.isclose(comps[cid]["D"].mean(), float(ar.D_auc), atol=1e-5)
        assert np.isclose(comps[cid]["BG"].mean(), float(ar[bgcol]), atol=1e-5)
    assert np.isclose(dd.mean(), 0.6105, atol=0.0002)

    cont_rows = []
    # HER2ST: section-level paired differences, descriptive, no bootstrap.
    for m in METHODS:
        for k in [4, 2]:
            z = sm[(sm.cohort_id == "HER2ST") & (sm.method == m) & (sm.K == k)].set_index("section_id")["auc"].dropna()
            for cname, cser, csrc in [
                ("MarginMRF_D_q_aniso", dd, "EXP008_her2st_metrics.csv: D_disagreement, q_aniso, primary, edge"),
                ("best_frozen_gradient", hbg, "EXP007_her2st_baselines_metrics.csv: aniso_mfield_gradient boundary_auc_primary")]:
                j = pd.DataFrame({"method": z, "comparator": cser}).dropna()
                diff = (j.method - j.comparator).to_numpy(dtype=float)
                cont_rows.append({
                    "scope": "her2st", "cohort_id": "HER2ST", "label_set": "primary", "method": m,
                    "method_version": VERSION[m], "K": int(k), "unit": "section",
                    "comparator": cname, "comparator_source": csrc,
                    "n_units_expected": 8, "n_units_paired": int(len(diff)),
                    "method_mean": float(j.method.mean()) if len(j) else np.nan,
                    "comparator_mean": float(j.comparator.mean()) if len(j) else np.nan,
                    "mean_diff": float(diff.mean()) if len(diff) else np.nan,
                    "median_diff": float(np.median(diff)) if len(diff) else np.nan,
                    "n_positive": int((diff > 0).sum()), "n_negative": int((diff < 0).sum()),
                    "n_zero": int((diff == 0).sum()),
                    "fraction_positive": float((diff > 0).mean()) if len(diff) else np.nan,
                    # Patient-level percentile bootstrap with frozen seed and resample count.
                    "bootstrap_ci_low": np.nan, "bootstrap_ci_high": np.nan,
                    "bootstrap_resamples": 0, "bootstrap_seed": 0,
                    "inference_status": "descriptive_n8_no_bootstrap",
                    "unit_values": ";".join(f"{i}:{float(v):.10g}" for i, v in zip(j.index, diff))})
    # External: complete-patient paired differences and paired patient bootstrap (same frozen algorithm as EXP011).
    for cid, ls in [("OSCC_Arora2023", "primary"), ("CRC_CMS_Valdeolivas2024", "primary"), ("BREAST_Wu2021", "S2")]:
        for m in METHODS:
            for k in [4, 2]:
                pz = pm[(pm.cohort_id == cid) & (pm.method == m) & (pm.K == k)].set_index("patient_id")
                for cname, cser, csrc in [
                    ("MarginMRF_D_q_aniso", comps[cid]["D"], "EXP011_patient_metrics_v01.csv: D_disagreement, q_aniso, epithelial_primary"),
                    ("best_frozen_gradient", comps[cid]["BG"], "EXP011_patient_metrics_v01.csv: best frozen gradient, epithelial_primary")]:
                    mm = pz[pz.patient_status == "complete"].patient_mean_auc
                    j = pd.DataFrame({"method": mm, "comparator": cser}).dropna()
                    diff = (j.method - j.comparator).to_numpy(dtype=float)
                    n = int(len(diff))
                    if n:
                        # Fixed random seed for deterministic reproduction.
                        rng = np.random.default_rng(0)
                        boot = rng.choice(diff, size=(10000, n), replace=True).mean(axis=1)
                        lo, hi = np.percentile(boot, [2.5, 97.5])
                    else:
                        lo = hi = np.nan
                    cont_rows.append({
                        "scope": "external", "cohort_id": cid, "label_set": ls, "method": m,
                        "method_version": VERSION[m], "K": int(k), "unit": "patient",
                        "comparator": cname, "comparator_source": csrc,
                        "n_units_expected": int(len(pz)), "n_units_paired": n,
                        "method_mean": float(j.method.mean()) if n else np.nan,
                        "comparator_mean": float(j.comparator.mean()) if n else np.nan,
                        "mean_diff": float(diff.mean()) if n else np.nan,
                        "median_diff": float(np.median(diff)) if n else np.nan,
                        "n_positive": int((diff > 0).sum()), "n_negative": int((diff < 0).sum()),
                        "n_zero": int((diff == 0).sum()),
                        "fraction_positive": float((diff > 0).mean()) if n else np.nan,
                        # Patient-level percentile bootstrap with frozen seed and resample count.
                        "bootstrap_ci_low": float(lo), "bootstrap_ci_high": float(hi),
                        "bootstrap_resamples": 10000, "bootstrap_seed": 0,
                        "inference_status": ("descriptive_patient_bootstrap" if n >= 8 else "descriptive_n_lt_8"),
                        "unit_values": ";".join(f"{i}:{float(v):.10g}" for i, v in zip(j.index, diff))})
    contrasts = pd.DataFrame(cont_rows)
    # Write deterministic output table for provenance tracking.
    contrasts.to_csv(OUT / "EXP016_contrasts_v01.csv", index=False)

    # ARI summary, descriptive, section-level.
    ari_s = []
    for scope, cid, ls in [("her2st", "HER2ST", "primary"), ("external", "OSCC_Arora2023", "primary"),
                            ("external", "CRC_CMS_Valdeolivas2024", "primary"), ("external", "BREAST_Wu2021", "S2")]:
        for m in METHODS:
            for k in [4, 2]:
                z = ari[(ari.cohort_id == cid) & (ari.method == m) & (ari.K == k)]
                v = z.ari.dropna().to_numpy(dtype=float)
                ari_s.append({"scope": scope, "cohort_id": cid, "label_set": ls, "method": m, "K": int(k),
                              "n_sections": int(len(z)), "n_sections_success": int(len(v)),
                              "mean_ari": float(np.mean(v)) if len(v) else np.nan,
                              "median_ari": float(np.median(v)) if len(v) else np.nan})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(ari_s).to_csv(OUT / "EXP016_ari_summary_v01.csv", index=False)

    # Secondary SpaGCN soft D on the same edges and truth.
    soft_rows = []
    for _, t in tasks.iloc[np.where(tasks.method == "SpaGCN")[0]].iterrows():
        r = recdf[recdf.task_id == t.task_id].iloc[0]
        truth = np.load(TRUTH / (t.section_key + ".npz"), allow_pickle=False)
        ei = truth["edge_i"]; ej = truth["edge_j"]; y = truth["edge_y"].astype(bool)
        if r.status != "success":
            soft_rows.append({"scope": scope_of(t.cohort_id), "cohort_id": t.cohort_id, "section_id": t.section_id,
                              "patient_id": t.patient_id, "label_set": t.label_set, "method": "SpaGCN",
                              "K": int(t.K), "status": r.status, "auc_status": "not_computed_fit_not_success",
                              "auc": np.nan, "auprc": np.nan})
            continue
        prob = np.load(PROBS / (t.task_id + ".npy"))
        assert prob.shape == (int(t.n_spots), int(t.K)) and np.isfinite(prob).all()
        s = 1.0 - np.sum(prob[ei] * prob[ej], axis=1)
        st, auc, auprc = edge_eval(y, s)
        soft_rows.append({"scope": scope_of(t.cohort_id), "cohort_id": t.cohort_id, "section_id": t.section_id,
                          "patient_id": t.patient_id, "label_set": t.label_set, "method": "SpaGCN",
                          "K": int(t.K), "status": r.status, "auc_status": st, "auc": auc, "auprc": auprc})
    soft = pd.DataFrame(soft_rows)
    # Write deterministic output table for provenance tracking.
    soft.to_csv(OUT / "EXP016_softd_section_v01.csv", index=False)
    # Soft-D summary, same aggregation rule: HER2ST section mean; external patient-first.
    soft_sum = []
    for cid, ls in [("HER2ST", "primary"), ("OSCC_Arora2023", "primary"), ("CRC_CMS_Valdeolivas2024", "primary"), ("BREAST_Wu2021", "S2")]:
        for k in [4, 2]:
            z = soft[(soft.cohort_id == cid) & (soft.K == k)]
            if cid == "HER2ST":
                v = z.auc.dropna().to_numpy(dtype=float); unit = "section"; nu = int(len(v)); ne = int(len(z))
            else:
                # patient mean softD AUC then mean over complete patient means
                pp = []
                for pid, g in z.groupby("patient_id"):
                    if len(g) == int((tasks[(tasks.cohort_id == cid) & (tasks.patient_id == pid)]).section_id.nunique()) and g.auc.notna().all():
                        pp.append(g.auc.mean())
                v = np.asarray(pp, dtype=float); unit = "patient"; nu = int(len(v)); ne = int(z.patient_id.nunique())
            soft_sum.append({"cohort_id": cid, "label_set": ls, "method": "SpaGCN", "K": int(k), "unit": unit,
                             "n_expected_units": ne, "n_units_with_auc": nu,
                             "mean_auc": float(v.mean()) if len(v) else np.nan,
                             "median_auc": float(np.median(v)) if len(v) else np.nan})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(soft_sum).to_csv(OUT / "EXP016_softd_summary_v01.csv", index=False)

    print("SECTION_METRICS", len(sm), sm.status.value_counts().to_dict(), flush=True)
    print("PATIENT_METRICS", len(pm), flush=True)
    print("CONTRASTS", len(contrasts), "rows", flush=True)
    print("CELL MEAN AUC:\\n", cell[["cohort_id", "method", "K", "mean_auc", "n_units_with_auc"]].to_string(index=False), flush=True)
    print("ARI_SECTION", len(ari), "SOFT_SECTION", len(soft), flush=True)

if __name__ == "__main__":
    main()
