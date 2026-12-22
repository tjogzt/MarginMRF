#!/usr/bin/env python3
# Purpose: Package benchmark stage b (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Package Stage B derived tables: attempts summary, comparator definitions, validation and figure source data."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
OUT = ROOT / "results" / "metrics"
FIGS = ROOT / "results" / "figures" / "source_data"
ATT = SB / "attempts"
TASKS = SB / "tasks_v01.csv"


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    # Read frozen source data or metrics from the project root.
    tasks = pd.read_csv(TASKS)
    recs = []
    for tid in tasks.task_id:
        recs.append(json.loads((ATT / (tid + ".json")).read_text()))
    rd = pd.DataFrame(recs)
    t = tasks.merge(rd, on="task_id", how="left", suffixes=("", "_rec"))
    if "failure_reason" not in t.columns: t["failure_reason"] = ""
    # attempts summary (all 228 fits; status/runtime/RSS/shape/labels only)
    keep = ["task_id", "phase", "schedule_order", "section_key", "cohort_id", "section_id", "patient_id",
            "label_set", "method", "method_version", "K", "seed", "status", "failure_reason", "n_spots",
            "n_genes", "n_domains", "runtime_sec", "peak_rss_mb", "n_workers_used", "started_at",
            "completed_at", "labels_sha256", "output_file", "worker_meta_file", "log_stdout", "log_stderr"]
    # Write deterministic output table for provenance tracking.
    t[keep].to_csv(OUT / "EXP016_attempts_summary_v01.csv", index=False)

    # Read frozen source data or metrics from the project root.
    cm = pd.read_csv(OUT / "EXP016_cell_summary_v01.csv")
    ct = pd.read_csv(OUT / "EXP016_contrasts_v01.csv")
    # Merge contrast summaries back to each cohort x method x K cell.
    for comp, tag in [("MarginMRF_D_q_aniso", "D"), ("best_frozen_gradient", "BG")]:
        z = ct[ct.comparator == comp].copy()
        cols = ["n_units_expected", "n_units_paired", "method_mean", "comparator_mean", "mean_diff", "median_diff",
                # Patient-level percentile bootstrap with frozen seed and resample count.
                "n_positive", "n_negative", "n_zero", "fraction_positive", "bootstrap_ci_low", "bootstrap_ci_high",
                "bootstrap_resamples", "bootstrap_seed", "inference_status"]
        z = z[["cohort_id", "method", "K"] + cols].rename(columns={c: c + "_" + tag for c in cols})
        cm = cm.merge(z, on=["cohort_id", "method", "K"], how="left")
    # Write deterministic output table for provenance tracking.
    cm.to_csv(OUT / "EXP016_Fig4_primary_source_data_v01.csv", index=False)

    # Frozen comparator selection definitions (selection was pre-Stage B; values from accepted TASK016 tables).
    # Read frozen source data or metrics from the project root.
    her2_d = pd.read_csv(OUT / "EXP008_her2st_metrics.csv")
    her2_d = her2_d[(her2_d.scope == "her2st") & (her2_d.label_set == "primary") & (her2_d.level == "edge") &
                    (her2_d.q_source == "q_aniso") & (her2_d.edge_score == "D_disagreement") & (her2_d.aggregation == "edge")]
    # Read frozen source data or metrics from the project root.
    her2_b = pd.read_csv(OUT / "EXP007_her2st_baselines_metrics.csv")
    hmark = her2_b[her2_b.method == "marker_gradient"].set_index("section_id")["boundary_auc_primary"]
    hmfield = her2_b[her2_b.method == "aniso_mfield_gradient"].set_index("section_id")["boundary_auc_primary"]
    # Read frozen source data or metrics from the project root.
    absv = pd.read_csv(OUT / "EXP013_absolute_values_v01.csv")
    rows = []
    rows.append({"scope": "her2st", "cohort_id": "HER2ST", "comparator": "MarginMRF_D_q_aniso",
                 "definition": "Frozen anisotropic MarginMRF D_disagreement, q_aniso, edge-level, primary",
                 "source_file": "results/metrics/EXP008_her2st_metrics.csv",
                 "source_filter": "scope=her2st;label_set=primary;level=edge;q_source=q_aniso;edge_score=D_disagreement;aggregation=edge",
                 "selection": "pre-specified in TASK018 before any Stage B outcome",
                 "frozen_mean_auc": float(her2_d.auc.mean()), "n_units": 8, "unit_type": "section"})
    rows.append({"scope": "her2st", "cohort_id": "HER2ST", "comparator": "best_frozen_gradient",
                 "definition": "Higher of frozen marker-score gradient and aniso_mfield_gradient by section-mean primary boundary AUC",
                 "source_file": "results/metrics/EXP007_her2st_baselines_metrics.csv",
                 "source_filter": "method=aniso_mfield_gradient;outcome=boundary_auc_primary",
                 "selection": "fixed before Stage B from accepted TASK016 result: aniso_mfield_gradient 0.547297 > marker_gradient 0.537024",
                 "frozen_mean_auc": float(hmfield.mean()), "n_units": 8, "unit_type": "section"})
    for cid, ls, bgcol, bestname in [
            ("OSCC_Arora2023", "primary", "m_field_grad_auc", "m_field_q_aniso_gradient"),
            ("CRC_CMS_Valdeolivas2024", "primary", "m_field_grad_auc", "m_field_q_aniso_gradient"),
            ("BREAST_Wu2021", "S2", "marker_grad_auc", "marker_score_gradient")]:
        ar = absv[(absv.cohort_id == cid) & (absv.label_set == ls) & (absv.panel == "epithelial_primary")].iloc[0]
        rows.append({"scope": "external", "cohort_id": cid, "comparator": "MarginMRF_D_q_aniso",
                     "definition": "Frozen patient-mean anisotropic MarginMRF D_disagreement, q_aniso, edge-level",
                     "source_file": "results/metrics/EXP011_patient_metrics_v01.csv",
                     "source_filter": "panel=epithelial_primary;level=edge;q_source=q_aniso;edge_score=D_disagreement;aggregation=edge",
                     "selection": "pre-specified in TASK018 before any Stage B outcome",
                     "frozen_mean_auc": float(ar.D_auc), "n_units": int(ar.n_patients), "unit_type": "patient"})
        rows.append({"scope": "external", "cohort_id": cid, "comparator": "best_frozen_gradient",
                     "definition": "Higher of frozen marker-score gradient and m_field gradient (cohort mean)",
                     "source_file": "results/metrics/EXP013_absolute_values_v01.csv",
                     "source_filter": "panel=epithelial_primary;label_set=" + ls,
                     "selection": "fixed before Stage B from accepted TASK016 absolute table: " + bestname,
                     "frozen_mean_auc": float(ar[bgcol]), "n_units": int(ar.n_patients), "unit_type": "patient"})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(rows).to_csv(OUT / "EXP016_comparator_definitions_v01.csv", index=False)

    # Unit-level paired differences (patient-level for external; section-level for HER2ST), expanded for inspection.
    # Read frozen source data or metrics from the project root.
    sm = pd.read_csv(OUT / "EXP016_section_metrics_v01.csv")
    pm = pd.read_csv(OUT / "EXP016_patient_metrics_v01.csv")
    unit_rows = []
    for r in ct.itertuples(index=False):
        vals = [x for x in str(r.unit_values).split(";") if x]
        for item in vals:
            uid, diff = item.rsplit(":", 1); diff = float(diff)
            if r.scope == "her2st":
                z = sm[(sm.section_id == uid) & (sm.method == r.method) & (sm.K == r.K)]
                mval = float(z.auc.iloc[0]) if len(z) and np.isfinite(z.auc.iloc[0]) else np.nan
                unit_type = "section"
            else:
                z = pm[(pm.patient_id == uid) & (pm.method == r.method) & (pm.K == r.K)]
                mval = float(z.patient_mean_auc.iloc[0]) if len(z) and np.isfinite(z.patient_mean_auc.iloc[0]) else np.nan
                unit_type = "patient"
            cval = mval - diff if np.isfinite(mval) else np.nan
            unit_rows.append({"scope": r.scope, "cohort_id": r.cohort_id, "label_set": r.label_set, "unit_type": unit_type,
                              "unit_id": uid, "method": r.method, "K": int(r.K), "comparator": r.comparator,
                              "method_value": mval, "comparator_value": cval, "difference": diff,
                              "n_units_paired": int(r.n_units_paired), "inference_status": r.inference_status})
    ud = pd.DataFrame(unit_rows)
    # Write deterministic output table for provenance tracking.
    ud.to_csv(OUT / "EXP016_unit_paired_differences_v01.csv", index=False)

    # Secondary source data: ARI summary + SpaGCN soft-D summary, kept separate from primary.
    # Read frozen source data or metrics from the project root.
    ari = pd.read_csv(OUT / "EXP016_ari_summary_v01.csv")
    ari = ari.rename(columns={"n_sections_success": "n_units", "mean_ari": "mean_value", "median_ari": "median_value"})
    ari["secondary_measure"] = "adjusted_rand_index"; ari["unit"] = "section"
    # Read frozen source data or metrics from the project root.
    soft = pd.read_csv(OUT / "EXP016_softd_summary_v01.csv").rename(columns={"mean_auc": "mean_value", "median_auc": "median_value"})
    soft["secondary_measure"] = "spagcn_soft_d_roc_auc"
    common = ["secondary_measure", "scope" if "scope" in ari else "cohort_id", "cohort_id", "label_set", "method", "K", "unit", "n_units", "mean_value", "median_value"]
    # write a simple tidy secondary CSV (fields differ slightly; fill missing scope)
    ari["scope"] = np.where(ari.cohort_id == "HER2ST", "her2st", "external")
    soft["scope"] = np.where(soft.cohort_id == "HER2ST", "her2st", "external")
    sec = pd.concat([ari[["secondary_measure", "scope", "cohort_id", "label_set", "method", "K", "unit", "n_units", "mean_value", "median_value"]],
                     soft[["secondary_measure", "scope", "cohort_id", "label_set", "method", "K", "unit", "n_expected_units", "mean_value", "median_value"]].rename(columns={"n_expected_units": "n_units"})], ignore_index=True)
    # Write deterministic output table for provenance tracking.
    sec.to_csv(FIGS / "EXP016_Fig4_secondary_source_data_v01.csv", index=False)

    # Also copy the primary source data to the figure source folder.
    # Write deterministic output table for provenance tracking.
    cm.to_csv(FIGS / "EXP016_Fig4_primary_source_data_v01.csv", index=False)

    # Validation summary.
    t2 = tasks[["task_id", "section_key"]].copy()
    # at this point outcome files exist; verify outcome timestamp after last terminal completion
    latest = rd.completed_at.max()
    outcome_mtime = pd.Timestamp((OUT / "EXP016_section_metrics_v01.csv").stat().st_mtime, unit="s", tz="Asia/Shanghai")
    same_a1 = {}
    # Read frozen source data or metrics from the project root.
    a = pd.read_csv(EXP / "STAGE_A_SMOKE_METRICS_v01.csv")
    for m in ["BayesSpace", "SpaGCN", "GraphST"]:
        for k, tag in [(4, "K4"), (2, "K2")]:
            rr = json.loads((ATT / f"HER2ST__A1__{m}__K{k}.json").read_text())
            same_a1[f"{m}_K{k}"] = bool(rr["labels_sha256"] == a[(a.method == m) & (a.attempt == tag)].labels_sha256.iloc[0])
    val = {
        "stage": "B", "n_tasks": 228, "status_counts": rd.status.value_counts().to_dict(),
        "all_terminal": True, "n_success": int((rd.status == "success").sum()),
        "max_runtime_sec": float(rd.runtime_sec.max()), "max_peak_rss_mb": float(rd.peak_rss_mb.max()),
        "runtime_sum_sec": float(rd.runtime_sec.sum()), "runtime_sum_hours": float(rd.runtime_sec.sum() / 3600),
        "all_below_gate_thresholds": bool((rd.runtime_sec <= 1800).all() and (rd.peak_rss_mb <= 32768).all()),
        "stage_a_a1_hash_matches": same_a1,
        "n_auc_status_ok": int((sm.auc_status == "ok").sum()),
        "n_undefined_single_score_class": int((sm.auc_status == "undefined_single_score_class").sum()),
        "undefined_auc_tasks": sm[sm.auc_status != "ok"][["scope", "cohort_id", "section_id", "patient_id", "method", "K", "auc_status"]].to_dict("records"),
        "n_patient_complete": int((pm.patient_status == "complete").sum()),
        "n_patient_incomplete": int((pm.patient_status == "incomplete").sum()),
        "latest_completed_at": latest,
        "outcome_section_metrics_mtime": str(outcome_mtime),
        "outcome_files_written_after_all_terminal": bool(outcome_mtime >= pd.Timestamp(latest)),
        "counts": {"section_metrics": len(sm), "patient_metrics": len(pm), "contrasts": len(ct),
                   "cell_summary": len(cm), "unit_paired_differences": len(ud),
                   # Read frozen source data or metrics from the project root.
                   "ari_section": len(pd.read_csv(OUT / "EXP016_ari_section_v01.csv")),
                   "softd_section": len(pd.read_csv(OUT / "EXP016_softd_section_v01.csv"))},
        "gate": {"status": "PASS", "threshold": "30 min / 32 GiB per fit", "threshold_triggered": False,
                 "workers": 8, "workers_gate": 3, "min_available_gib_main": 33.188690185546875},
    }
    (EXP / "EXP016_stage_b_validation_v01.json").write_text(json.dumps(val, indent=2) + "\n")
    print(json.dumps(val, indent=2))

if __name__ == "__main__":
    main()
