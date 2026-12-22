#!/usr/bin/env python3
# Purpose: Test benchmark stage b (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Stage B acceptance and integrity tests for TASK018 EXP016."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
MET = ROOT / "results" / "metrics"
FIGS = ROOT / "results" / "figures" / "source_data"


def _require_heavy_stage_b_cache():
    """Skip heavy-cache integrity tests when stage_b per-fit artefacts are absent."""
    attempts = list((SB / "attempts").glob("*.json"))
    if len(attempts) < 228 or not (SB / "labels").is_dir() or not (SB / "meta").is_dir():
        pytest.skip("requires heavy fit cache (stage_b attempts/labels/meta)")


def _recs():
    # Read frozen source data or metrics from the project root.
    t = pd.read_csv(SB / "tasks_v01.csv")
    return t, [json.loads((SB / "attempts" / (x + ".json")).read_text()) for x in t.task_id]


def test_stage_b_all_228_attempts_terminal_success_and_gate_thresholds():
    _require_heavy_stage_b_cache()
    t, recs = _recs()
    assert len(t) == 228 and t.task_id.is_unique and len(recs) == 228
    assert (t.phase.value_counts().to_dict() == {"main": 225, "gate": 3})
    assert set(t.loc[t.phase == "gate", "section_key"]) == {"BREAST_Wu2021__1160920F"}
    assert t.loc[t.phase == "gate", "K"].eq(4).all()
    assert (t.loc[t.phase == "gate", "n_spots"] == 4895).all()
    assert len(list((SB / "attempts").glob("*.json"))) == 228
    assert all(r["status"] == "success" for r in recs)
    assert all(int(r["n_domains"]) == int(r["K"]) for r in recs)
    assert max(r["runtime_sec"] for r in recs) < 1800
    assert max(r["peak_rss_mb"] for r in recs) < 32768
    gate = [r for r in recs if r["phase"] == "gate"]
    assert all(r["n_workers_used"] == 3 for r in gate)
    assert all(r["n_workers_used"] == 8 for r in recs if r["phase"] != "gate")
    assert all((SB / "labels" / (r["task_id"] + ".csv")).exists() for r in recs)
    assert all((SB / "meta" / (r["task_id"] + ".json")).exists() for r in recs)
    # all 76 fits per method and every task has a record
    assert pd.Series([r["method"] for r in recs]).value_counts().to_dict() == {"BayesSpace": 76, "SpaGCN": 76, "GraphST": 76}


def test_stage_b_a1_reproduces_stage_a_smoke_label_hashes():
    _require_heavy_stage_b_cache()
    # Read frozen source data or metrics from the project root.
    a = pd.read_csv(EXP / "STAGE_A_SMOKE_METRICS_v01.csv")
    for m in ["BayesSpace", "SpaGCN", "GraphST"]:
        for k, tag in [(4, "K4"), (2, "K2")]:
            r = json.loads((SB / "attempts" / f"HER2ST__A1__{m}__K{k}.json").read_text())
            ref = a[(a.method == m) & (a.attempt == tag)].iloc[0]
            assert r["labels_sha256"] == ref.labels_sha256, (m, k)
            assert int(r["n_domains"]) == int(ref.n_domains) == k


def test_primary_metrics_counts_and_the_single_undefined_auc():
    # Read frozen source data or metrics from the project root.
    sm = pd.read_csv(MET / "EXP016_section_metrics_v01.csv")
    assert len(sm) == 228 and sm.task_id.nunique() == 228
    assert sm.status.eq("success").all()
    assert sm.auc_status.value_counts().to_dict() == {"ok": 227, "undefined_single_score_class": 1}
    u = sm[sm.auc_status == "undefined_single_score_class"].iloc[0]
    assert (u.cohort_id, u.section_id, u.patient_id, u.method, int(u.K)) == (
        "CRC_CMS_Valdeolivas2024", "SN123_A551763_Rep1", "A551763", "BayesSpace", 2)
    assert int(u.n_domains) == 2 and int(u.n_disagreement_edges) == 0 and int(u.n_score_levels) == 1
    assert np.isnan(u.auc)
    assert sm.loc[sm.auc_status == "ok", "auc"].notna().all()
    assert sm.auc.dropna().between(0, 1).all()
    assert sm.n_domains.eq(sm.K).all() and sm.seed.eq(0).all()
    assert sm.runtime_sec.notna().all() and sm.peak_rss_mb.notna().all()
    # Read frozen source data or metrics from the project root.
    pm = pd.read_csv(MET / "EXP016_patient_metrics_v01.csv")
    assert len(pm) == 132 and pm.patient_status.value_counts().to_dict() == {"complete": 131, "incomplete": 1}
    i = pm[pm.patient_status == "incomplete"].iloc[0]
    assert (i.cohort_id, i.patient_id, i.method, int(i.K)) == ("CRC_CMS_Valdeolivas2024", "A551763", "BayesSpace", 2)
    assert np.isnan(i.patient_mean_auc)
    # Read frozen source data or metrics from the project root.
    c = pd.read_csv(MET / "EXP016_cell_summary_v01.csv")
    assert len(c) == 24
    row = c[(c.cohort_id == "CRC_CMS_Valdeolivas2024") & (c.method == "BayesSpace") & (c.K == 2)].iloc[0]
    assert int(row.n_units_with_auc) == 5 and int(row.n_expected_units) == 6 and int(row.n_undefined_auc_sections) == 1
    assert all(int(r.n_success_sections) == int(r.n_expected_sections) for r in c.itertuples())
    assert (c.n_failed_sections == 0).all()


# Patient-level percentile bootstrap with frozen seed and resample count.
def test_contrast_structure_directions_and_bootstrap():
    # Read frozen source data or metrics from the project root.
    ct = pd.read_csv(MET / "EXP016_contrasts_v01.csv")
    assert len(ct) == 48
    assert set(ct.comparator) == {"MarginMRF_D_q_aniso", "best_frozen_gradient"}
    assert ct.groupby(["scope", "cohort_id", "method", "K"]).size().eq(2).all()
    h = ct[ct.scope == "her2st"]
    # Patient-level percentile bootstrap with frozen seed and resample count.
    assert (h.n_units_paired == 8).all() and (h.bootstrap_resamples == 0).all()
    assert h.bootstrap_ci_low.isna().all() and h.bootstrap_ci_high.isna().all()
    e = ct[ct.scope == "external"]
    # Patient-level percentile bootstrap with frozen seed and resample count.
    assert (e.bootstrap_resamples == 10000).all() and (e.bootstrap_seed == 0).all()
    assert e.bootstrap_ci_low.notna().all() and e.bootstrap_ci_high.notna().all()
    z = e[(e.cohort_id == "CRC_CMS_Valdeolivas2024") & (e.method == "BayesSpace") & (e.K == 2)]
    assert z.n_units_paired.tolist() == [5, 5]
    assert e.loc[(e.cohort_id == "CRC_CMS_Valdeolivas2024") & (e.method == "SpaGCN") & (e.K == 4) & (e.comparator == "MarginMRF_D_q_aniso"), "mean_diff"].iloc[0] > 0
    assert (ct[ct.comparator == "MarginMRF_D_q_aniso"].mean_diff > 0).sum() == 1
    assert (ct[ct.comparator == "best_frozen_gradient"].mean_diff > 0).sum() == 9
    # all external intervals for OSCC vs D are below zero
    # Patient-level percentile bootstrap with frozen seed and resample count.
    assert (e[(e.cohort_id == "OSCC_Arora2023") & (e.comparator == "MarginMRF_D_q_aniso")].bootstrap_ci_high < 0).all()


def test_secondary_tables_and_source_data_are_present_and_separate():
    # Read frozen source data or metrics from the project root.
    ari = pd.read_csv(MET / "EXP016_ari_section_v01.csv")
    soft = pd.read_csv(MET / "EXP016_softd_section_v01.csv")
    assert len(ari) == 228 and len(soft) == 76
    assert set(soft.method) == {"SpaGCN"}
    assert ari.ari.dropna().between(-1, 1).all() and soft.auc.dropna().between(0, 1).all()
    assert (MET / "EXP016_ari_summary_v01.csv").exists() and (MET / "EXP016_softd_summary_v01.csv").exists()
    # Read frozen source data or metrics from the project root.
    assert len(pd.read_csv(MET / "EXP016_comparator_definitions_v01.csv")) == 8
    assert len(pd.read_csv(MET / "EXP016_unit_paired_differences_v01.csv")) == 358
    src = pd.read_csv(FIGS / "EXP016_Fig4_primary_source_data_v01.csv")
    assert len(src) == 24 and "mean_auc" in src and "mean_diff_D" in src and "mean_diff_BG" in src
    # Read frozen source data or metrics from the project root.
    sec = pd.read_csv(FIGS / "EXP016_Fig4_secondary_source_data_v01.csv")
    assert len(sec) == 32
    assert (FIGS / "EXP016_Fig4_primary_source_data_v01.csv").exists()


def test_report_and_claim_addendum_scope_language():
    r = (EXP / "RUN_REPORT.md").read_text()
    for term in ["matched-input, fixed-K benchmark", "native end-to-end pipeline", "not a comprehensive benchmark",
                 "Cottrazm", "TUSCAN", "Synora", "SPIAT", "no p values", "best frozen gradient baseline",
                 "undefined_single_score_class", "8 single-thread workers", "no winner"]:
        assert term.lower() in r.lower(), term
    # Read frozen source data or metrics from the project root.
    add = pd.read_csv(ROOT / "manuscript" / "main" / "claim_evidence_ledger_addendum_v01.csv", keep_default_na=False)
    assert len(add) == 7 and add.claim_id.tolist() == ["BASE-05", "BASE-06", "BASE-07", "BASE-08", "BASE-09", "BASE-10", "BASE-11"]
    assert "matched-input, fixed-K" in add.loc[add.claim_id == "BASE-05", "claim"].iloc[0]
    v = json.loads((EXP / "EXP016_stage_b_validation_v01.json").read_text())
    assert v["all_terminal"] and v["n_success"] == 228 and v["all_below_gate_thresholds"]
    assert all(v["stage_a_a1_hash_matches"].values())
    assert v["outcome_files_written_after_all_terminal"] is True
