#!/usr/bin/env python3
# Purpose: Test external evaluation (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK012 / EXP011 tests: crosswalk completeness, eligibility expectations, score bounds,
fitted q Simplex, HER2ST regression gate, fallback partition counts, patient aggregation."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_main():
    spec = importlib.util.spec_from_file_location(
        "exp011_main", ROOT / "scripts" / "34_run_external_cohort_evaluation.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MEV = _load_main()


def _read(name):
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(ROOT / "results" / "metrics" / name, keep_default_na=False)


def test_crosswalk_v02_complete_73_rows_zero_unmapped():
    cw = _read("EXP011_label_crosswalk_v02.csv")
    assert len(cw) == 73
    assert set(cw["cohort_id"]) == {"OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"}
    for col in ["primary_status", "S1_status", "S2_status", "S3_status"]:
        assert not cw[col].str.contains("UNMAPPED", case=False, na=False).any(), col
        assert cw[col].notna().all()
    for col in ["primary_label", "S1_label", "S2_label", "S3_label"]:
        assert set(cw[col].astype(str).unique()) <= {"0", "1", ""}
    # the previously unmapped categories were resolved, not silently erased
    assert len(cw) == 73
    assert not cw["primary_status"].isin(["UNMAPPED_REQUIRES_AMENDMENT"]).any()
    # every original vocabulary row is represented exactly once
    assert cw.groupby(["cohort_id", "annotation_raw"]).size().eq(1).all()


def test_eligibility_expected_checks_and_thresholds():
    el = _read("EXP011_eligibility_v01.csv")
    assert len(el) == 32 * 4
    assert set(el["label_set"]) == {"primary", "S1", "S2", "S3"}
    b = el[el.cohort_id == "BREAST_Wu2021"]
    assert sorted(b[(b.label_set == "primary") & (b.eligible == "yes")].section_id) == ["CID4535"]
    assert int(((b.label_set == "S2") & (b.eligible == "yes")).sum()) == 6
    c = el[el.cohort_id == "CRC_CMS_Valdeolivas2024"]
    assert int(((c.label_set == "primary") & (c.eligible == "yes")).sum()) == 12
    assert int(c[(c.label_set == "primary") & (c.eligible == "yes")].patient_id.nunique()) == 6
    o = el[el.cohort_id == "OSCC_Arora2023"]
    assert int(((o.label_set == "primary") & (o.eligible == "yes")).sum()) == 12
    assert int(o.patient_id.nunique()) == 10
    # threshold logic: eligible iff all four frozen thresholds pass
    e = el[el.eligible == "yes"]
    assert (e.n_labelled >= 100).all() and (e.n_pos >= 20).all() and (e.n_neg >= 20).all()
    assert (e.n_boundary_edges >= 10).all()
    ni = el[el.eligible == "no"]
    assert (ni.reason != "").all()


def test_edge_scores_bounds_and_zero_affinity_range():
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(7)
    q = rng.dirichlet(np.ones(4), size=60)
    aff = np.array([-1.0, -0.4, 0.2, 1.0])
    mf = rng.uniform(-1, 1, size=60)
    i = np.arange(0, 50); j = np.arange(5, 55)
    sc, rz = MEV.EXP008._edge_scores(q, aff, mf, i, j)
    assert rz is False
    for k, v in sc.items():
        assert np.isfinite(v).all(), k
        assert (v >= 0).all() and (v <= 1).all(), k
    # A is zero and flagged when affinity range is zero
    sc0, rz0 = MEV.EXP008._edge_scores(q, np.array([0.3, 0.3, 0.3, 0.3]), mf, i, j)
    assert rz0 is True and np.all(sc0["A_affinity_expected"] == 0)


def test_fitted_q_rows_are_probability_simplex():
    paths = sorted((ROOT / "experiments" / "EXP011_external_evaluation" / "fit_cache").glob("**/*.npz"))
    if not paths:
        pytest.skip("requires heavy fit cache (experiments/EXP011_external_evaluation/fit_cache)")
    for p in paths:
        z = np.load(p, allow_pickle=False)
        for k in ["q_aniso", "q_iso", "q_init"]:
            q = z[k]
            assert q.shape[1] == 4 and np.isfinite(q).all()
            assert np.allclose(q.sum(axis=1), 1.0, atol=1e-10), (p, k)
            assert (q >= -1e-12).all(), (p, k)


def test_her2st_regression_gate_and_reference():
    gate = json.loads((ROOT / "experiments" / "EXP011_external_evaluation" / "EXP011_her2st_gate_v01.json").read_text())
    assert gate["passed"] is True
    assert gate["max_abs_diff_auc_all_edge"] <= 5e-7
    assert gate["max_abs_diff_auprc_all_edge"] <= 5e-7
    ref = _read("EXP011_her2st_reference_v01.csv")
    assert set(ref.panel.unique()) == {"her2st_original_panel", "epithelial_primary", "breast_erbb2_sensitivity"}
    assert ref.groupby("panel").size().eq(1152).all()
    # Read frozen source data or metrics from the project root.
    exp8 = pd.read_csv(ROOT / "results" / "metrics" / "EXP008_her2st_metrics.csv")
    keys = ["section_id", "label_set", "q_source", "edge_score"]
    m = exp8[exp8.level == "edge"].merge(
        ref[(ref.panel == "her2st_original_panel") & (ref.level == "edge")],
        on=keys, suffixes=("_ref", "_ref2"))
    assert len(m) == 192
    assert np.max(np.abs(m.auc_ref.to_numpy() - m.auc_ref2.to_numpy())) <= 5e-7
    assert ref.auc.notna().all() and ref.auprc.notna().all()


def test_fallback_partition_counts_1485_and_220():
    pairs, triples = MEV.enumerate_unknown_clustering_partitions(12)
    assert len(pairs) == 1485 and len(set(pairs)) == 1485
    assert len(triples) == 220 and len(set(triples)) == 220
    assert all(len(p) == 2 and len(p[0]) == 2 and len(p[1]) == 2 and not set(p[0]) & set(p[1]) for p in pairs)
    assert all(len(t) == 3 for t in triples)
    # fallback not used because Supplementary Table 1 mapping was found: no bounds file expected
    assert not (ROOT / "results" / "metrics" / "EXP011_oscc_clustering_bounds_v01.csv").exists()
    assert (ROOT / "results" / "metrics" / "EXP011_oscc_mapping_provenance_v01.csv").exists()


def _synth_section_metrics():
    rows = []
    for sid, pid, au, ap, a in [("s1", "P1", 0.2, 0.1, 0.10), ("s2", "P1", 0.4, 0.3, 0.30),
                                ("s3", "P2", 0.7, 0.5, 0.20)]:
        rows.append({"cohort_id": "SYNTH", "patient_id": pid, "panel": "p", "label_set": "primary",
                     "level": "edge", "q_source": "q_aniso", "edge_score": "D_disagreement",
                     "aggregation": "edge", "section_id": sid, "is_baseline": "no",
                     "n_units": 10 if sid == "s1" else (20 if sid == "s2" else 5),
                     "positive_n": 2, "prevalence": a, "auc": au, "auprc": ap})
    return pd.DataFrame(rows)


def test_patient_aggregation_synthetic_reps(monkeypatch, tmp_path):
    sm = _synth_section_metrics()
    monkeypatch.setattr(MEV, "OUT", tmp_path)
    pm = MEV.build_patient_metrics(sm)
    assert len(pm) == 2
    p1 = pm[pm.patient_id == "P1"].iloc[0]
    p2 = pm[pm.patient_id == "P2"].iloc[0]
    assert p1.n_sections == 2 and p2.n_sections == 1
    assert np.isclose(p1.auc, 0.3) and np.isclose(p1.auprc, 0.2)
    assert np.isclose(p2.auc, 0.7) and np.isclose(p2.auprc, 0.5)
    assert p1.n_units_sum == 30 and p1.n_units_mean == 15
    assert np.isclose(p1.prevalence_mean, 0.2)
    assert p1.section_ids == "s1;s2"


def test_section_metrics_have_expected_grid_and_bounds():
    sm = _read("EXP011_section_metrics_v01.csv")
    el = _read("EXP011_eligibility_v01.csv")
    assert len(sm) == 0 or set(sm["level"].unique()) == {"edge", "node"}
    e = el[el.eligible == "yes"]
    expected = 0
    for (cid, sid), g in e.groupby(["cohort_id", "section_id"]):
        nls = len(set(g.label_set))
        panels = 2 if cid == "BREAST_Wu2021" else 1
        expected += nls * panels * 22
    assert len(sm) == expected, (len(sm), expected)
    # 12 q_aniso/q_iso/q_init x D/A/P/C edge rows + 2 baselines + 8 node rows per grid cell
    assert (sm.is_baseline == "no").sum() == len(sm) - 2 * (expected // 22)
    assert sm.loc[sm.edge_score.isin(MEV.EDGE_SCORES), "auc"].between(0, 1).all()
    assert sm.loc[sm.edge_score.isin(MEV.EDGE_SCORES), "auprc"].between(0, 1).all()
    assert not sm[["auc", "auprc"]].isna().any().any()
    assert set(sm.loc[sm.level == "edge", "edge_score"]) >= set(MEV.EDGE_SCORES) | {"marker_score_gradient", "m_field_q_aniso_gradient"}
