#!/usr/bin/env python3
# Purpose: Test affinity mismatch scan (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for EXP015 affinity-mismatch simulation, gate, proxies and post-hoc summaries."""
from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
M = ROOT / "results" / "metrics"
E = ROOT / "experiments" / "EXP015_affinity_mismatch"


# Read frozen source data or metrics from the project root.
def rd(n): return pd.read_csv(M / n)


def test_factorial_coverage_and_calibration():
    w = rd("EXP015_mismatch_metrics_v01.csv")
    assert len(w) == 240 and w.dataset_id.nunique() == 240
    assert set(w.geometry) == {"compact", "infiltrative", "multifocal"}
    assert set(w.delta_score_sd) == {0.0, 0.5, 1.0, 1.5}
    assert set(w.edge_fraction) == {0.2, 0.4}
    assert (w.groupby(["geometry", "delta_score_sd", "edge_fraction"]).size() == 10).all()
    assert not w.isna().any().any()
    assert np.isfinite(w.select_dtypes(include=[np.number]).to_numpy()).all()
    assert np.allclose(w.P_minus_D_auc, w.P_auc - w.D_auc)
    assert np.allclose(w.D_minus_C_auc, w.D_auc - w.C_auc)
    assert np.all(w.loc[w.delta_score_sd == 0, "c_attenuation"].to_numpy() == 0)
    assert np.allclose(w.achieved_score_shift, w.target_score_shift)
    assert int((w.achieved_score_shift > 0).sum()) == 180
    assert (w.score_sd0 > 0).all()
    assert w.n_edges.eq(2760).all()
    npos = w.groupby("geometry").n_positive_edges.first().to_dict()
    assert npos == {"compact": 107, "infiltrative": 116, "multifocal": 118}
    assert "label_variant" not in w.columns
    assert (w.boundary_edge_prevalence > 0).all()


def test_prespecified_gate_not_met_and_no_proxy_frozen():
    gate = json.loads((E / "EXP015_prespecified_gate_v01.json").read_text())
    w = rd("EXP015_mismatch_metrics_v01.csv"); cs = rd("EXP015_mismatch_cell_summary_v01.csv")
    assert gate["gate_passed"] is False
    c1 = gate["criteria"]["p_minus_d_monotone_and_flip"]
    assert c1["strictly_decreasing"] is True and c1["negative_at_1.5"] is False
    assert c1["n_cells_negative_at_1.5"] == 0
    assert (w.P_minus_D_auc > 0).all() and (cs.P_minus_D_auc > 0).all()
    c2 = gate["criteria"]["d_absolute_auc_stable"]
    assert c2["passed"] is True and c2["overall_abs_change_0_to_1.5"] <= 0.03
    c3 = gate["criteria"]["a_intermediate"]
    assert c3["passed"] is True and c3["cells_A_between_D_P"] == 24
    pf = json.loads((E / "EXP015_proxy_freeze_v01.json").read_text())
    assert pf["gate_passed"] is False and pf["proxy_frozen"] is False
    assert pf["threshold"] is None and pf["proxy"] is None
    assert pf["external_22_check_performed"] is False
    assert not (M / "EXP015_proxy_external_check_v01.csv").exists()
    pe = rd("EXP015_proxy_candidate_eval_v01.csv")
    assert set(pe.candidate) == {"affinity_range", "affinity_vector_entropy", "corr_p_marker_score", "p_bimodality_coefficient"}
    assert (pe.n_positive_P_minus_D_cells == 0).all()
    assert pe.auc_cell_level.isna().all() and (~pe.usable_for_threshold).all()


def test_cell_summary_consistency_and_dose_response():
    w = rd("EXP015_mismatch_metrics_v01.csv"); cs = rd("EXP015_mismatch_cell_summary_v01.csv")
    assert len(cs) == 24
    assert sorted(cs.A_between_D_P.astype(bool).tolist()) == [True] * 24
    mean = w.groupby("delta_score_sd").P_minus_D_auc.mean().to_dict()
    assert all(mean[a] < mean[b] for a, b in zip([0.5, 1.0, 1.5], [0.0, 0.5, 1.0]))
    assert mean[1.5] > 0
    dd = w.groupby("delta_score_sd").D_auc.mean().to_dict()
    assert abs(dd[1.5] - dd[0.0]) <= 0.03
    for _, r in cs.iterrows():
        d = w[(w.geometry == r.geometry) & (w.delta_score_sd == r.delta_score_sd) & (w.edge_fraction == r.edge_fraction)]
        assert np.isclose(d.D_auc.mean(), r.D_auc) and np.isclose(d.P_minus_D_auc.mean(), r.P_minus_D_auc)


def test_figure_source_data_and_affinity_posthoc_table():
    # Read frozen source data or metrics from the project root.
    src = pd.read_csv(ROOT / "results" / "figures" / "source_data" / "FigEXP015_mismatch_dose_response_v01_source_data.csv")
    assert len(src) == 96 and set(src.outcome) == {"D_auc", "A_auc", "P_auc", "P_minus_D_auc"}
    cs = rd("EXP015_mismatch_cell_summary_v01.csv")
    for _, r in src.iterrows():
        d = cs[(cs.geometry == r.geometry) & (cs.edge_fraction == r.edge_fraction) & (cs.delta_score_sd == r.delta_score_sd)]
        assert len(d) == 1 and np.isclose(d[r.outcome].iloc[0], r.mean_auc)
        assert np.isclose(r.sem_auc, r.sd_auc / np.sqrt(10))
    for f in ["FigEXP015_mismatch_dose_response_v01.png", "FigEXP015_mismatch_dose_response_v01.pdf"]:
        p = ROOT / "results" / "figures" / "main" / f
        assert p.exists() and p.stat().st_size > 1000
    ar = rd("EXP015_affinity_range_posthoc_v01.csv")
    assert len(ar) == 6
    assert set(ar.scope) == {"patient_level_22", "section_level_calibration"}
    assert ar.posthoc_descriptive.all() and ar.no_test.all()
    med = ar[ar.scope == "patient_level_22"].set_index("cancer_type").median_affinity_range.to_dict()
    assert abs(med["OSCC"] - 0.621097) < 1e-5
    assert abs(med["CRC"] - 0.701411) < 1e-5
    assert abs(med["breast"] - 0.675183) < 1e-5
    mh = rd("EXP015_confirmation_cohort_metadata_hunt_v01.csv")
    assert len(mh) >= 5
    assert {"spot_level_pathology_annotation", "n_patients", "annotation_vocabulary", "access_path"}.issubset(mh.columns)
