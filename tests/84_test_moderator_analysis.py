#!/usr/bin/env python3
# Purpose: Test moderator analysis (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK013 tests: absolute table, 22-patient moderator data and Spearman, S1,
secondary summaries, HER2ST panel comparisons and figure/source-data consistency."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]


def _load_main():
    spec = importlib.util.spec_from_file_location(
        "exp013_main", ROOT / "scripts" / "36_run_moderator_analysis.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MEV = _load_main()


def rd(name):
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(ROOT / "results" / "metrics" / name)


def test_absolute_values_complete_and_breast_s2_present():
    a = rd("EXP013_absolute_values_v01.csv")
    assert len(a) == 16
    assert not a.isna().any().any()
    assert set(a.cohort_id) == {"OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"}
    for cid in ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024"]:
        assert len(a[a.cohort_id == cid]) == 4
    b = a[a.cohort_id == "BREAST_Wu2021"]
    assert len(b) == 8 and set(b.panel) == {"epithelial_primary", "breast_erbb2_sensitivity"}
    bs2 = b[b.label_set == "S2"]
    assert len(bs2) == 2
    for col in ["D_auc", "A_auc", "P_auc", "C_auc", "marker_grad_auc", "m_field_grad_auc",
                "D_auprc", "A_auprc", "P_auprc", "C_auprc", "marker_grad_auprc", "m_field_grad_auprc"]:
        assert np.isfinite(bs2[col]).all() and (bs2[col] > 0).all()
    long = rd("EXP013_absolute_values_long_v01.csv")
    assert len(long) == 16 * 6 * 2
    assert set(long.metric) == {"auc", "auprc"}
    assert set(long[long.is_baseline == "yes"].edge_score) == {"marker_score_gradient", "m_field_q_aniso_gradient"}


def test_moderator_22_patients_complete():
    mod = rd("EXP011_moderator_v01.csv")
    assert len(mod) == 22
    assert mod.cohort_id.value_counts().to_dict() == {
        "OSCC_Arora2023": 10, "CRC_CMS_Valdeolivas2024": 6, "BREAST_Wu2021": 6}
    assert set(mod[mod.cohort_id == "BREAST_Wu2021"].label_set) == {"S2"}
    assert set(mod[mod.cohort_id != "BREAST_Wu2021"].label_set) == {"primary"}
    assert not mod.isna().any().any()
    assert mod.n_sections.between(1, 2).all()
    assert np.allclose(mod.D_minus_C_auc, mod.D_auc - mod.C_auc)
    assert np.allclose(mod.P_minus_D_auc, mod.P_auc - mod.D_auc)
    assert np.allclose(mod.A_minus_C_auc, mod.A_auc - mod.C_auc)
    assert np.allclose(mod.A_minus_D_auc, mod.A_auc - mod.D_auc)
    # patient-level calibration is an arithmetic mean of eligible sections: check one 2-section patient
    p7 = mod[(mod.patient_id == "P7") & (mod.cohort_id == "OSCC_Arora2023")].iloc[0]
    assert p7.n_sections == 2 and p7.section_ids == "sample_7;sample_8"
    cal = rd("EXP011_calibration_v01.csv")
    cc = cal[(cal.cohort_id == "OSCC_Arora2023") & (cal.label_set == "primary") & (cal.patient_id == "P7")]
    assert np.isclose(p7.marker_score_tumour_auc, cc.marker_score_tumour_auc.mean())


def test_spearman_target_moderator_recomputed():
    mod = rd("EXP011_moderator_v01.csv")
    sp = rd("EXP013_moderator_spearman_v01.csv")
    assert len(sp) == 80
    assert set(sp.scope) == {"pooled_22_mixed_label_sets", "within_cohort"}
    for con, col in [("P-D", "P_minus_D_auc"), ("D-C", "D_minus_C_auc")]:
        d = sp[(sp.scope == "pooled_22_mixed_label_sets") & (sp.moderator == "marker_score_tumour_auc") & (sp.contrast == con)].iloc[0]
        assert d.n_patients == 22
        r, p = spearmanr(mod.marker_score_tumour_auc, mod[col])
        assert np.isclose(d.spearman_rho, r) and np.isclose(d.p_value_two_sided_unadjusted, p)
    # the pre-specified target hypothesis is not supported by these 22 patient values
    f = sp[(sp.scope == "pooled_22_mixed_label_sets") & (sp.moderator == "marker_score_tumour_auc") & sp.contrast.eq("P-D")].iloc[0]
    assert abs(f.spearman_rho) < 0.2
    assert f.evidence_role.startswith("hypothesis_generating_only")
    sg = rd("EXP013_moderator_sign_groups_v01.csv")
    assert len(sg) == 4 and (sg.n_positive + sg.n_negative + sg.n_zero == 22).all()


def test_s1_retains_crc_c_and_oscc_d_advantages_but_not_p():
    c = rd("EXP013_s1_contrast_comparison_v01.csv")
    c = c[c.metric == "auc"]
    def row(cid, contrast):
        z = c[(c.cohort_id == cid) & (c.contrast == contrast)]
        assert len(z) == 1
        return z.iloc[0]
    crc_dc = row("CRC_CMS_Valdeolivas2024", "D-C")
    crc_ac = row("CRC_CMS_Valdeolivas2024", "A-C")
    assert crc_dc.s1_mean < 0 and crc_dc.s1_ci_high < 0 and crc_dc.s1_n_positive == 0
    assert crc_ac.s1_mean < 0 and crc_ac.s1_ci_high < 0
    oscc_dc = row("OSCC_Arora2023", "D-C")
    assert oscc_dc.s1_mean > 0 and oscc_dc.s1_ci_low > 0
    crc_pd = row("CRC_CMS_Valdeolivas2024", "P-D")
    assert crc_pd.s1_mean < crc_pd.primary_mean
    cal = rd("EXP013_s1_calibration_comparison_v01.csv")
    crc_prim = cal[(cal.cohort_id == "CRC_CMS_Valdeolivas2024") & (cal.label_set == "primary")].marker_score_auc_section_median.iloc[0]
    crc_s1 = cal[(cal.cohort_id == "CRC_CMS_Valdeolivas2024") & (cal.label_set == "S1")].marker_score_auc_section_median.iloc[0]
    assert crc_s1 > crc_prim


def test_secondary_tables_coverage():
    qs = rd("EXP013_q_source_summary_v01.csv")
    assert len(qs) == 16
    e = qs[qs.panel == "epithelial_primary"]
    assert (e.q_aniso_mean_DAPC_auc > e.q_iso_mean_DAPC_auc).all()
    assert (e.q_aniso_mean_DAPC_auc > e.q_init_mean_DAPC_auc).all()
    ns = rd("EXP013_node_adjacency_summary_v01.csv")
    assert len(ns) == 12
    assert {"mean_k6_D_auc", "max_k6_P_auc"}.issubset(ns.columns)
    ac = rd("EXP013_auprc_concordance_v01.csv")
    assert len(ac) == 64 and ac.sign_agree.dtype == bool
    assert ac.sign_agree.sum() == 57
    assert ac[ac.panel == "epithelial_primary"].sign_agree.sum() == 45


def test_her2st_panel_comparison_and_baseline_availability():
    comp = rd("EXP013_her2st_panel_comparison_v01.csv")
    assert len(comp) == 24 and set(comp.panel) == {"her2st_original_panel", "epithelial_primary", "breast_erbb2_sensitivity"}
    assert (comp.n_sections == 8).all()
    de = rd("EXP013_her2st_panel_deltas_v01.csv")
    assert len(de) == 24 and set(de.label_set) == {"primary", "sensitivity"}
    # external panels are, on average, slightly lower than the original panel
    x = de[(de.comparison == "epithelial_primary_minus_her2st_original_panel") & (de.label_set == "primary")]
    assert x.mean_delta_auc.mean() < 0
    b = rd("EXP013_her2st_baseline_reference_v01.csv")
    assert len(b) == 4 and set(b.panel) == {"her2st_original_panel"}
    assert set(b.edge_score) == {"marker_score_gradient", "m_field_q_aniso_gradient"}


def test_figure_source_data_matches_moderator():
    # Read frozen source data or metrics from the project root.
    src = pd.read_csv(ROOT / "results" / "figures" / "source_data" / "FigEXP011_moderator_v01_source_data.csv")
    mod = rd("EXP011_moderator_v01.csv")
    assert len(src) == 44 and set(src.figure_panel) == {"P_minus_D", "D_minus_C"}
    a = src[src.figure_panel == "P_minus_D"].sort_values("patient_id")
    b = mod.sort_values("patient_id")
    assert np.allclose(a.x_marker_score_tumour_auc.to_numpy(), b.marker_score_tumour_auc.to_numpy())
    assert np.allclose(a.y_contrast_auc.to_numpy(), b.P_minus_D_auc.to_numpy())
    for name in ["FigEXP011_moderator_v01.png", "FigEXP011_moderator_v01.pdf"]:
        p = ROOT / "results" / "figures" / "main" / name
        assert p.exists() and p.stat().st_size > 1000
