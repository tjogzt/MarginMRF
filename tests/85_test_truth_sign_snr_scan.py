#!/usr/bin/env python3
# Purpose: Test truth sign snr scan (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for EXP014 simulation factorial: coverage/derived fields, label-variant edge
counts, sign-flip summary consistency, proxy-branch decision and figure/source data."""
from __future__ import annotations

from pathlib import Path
import json

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def rd(name):
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(ROOT / "results" / "metrics" / name)


def test_factorial_coverage_and_derived_fields():
    w = rd("EXP014_factorial_metrics_wide_v01.csv")
    assert len(w) == 1080
    assert w.dataset_id.nunique() == 360
    assert (w.groupby("dataset_id").size() == 3).all()
    assert set(w.geometry) == {"compact", "infiltrative", "multifocal"}
    assert set(w.tau_um) == {25, 75, 150, 300}
    assert set(w.score_snr_level) == {"high", "medium", "low"}
    assert w.groupby("score_snr_level").quality_lambda.first().to_dict() == {"high": 0.6, "medium": 1.2, "low": 2.0}
    assert w.groupby("score_snr_level").size().eq(360).all()
    assert set(w.label_variant) == {"truth_sign", "exclude_band_100", "exclude_band_200"}
    numeric = w.select_dtypes(include=[np.number])
    assert np.isfinite(numeric.to_numpy()).all()
    assert not w.isna().any().any()
    assert np.allclose(w.P_minus_D_auc, w.P_auc - w.D_auc)
    assert np.allclose(w.D_minus_C_auc, w.D_auc - w.C_auc)
    assert np.allclose(w.P_minus_D_auprc, w.P_auprc - w.D_auprc)
    assert np.allclose(w.D_minus_C_auprc, w.D_auprc - w.C_auprc)
    assert np.allclose(w.boundary_edge_prevalence, w.n_positive_edges / w.n_edges)
    assert np.allclose(w.gradient_score_ratio, w.marker_score_gradient_auc / w.score_tumour_auc)
    assert w[["D_auc", "A_auc", "P_auc", "C_auc"]].to_numpy().min() >= 0
    assert w[["D_auc", "A_auc", "P_auc", "C_auc"]].to_numpy().max() <= 1
    lg = rd("EXP014_factorial_metrics_v01.csv")
    assert len(lg) == 6480
    assert set(lg.edge_score) == {"D_disagreement", "A_affinity_expected", "P_tumour_state",
                                  "C_current_product", "marker_score_gradient", "m_field_q_aniso_gradient"}
    assert len(lg.dataset_id.unique()) == 360
    assert (lg.is_baseline == "yes").sum() == 1080 * 2


def test_label_variant_edge_counts_expected():
    w = rd("EXP014_factorial_metrics_wide_v01.csv")
    got = w.groupby(["geometry", "label_variant"]).agg(
        n_labelled=("n_labelled", "first"), n_edges=("n_edges", "first"),
        n_positive_edges=("n_positive_edges", "first")).reset_index()
    got = {tuple(r[:2]): (int(r.n_labelled), int(r.n_edges), int(r.n_positive_edges)) for r in got.itertuples(index=False)}
    exp = {
        ("compact", "truth_sign"): (961, 2760, 107), ("compact", "exclude_band_100"): (861, 2460, 79),
        ("compact", "exclude_band_200"): (769, 2184, 68), ("infiltrative", "truth_sign"): (961, 2760, 116),
        ("infiltrative", "exclude_band_100"): (871, 2490, 81), ("infiltrative", "exclude_band_200"): (785, 2232, 57),
        ("multifocal", "truth_sign"): (961, 2760, 118), ("multifocal", "exclude_band_100"): (845, 2412, 84),
        ("multifocal", "exclude_band_200"): (740, 2097, 65),
    }
    assert got == exp
    # all variants have positive and negative edge units (no degenerate Delaunay graph)
    for k, (_, ne, npos) in got.items():
        assert 0 < npos < ne


def test_sign_flip_summary_consistency_and_tau_not_main():
    w = rd("EXP014_factorial_metrics_wide_v01.csv")
    sf = rd("EXP014_sign_flip_summary_v01.csv")
    fe = rd("EXP014_factor_effect_v01.csv")
    assert len(sf) == 8 and len(fe) == 8
    # eta2: P-D dominated by label variant; D-C dominated by score SNR; tau neither
    top = fe.sort_values(["contrast", "eta_squared_cell_means"], ascending=[True, False]).groupby("contrast").head(1).set_index("contrast")
    assert top.loc["P_minus_D", "factor"] == "label_variant"
    assert top.loc["D_minus_C", "factor"] == "score_snr_level"
    tau_eta = fe[fe.factor == "tau_um"].set_index("contrast").eta_squared_cell_means
    assert (tau_eta < 0.05).all()
    # sign flip counts from flip surface: recompute tau + SNR counts from cell means
    fc = w.groupby(["geometry", "label_variant", "score_snr_level", "tau_um"], as_index=False).agg(
        P_minus_D_auc=("P_minus_D_auc", "mean"), D_minus_C_auc=("D_minus_C_auc", "mean"))
    # exact published counts for tau and score SNR
    exp_counts = {("P_minus_D", "tau_um"): (8, 27, 6), ("P_minus_D", "score_snr_level"): (19, 36, 15),
                  ("D_minus_C", "tau_um"): (7, 27, 7), ("D_minus_C", "score_snr_level"): (26, 36, 26)}
    for (con, fac), (anyc, nst, both) in exp_counts.items():
        r = sf[(sf.contrast == con) & (sf.factor == fac)].iloc[0]
        assert int(r.n_strata) == nst
        assert int(r.n_strata_with_any_adjacent_sign_change) == anyc
        assert int(r.n_strata_with_both_positive_and_negative_levels) == both
    # mixed-band exclusion does not manufacture a P advantage in this simulation
    m = w.groupby("label_variant")[["P_minus_D_auc", "D_minus_C_auc"]].mean()
    assert m.loc["truth_sign", "P_minus_D_auc"] > 0.2
    assert abs(m.loc["exclude_band_100", "P_minus_D_auc"]) < 0.02
    assert m.loc["exclude_band_200", "P_minus_D_auc"] < 0.0
    # sign counts overall
    assert int((w.P_minus_D_auc > 0).sum()) == 815


def test_proxy_branch_not_frozen_and_no_external_check():
    rec = json.loads((ROOT / "experiments" / "EXP014_simulation_causal_moderators" / "EXP014_proxy_freeze_v01.json").read_text())
    assert rec["condition_met"] is False
    assert rec["proxy_frozen"] is False
    assert rec["proxy_threshold"] is None
    assert rec["external_22_check"]["performed"] is False
    assert rec["main_factor_by_contrast"]["P_minus_D"] != "tau_um"
    assert rec["main_factor_by_contrast"]["D_minus_C"] != "tau_um"
    assert not (ROOT / "results" / "metrics" / "EXP014_proxy_external_check_v01.csv").exists()


def test_figure_and_source_data_synchronized():
    # Read frozen source data or metrics from the project root.
    src = pd.read_csv(ROOT / "results" / "figures" / "source_data" / "FigEXP014_flip_surface_v01_source_data.csv")
    assert len(src) == 72
    assert set(src.figure_panel) == {"P_minus_D", "D_minus_C"}
    fc = rd("EXP014_flip_surface_v01.csv")
    assert len(fc) == 108
    for _, row in src.iterrows():
        d = fc[(fc.label_variant == row.label_variant) & (fc.score_snr_level == row.score_snr_level) & (fc.tau_um == row.tau_um)]
        col = "mean_P_minus_D_auc" if row.figure_panel == "P_minus_D" else "mean_D_minus_C_auc"
        assert np.isclose(row.mean_contrast_auc_across_geometries, d[col].mean())
    for name in ["FigEXP014_flip_surface_v01.png", "FigEXP014_flip_surface_v01.pdf"]:
        p = ROOT / "results" / "figures" / "main" / name
        assert p.exists() and p.stat().st_size > 1000
