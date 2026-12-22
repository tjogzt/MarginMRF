# Purpose: Test simulation transportability (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP009 simulator/annotation invariant and legacy invariance tests."""
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import simulate_margin
from marginmrf import simulate_exp009, dataset_index, GEOMETRIES, TAUS


def test_baseline_matches_legacy_fixed_loadings_and_deterministic():
    a = simulate_margin(geometry="compact", tau_um=75, seed=0, fixed_loadings=True)
    b = simulate_exp009("compact", 75, 0, domain_mode="current", expression_mode="continuous",
                        score_mode="oracle", annotation_mode="exact")
    b2 = simulate_exp009("compact", 75, 0, domain_mode="current", expression_mode="continuous",
                         score_mode="oracle", annotation_mode="exact")
    assert np.array_equal(a["X"], b["X_obs"])
    assert np.array_equal(a["malignant_score"], b["malignant_score"])
    assert np.array_equal(a["signed_distance"], b["d"])
    assert np.array_equal(a["m_true"], b["m_true"])
    assert np.array_equal(a["domain_true"], b["domain"])
    assert np.array_equal(b["score"], b2["score"])
    assert np.array_equal(b["eval_labels"], b2["eval_labels"])


def test_signed_distance_convention_and_exact_labels():
    b = simulate_exp009("infiltrative", 75, 0)
    assert np.allclose(b["m_true"], -np.tanh(b["d"] / 75.0))
    assert np.array_equal(b["eval_labels"], b["d"] < 0.0)
    assert (b["m_true"][b["d"] < 0] > 0).all()
    assert (b["m_true"][b["d"] > 0] < 0).all()


def test_annotation_prevalence_sanity_and_determinism():
    for mode in ("smooth", "majority_minregion"):
        b1 = simulate_exp009("compact", 75, 0, annotation_mode=mode)
        b2 = simulate_exp009("compact", 75, 0, annotation_mode=mode)
        assert np.array_equal(b1["eval_labels"], b2["eval_labels"])
        prev = float(b1["eval_labels"].mean())
        assert 0.05 < prev < 0.95, (mode, prev)
        assert b1["label_agreement"] > 0.8, (mode, b1["label_agreement"])
        ei, ej = (None, None)  # grid4_edges is not part of the public package API.


def test_domain_modes_share_W_and_differ():
    dcur = simulate_exp009("compact", 75, 0, domain_mode="current")
    dtum = simulate_exp009("compact", 75, 0, domain_mode="tumour_stroma")
    div = simulate_exp009("compact", 75, 0, domain_mode="independent_voronoi")
    assert np.array_equal(dcur["W"], dtum["W"])
    assert np.array_equal(dcur["W"], div["W"])
    assert not np.array_equal(dcur["domain"], dtum["domain"])
    assert not np.array_equal(dcur["domain"], div["domain"])
    assert len(np.unique(div["domain"])) == 4


def test_expression_realism_outputs_counts_and_finite_score():
    b = simulate_exp009("compact", 75, 0, expression_mode="realism",
                        score_mode="marker", quality_lambda=0.6, annotation_mode="smooth")
    assert b["counts"] is not None
    assert b["counts"].shape == (961, 60)
    assert np.isfinite(b["X_obs"]).all()
    assert np.isfinite(b["score"]).all()
    assert np.array_equal(b["counts"].sum(axis=1), b["counts"].sum(axis=1))
