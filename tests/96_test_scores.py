# Purpose: Test scores (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for score construction in EXP003."""
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import build_knn_graph, neighbour_mean
from marginmrf import encoder_embedding, marker_score, select_pc_score
from marginmrf import simulate_margin


def test_marker_score_positive_with_m_true():
    sim = simulate_margin(geometry="infiltrative", tau_um=75, seed=0,
                          fixed_loadings=True)
    score = marker_score(sim["X"], sim["tumor_marker_idx"],
                         sim["stromal_marker_idx"])
    r = float(np.corrcoef(score, sim["m_true"])[0, 1])
    assert r > 0.5
    assert np.isfinite(score).all()


def test_select_pc_score_valid_and_finite_diagnostics():
    sim = simulate_margin(geometry="infiltrative", tau_um=75, seed=0,
                          fixed_loadings=True)
    score, chosen, diag = select_pc_score(sim["X"], sim["coords"])
    assert isinstance(chosen, int)
    assert 0 <= chosen < 6
    assert score.shape == sim["m_true"].shape
    assert np.isfinite(score).all()
    assert set(diag) == {"pc_index", "moran_i", "bimodality_coefficient",
                        "criterion"}
    assert len(diag["pc_index"]) == 6
    for key in ("moran_i", "bimodality_coefficient", "criterion"):
        vals = np.asarray(diag[key], dtype=float)
        assert vals.shape == (6,)
        assert np.isfinite(vals).all()
    assert chosen == int(np.argmax(diag["criterion"]))


def test_encoder_embedding_pc1_matches_independent_model_path():
    sim = simulate_margin(geometry="infiltrative", tau_um=75, seed=0,
                          fixed_loadings=True)
    X, coords = sim["X"], sim["coords"]
    H = encoder_embedding(X, coords)
    n = len(coords)
    i, j, _ = build_knn_graph(coords, k=6)
    Xs = (X - X.mean(0)) / (X.std(0) + 1e-8)
    # Fixed SVD encoder: no trainable parameters.
    U, S, _ = np.linalg.svd(Xs, full_matrices=False)
    H_ref = U[:, :6] * S[:6]
    H_ref = H_ref / (H_ref.std(0) + 1e-8)
    for _ in range(2):
        H_ref = 0.5 * H_ref + 0.5 * neighbour_mean(H_ref, i, j, n)
    corr = abs(float(np.corrcoef(H[:, 0], H_ref[:, 0])[0, 1]))
    assert corr > 0.999
    assert np.allclose(H, H_ref)
