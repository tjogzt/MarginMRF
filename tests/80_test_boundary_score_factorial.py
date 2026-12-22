# Purpose: Test boundary score factorial (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Formula and invariant tests for EXP008 (TASK008)."""
import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF


def _load_exp8():
    p = ROOT / "scripts" / "19_run_boundary_score_factorial.py"
    spec = importlib.util.spec_from_file_location("exp008_boundary_score_factorial", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


e8 = _load_exp8()


def test_dapc_formulas_and_range_zero_flag():
    q = np.array([[1.0, 0.0], [0.0, 1.0]])
    aff = np.array([0.0, 1.0])
    mf = np.array([0.0, 1.0])
    out, rz = e8._edge_scores(q, aff, mf, np.array([0]), np.array([1]))
    assert rz is False
    assert np.allclose(out["D_disagreement"], [1.0])
    assert np.allclose(out["A_affinity_expected"], [1.0])
    assert np.allclose(out["P_tumour_state"], [0.5])
    assert np.allclose(out["C_current_product"], [1.0])
    # same cluster: D/A/C are zero; P is .5 because a single state has p=.5 at aff=[0,1]
    out2, _ = e8._edge_scores(q, aff, mf, np.array([0]), np.array([0]))
    assert np.allclose([out2[k][0] for k in ("D_disagreement", "A_affinity_expected", "C_current_product")], 0.0)
    assert np.allclose(out2["P_tumour_state"], [0.5])
    # affinity range zero must be flagged and A=0
    out3, rz3 = e8._edge_scores(q, np.array([0.2, 0.2]), mf, np.array([0]), np.array([1]))
    assert rz3 is True
    assert np.allclose(out3["A_affinity_expected"], 0.0)


def test_or_aggregation_and_mean():
    n = 2
    i = np.array([0, 0, 1])
    edge = np.array([0.2, 0.5, 0.2])
    o = e8.aggregate("or_k6", i, n, edge)
    assert np.allclose(o, [1 - 0.8 * 0.5, 1 - 0.8])
    m = e8.aggregate("mean_k6", i, n, edge)
    assert np.allclose(m, [0.35, 0.2])
    mx = e8.aggregate("max_k6", i, n, edge)
    assert np.allclose(mx, [0.5, 0.2])


def test_grid4_edges_from_coordinates_only():
    coords = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float) * 100.0
    i, j = e8.grid4_edges(coords, 100.0)
    assert len(i) == 4
    edges = {tuple(sorted((int(a), int(b)))) for a, b in zip(i, j)}
    assert edges == {(0, 1), (2, 3), (0, 2), (1, 3)}
    # removing a node removes incident edges; no kNN fallback
    i2, j2 = e8.grid4_edges(coords[[0, 1, 2]], 100.0)
    assert len(i2) == 2
    assert {tuple(sorted((int(a), int(b)))) for a, b in zip(i2, j2)} == {(0, 1), (0, 2)}


def test_q_init_returned_and_rows_sum_to_one():
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(0)
    yy, xx = np.meshgrid(np.arange(5), np.arange(8))
    coords = np.column_stack([xx.ravel(), yy.ravel()]).astype(float) * 100.0
    X = rng.normal(size=(len(coords), 20))
    out = MarginMRF(n_domains=4, seed=0, anisotropic=True).fit_predict(X, coords)
    assert "q_init" in out
    q0 = out["q_init"]
    assert q0.shape == (len(coords), 4)
    assert np.allclose(q0.sum(axis=1), 1.0)
    assert (q0 >= 0).all()
    assert out["q"].shape == q0.shape
