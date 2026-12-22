# Purpose: Test gradient vectorised (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Equivalence tests for the vectorised per-node gradient estimator."""
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import MarginMRF, build_knn_graph, estimate_gradient
from marginmrf import simulate_margin


def brute_estimate_gradient(coords, values, i, j):
    n = len(coords)
    grad = np.zeros((n, 2))
    for a in range(n):
        nb = j[i == a]
        A = coords[nb] - coords[a]
        b = values[nb] - values[a]
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
        grad[a] = sol
    return grad


def test_vectorised_gradient_matches_bruteforce_random():
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(20261220)
    coords = rng.normal(size=(250, 2)) * 3.0
    values = rng.normal(size=250)
    i, j, _ = build_knn_graph(coords, k=6)
    got = estimate_gradient(coords, values, i, j)
    expected = brute_estimate_gradient(coords, values, i, j)
    assert np.max(np.abs(got - expected)) < 1e-8


def test_vectorised_gradient_matches_bruteforce_singular_line():
    coords = np.column_stack([np.arange(12, dtype=float), np.zeros(12)])
    values = 2.0 * coords[:, 0] + 1.0
    i, j, _ = build_knn_graph(coords, k=6)
    got = estimate_gradient(coords, values, i, j)
    expected = brute_estimate_gradient(coords, values, i, j)
    assert np.max(np.abs(got - expected)) < 1e-8


def test_legacy_tau_regression_after_vectorisation():
    sim = simulate_margin(geometry="infiltrative", tau_um=75, seed=0)
    out = MarginMRF(anisotropic=True, seed=0).fit_predict(
        sim["X"], sim["coords"], sim["malignant_score"])
    assert math.isclose(out["tau_est_um"], 168.985174012356, rel_tol=1e-6)
