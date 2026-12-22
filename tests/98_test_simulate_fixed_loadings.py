# Purpose: Test simulate fixed loadings (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for fixed gene loadings and a priori marker panels in simulate_margin."""
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import MarginMRF
from marginmrf import simulate_margin


def test_fixed_loadings_and_markers_identical_across_seeds_and_geometries():
    ref = simulate_margin(geometry="infiltrative", tau_um=25, seed=0,
                          fixed_loadings=True)
    W = ref["W"]
    tumor = np.asarray(ref["tumor_marker_idx"])
    stromal = np.asarray(ref["stromal_marker_idx"])
    assert W.shape == (12, 60)
    assert tumor.shape == (8,)
    assert stromal.shape == (8,)
    assert np.array_equal(tumor, np.argsort(W[0] - W[1])[::-1][:8])
    assert np.array_equal(stromal, np.argsort(W[1] - W[0])[::-1][:8])
    assert set(tumor.tolist()).isdisjoint(stromal.tolist())
    for geometry in ("compact", "infiltrative", "multifocal"):
        for seed in range(10):
            sim = simulate_margin(geometry=geometry, tau_um=25, seed=seed,
                                  fixed_loadings=True)
            assert np.array_equal(sim["W"], W)
            assert np.array_equal(sim["tumor_marker_idx"], tumor)
            assert np.array_equal(sim["stromal_marker_idx"], stromal)


def test_legacy_mode_unchanged_and_no_extra_fixed_keys():
    sim = simulate_margin(geometry="infiltrative", tau_um=75, seed=0)
    assert "W" not in sim
    assert "tumor_marker_idx" not in sim
    assert "stromal_marker_idx" not in sim
    out = MarginMRF(anisotropic=True, seed=0).fit_predict(
        sim["X"], sim["coords"], sim["malignant_score"])
    assert math.isclose(out["tau_est_um"], 168.985174012356, rel_tol=1e-6)
