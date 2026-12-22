# Purpose: Test tau profile (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for signed-distance estimation and tau profile fitting."""
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import estimate_signed_distance, fit_tau_profile


def test_synthetic_profile_recovers_tau_and_amplitude():
    s = np.linspace(-1000, 1000, 2001)
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(0)
    values = 0.1 - 0.8 * np.tanh(s / 120.0) + rng.normal(0, 0.03, s.size)
    res = fit_tau_profile(s, values)
    assert res["status"] == "ok"
    assert abs(res["tau"] - 120.0) / 120.0 < 0.15
    assert abs(res["a"] - 0.8) < 0.1
    assert res["n_used"] == int(np.sum(np.abs(s) <= 800.0))
    assert math.isfinite(res["rmse"])


def test_signed_distance_disc_sign_convention():
    axis = np.arange(-2000, 2001, 100.0)
    xx, yy = np.meshgrid(axis, axis)
    coords = np.column_stack([xx.ravel(), yy.ravel()])
    r = np.sqrt(coords[:, 0] ** 2 + coords[:, 1] ** 2)
    m_field = np.where(r < 500.0, 1.0, -1.0)
    s, status = estimate_signed_distance(coords, m_field, 100.0)
    assert status == "ok"
    assert s is not None
    assert np.all(s[r < 500.0] < 0.0)
    assert np.all(s[r > 500.0] > 0.0)
    near = np.abs(r - 500.0) <= 100.0
    assert np.median(np.abs(s[near])) < 100.0


def test_single_sign_field_returns_none_and_status():
    coords = np.column_stack([np.arange(10.0), np.zeros(10)])
    m_field = np.ones(10)
    s, status = estimate_signed_distance(coords, m_field, 100.0)
    assert s is None
    assert status == "single_sign_field"
    res = fit_tau_profile(None, np.ones(10))
    assert math.isnan(res["tau"])
    assert res["status"] == "no_signed_distance"
