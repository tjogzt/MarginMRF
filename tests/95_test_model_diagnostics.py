# Purpose: Test model diagnostics (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
import csv
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF
from marginmrf import simulate_margin

DIAG_KEYS = ("n_band", "median_gmag_band", "amplitude_est",
             "tau_est_corrected_um", "tau_status")


def _fit(geometry, tau, seed, anisotropic=True):
    sim = simulate_margin(geometry=geometry, tau_um=tau, seed=seed)
    out = MarginMRF(anisotropic=anisotropic, seed=seed).fit_predict(
        sim["X"], sim["coords"], sim["malignant_score"])
    return sim, out


def test_diagnostics_keys_and_formulas():
    _, out = _fit("infiltrative", 75, 0)
    for key in DIAG_KEYS:
        assert key in out, key
    assert isinstance(out["n_band"], int)
    assert out["n_band"] == int(np.sum(np.abs(out["m_field"]) < 0.35))
    assert out["tau_status"] == "ok"
    assert np.isfinite(out["median_gmag_band"])
    assert np.isfinite(out["amplitude_est"])
    assert np.isclose(
        out["tau_est_corrected_um"],
        out["amplitude_est"] / out["median_gmag_band"], rtol=1e-12)


def test_tau_status_insufficient_band_known_exp001_nan_case():
    _, out = _fit("infiltrative", 25, 1)
    assert out["n_band"] < 10
    assert out["tau_status"] == "insufficient_band"
    assert math.isnan(out["tau_est_um"])
    assert math.isnan(out["tau_est_corrected_um"])


def test_v0_tau_est_unchanged_against_exp001_csv():
    path = ROOT / "results/metrics/EXP001_simulation_metrics.csv"
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    row = next(r for r in rows if r["geometry"] == "infiltrative"
               and int(r["tau_true_um"]) == 75 and int(r["seed"]) == 0
               and r["model"] == "anisotropic")
    expected = float(row["tau_est_um"])
    assert math.isclose(expected, 168.985174012356, rel_tol=1e-12)
    _, out = _fit("infiltrative", 75, 0)
    assert math.isclose(out["tau_est_um"], expected, rel_tol=1e-6)
