# Purpose: Test simulate (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]/"src"))
import numpy as np
from marginmrf import simulate_margin
from marginmrf import MarginMRF

def test_shapes_and_boundary():
    sim = simulate_margin(seed=0)
    assert sim["X"].shape[0] == len(sim["coords"])
    assert sim["boundary_true"].sum() > 20
    out = MarginMRF(seed=0).fit_predict(sim["X"], sim["coords"],
                                        sim["malignant_score"])
    assert out["q"].shape[0] == len(sim["coords"])
    assert np.allclose(out["q"].sum(1), 1.0)
    assert np.isfinite(out["tau_est_um"])
