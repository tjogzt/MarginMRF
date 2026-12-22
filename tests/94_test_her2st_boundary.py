# Purpose: Test her2st boundary (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Synthetic-grid tests for the HER2ST boundary-label construction."""
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import boundary_true_from_grid


def test_centre_positive_grid_boundary():
    gx, gy = np.meshgrid(np.arange(3), np.arange(3))
    gx = gx.ravel(); gy = gy.ravel()
    pos = np.zeros(9, dtype=bool)
    pos[4] = True  # centre (1, 1)
    b = boundary_true_from_grid(gx, gy, pos)
    # centre plus the 4 edge-neighbours are boundary_true; 4 corners are not
    assert int(b.sum()) == 5
    assert bool(b[4]) is True
    assert sorted(set(zip(gx[b].tolist(), gy[b].tolist()))) == sorted(
        [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1)])


def test_only_supplied_spots_count_for_boundary():
    # One positive node with no supplied neighbour is not a boundary.
    b = boundary_true_from_grid([0, 5], [0, 5], [True, False])
    assert b.tolist() == [False, False]
    # A supplied opposite-label neighbour makes both boundary_true.
    b2 = boundary_true_from_grid([0, 1], [0, 0], [True, False])
    assert b2.tolist() == [True, True]
