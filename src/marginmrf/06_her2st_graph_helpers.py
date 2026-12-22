# Purpose: Her2st graph helpers (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Small HER2ST evaluation helpers shared by the EXP006 audit and runner."""
from __future__ import annotations

import numpy as np


def boundary_true_from_grid(grid_x, grid_y, is_positive):
    """Boundary label on a 4-neighbour array grid using ONLY the supplied spots.

    Every supplied spot is a node. A node is boundary_true iff at least one
    of its 4 orthogonal grid neighbours is also supplied and has the opposite
    label. Unsupplied (e.g. unlabelled / not evaluated) neighbours never
    contribute. Duplicate supplied coordinates are an error.
    """
    gx = np.asarray(grid_x, dtype=int)
    gy = np.asarray(grid_y, dtype=int)
    pos = np.asarray(is_positive, dtype=bool)
    if not (gx.shape == gy.shape == pos.shape):
        raise ValueError("grid_x, grid_y and is_positive must have the same shape")
    lookup = {}
    for i, (x, y) in enumerate(zip(gx, gy)):
        key = (int(x), int(y))
        if key in lookup:
            raise ValueError(f"duplicate grid coordinate: {key}")
        lookup[key] = i
    out = np.zeros(len(gx), dtype=bool)
    for i, (x, y) in enumerate(zip(gx, gy)):
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = lookup.get((int(x) + dx, int(y) + dy))
            if j is not None and pos[j] != pos[i]:
                out[i] = True
                break
    return out
