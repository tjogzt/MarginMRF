# Purpose: Boundary score constructions (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Score construction helpers for MarginMRF (EXP003).

The functions here are designed to use expression X and coordinates only.
They do not use ground-truth m_true, signed distance, or W. The fixed marker
panel is declared a priori by the simulator construction, not selected per
dataset here.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import kurtosis, skew

from marginmrf import build_knn_graph, neighbour_mean, get_constant  # Loaded first by the package shim.


def encoder_embedding(X, coords):
    """Replicate the H embedding path in MarginMRF.fit_predict exactly.

    Standardise X per gene, take the SVD top 6 components scaled by singular
    values, standardise columns, then apply two k=6 neighbour-mean smoothing
    rounds.
    """
    X = np.asarray(X, dtype=float)
    coords = np.asarray(coords, dtype=float)
    n = len(coords)
    cfg = get_constant
    # Fixed encoder matches MarginMRF.fit_predict and reads frozen constants from config.
    eps = cfg('marginmrf_model', 'epsilon')
    comps = cfg('marginmrf_model', 'encoder_components')
    smooth = cfg('marginmrf_model', 'smoothing_weight')
    i, j, _ = build_knn_graph(coords)
    Xs = (X - X.mean(0)) / (X.std(0) + eps)
    # Fixed SVD encoder: no trainable parameters.
    U, S, _ = np.linalg.svd(Xs, full_matrices=False)
    H = U[:, :comps] * S[:comps]
    H = H / (H.std(0) + eps)
    for _ in range(cfg('marginmrf_model', 'smoothing_passes')):
        H = smooth * H + (1 - smooth) * neighbour_mean(H, i, j, n)
    return H


def marker_score(X, tumor_idx, stromal_idx):
    """Per-gene z-score, then mean tumor marker minus mean stromal marker."""
    X = np.asarray(X, dtype=float)
    # Per-gene z-scores before comparing tumour and stromal marker panels.
    Xz = (X - X.mean(0)) / (X.std(0) + get_constant('marginmrf_model', 'epsilon'))
    tumor_idx = np.asarray(tumor_idx, dtype=int)
    stromal_idx = np.asarray(stromal_idx, dtype=int)
    return Xz[:, tumor_idx].mean(axis=1) - Xz[:, stromal_idx].mean(axis=1)


def _morans_i(z, i, j):
    """Moran's I for a k=6 neighbour graph, row-standardised (weights 1/k)."""
    denom = float(np.dot(z, z))
    if denom <= 0.0:
        return float("nan")
    n = len(z)
    return float((n / len(i)) * np.dot(z[i], z[j]) / denom)


def select_pc_score(X, coords):
    """Choose an embedding component by Moran's I x bimodality coefficient.

    For each of the six standardised embedding components:
      Moran's I = (n / sum_ij w_ij) * sum_ij w_ij z_i z_j / sum_i z_i^2
      BC = (skewness**2 + 1) / Pearson kurtosis
      criterion = Moran's I * BC
    Returns (standardised chosen component, 0-based chosen index, diagnostics).
    Only X and coords are used.
    """
    X = np.asarray(X, dtype=float)
    coords = np.asarray(coords, dtype=float)
    H = encoder_embedding(X, coords)
    i, j, _ = build_knn_graph(coords)
    zs = []
    moran = []
    bc = []
    criterion = []
    for k in range(H.shape[1]):
        comp = H[:, k]
        sd = float(comp.std())
        z = (comp - comp.mean()) / (sd + get_constant('marginmrf_model', 'epsilon'))
        zs.append(z)
        # Selection criterion: spatial autocorrelation x bimodality coefficient.
        mi = _morans_i(z, i, j)
        sk = float(skew(z))
        ku = float(kurtosis(z, fisher=False))
        b = float((sk * sk + 1.0) / ku) if ku != 0.0 else float("nan")
        moran.append(mi)
        bc.append(b)
        criterion.append(mi * b)
    criterion_arr = np.asarray(criterion, dtype=float)
    if not np.isfinite(criterion_arr).any():
        raise ValueError("no finite PC selection criterion")
    chosen = int(np.nanargmax(criterion_arr))
    diagnostics = {
        "pc_index": list(range(H.shape[1])),
        "moran_i": moran,
        "bimodality_coefficient": bc,
        "criterion": criterion,
    }
    return zs[chosen].copy(), chosen, diagnostics
