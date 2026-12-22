# Purpose: Tau estimators (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tau estimators: estimated signed distance and profile fitting for EXP004."""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from marginmrf import get_constant


def estimate_signed_distance(coords, m_field, spacing_um):
    """Estimate signed distance from m_field by nearest opposite-sign spot.

    Sign convention: negative inside tumor (m_field > 0), positive outside.
    s = sign * max(distance_to_nearest_opposite_sign_node - spacing/2, 0);
    nodes with m_field exactly 0 get s=0. Returns (s, status), where
    (None, "single_sign_field") is returned when only one sign exists.
    """
    coords = np.asarray(coords, dtype=float)
    m = np.asarray(m_field, dtype=float)
    if coords.shape[0] != m.shape[0]:
        raise ValueError("coords and m_field must have the same length")
    pos = m > 0
    neg = m < 0
    if (not pos.any()) or (not neg.any()):
        return None, "single_sign_field"
    half = float(spacing_um) / 2.0
    s = np.zeros(len(m), dtype=float)
    tree_pos = cKDTree(coords[pos])
    tree_neg = cKDTree(coords[neg])
    d_to_pos, _ = tree_pos.query(coords[neg])
    d_to_neg, _ = tree_neg.query(coords[pos])
    s[neg] = np.maximum(d_to_pos - half, 0.0)
    s[pos] = -np.maximum(d_to_neg - half, 0.0)
    return s, "ok"


def _nan_profile(status, n_used):
    return {"tau": float("nan"), "a": float("nan"), "b": float("nan"),
            "rmse": float("nan"), "n_used": int(n_used),
            "tau_se": float("nan"), "status": status}


def fit_tau_profile(s, values, s_max_um=None):
    """Fit values = b - a*tanh(s/tau) on nodes with abs(s) <= s_max_um.

    Bounds: a in [0.05, 2], b in [-0.5, 0.5], tau in [5, 1000].
    Returns a dict with tau, a, b, rmse, n_used, tau_se, status.
    tau_se is from the Jacobian covariance approximation (NaN if unavailable).
    Fewer than 30 usable nodes or optimiser failure gives NaN tau and an
    explicit status; this function never uses m_true or true signed distance.
    """
    vals = np.asarray(values, dtype=float)
    if s is None:
        return _nan_profile("no_signed_distance", 0)
    sarr = np.asarray(s, dtype=float)
    if sarr.shape != vals.shape:
        raise ValueError("s and values must have the same shape")
    cfg = get_constant('tau_profile', None)
    s_max_um = cfg['s_max_um'] if s_max_um is None else s_max_um
    mask = (np.isfinite(sarr) & np.isfinite(vals)
            & (np.abs(sarr) <= float(s_max_um)))
    n_used = int(mask.sum())
    if n_used < cfg['min_nodes']:
        return _nan_profile("insufficient_nodes", n_used)
    su = sarr[mask]
    yu = vals[mask]
    a0 = float(np.clip((np.percentile(yu, cfg['percentile_high']) - np.percentile(yu, cfg['percentile_low'])) / 2.0,
                       *cfg['a_bounds']))
    b0 = float(np.clip(np.median(yu), *cfg['b_bounds']))
    try:
        # Fit m(s) = b - a*tanh(s/tau) within frozen parameter bounds.
        # Profile fit of m(s) = b - a*tanh(s/tau) with frozen bounds.
        res = least_squares(
            lambda p: p[1] - p[0] * np.tanh(su / p[2]) - yu,
            x0=np.array([a0, b0, cfg['initial_tau_um']]),
            bounds=([cfg['a_bounds'][0], cfg['b_bounds'][0], cfg['tau_bounds'][0]],
                    [cfg['a_bounds'][1], cfg['b_bounds'][1], cfg['tau_bounds'][1]]),
            method="trf",
        )
    except Exception as exc:
        return _nan_profile(f"optimiser_failure:{type(exc).__name__}", n_used)
    if not res.success:
        return _nan_profile("optimiser_failure:not_converged", n_used)
    a, b, tau = (float(x) for x in res.x)
    rmse = float(np.sqrt(np.mean(res.fun ** 2)))
    tau_se = float("nan")
    try:
        dof = n_used - 3
        if dof > 0:
            cov = np.linalg.inv(res.jac.T @ res.jac) * (
                np.sum(res.fun ** 2) / dof)
            var = float(cov[2, 2])
            if np.isfinite(var) and var >= 0:
                tau_se = float(np.sqrt(var))
    except Exception:
        tau_se = float("nan")
    return {"tau": tau, "a": a, "b": b, "rmse": rmse,
            "n_used": n_used, "tau_se": tau_se, "status": "ok"}
