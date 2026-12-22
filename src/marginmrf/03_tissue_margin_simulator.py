# Purpose: Tissue margin simulator (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Synthetic tumor-margin tissues with known boundary geometry and width.

Ground-truth instrument for MarginMRF: boundary location, signed distance
and width tau are known by construction. Coordinates in microns; signed
distance d is negative inside tumor, positive outside.
"""
from __future__ import annotations
import numpy as np
from marginmrf import get_constant

# Frozen enums and seeds read from the versioned configuration.
GEOMETRIES = tuple(get_constant('simulation', 'geometries'))
FIXED_LOADINGS_SEED = get_constant('simulation', 'fixed_loadings_seed')  # Random seed.
FIXED_MARKER_PANEL_SIZE = get_constant('simulation', 'fixed_marker_panel_size')

def _signed_distance(x, y, geometry):
    r = np.sqrt(x**2 + y**2)
    g = get_constant('simulation_geometry', None)
    if geometry == "compact":
        return r - g['compact_radius_um']
    if geometry == "infiltrative":
        # Two harmonic angular modes define the infiltrative margin geometry.
        theta = np.arctan2(y, x)
        radius = (g['infiltrative_base_radius_um']
                  + g['infiltrative_amp1_um'] * np.sin(g['infiltrative_freq1'] * theta)
                  + g['infiltrative_amp2_um'] * np.sin(g['infiltrative_freq2'] * theta + g['infiltrative_phase2']))
        return r - radius
    if geometry == "multifocal":
        # Signed distance is the minimum over two focal tumour cores.
        c1 = g['multifocal_center1_um']; c2 = g['multifocal_center2_um']
        d1 = np.sqrt((x - c1[0])**2 + (y - c1[1])**2) - g['multifocal_radius1_um']
        d2 = np.sqrt((x - c2[0])**2 + (y - c2[1])**2) - g['multifocal_radius2_um']
        return np.minimum(d1, d2)
    raise ValueError(f"unknown geometry: {geometry}")

def simulate_margin(geometry="infiltrative", tau_um=75.0, spacing_um=100.0,
                    extent_um=1500.0, n_genes=60, noise=0.35, seed=0,
                    fixed_loadings=False):
    if geometry not in GEOMETRIES:
        raise ValueError(f"geometry must be one of {GEOMETRIES}")
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(seed)
    axis = np.arange(-extent_um, extent_um + 1, spacing_um)
    xx, yy = np.meshgrid(axis, axis)
    coords = np.column_stack([xx.ravel(), yy.ravel()]).astype(float)
    d = _signed_distance(coords[:,0], coords[:,1], geometry)
    g = get_constant('simulation_geometry', None)
    # True malignant field decays with signed distance across margin width tau.
    # True malignant field with signed distance d (negative inside tumour).
    m_true = -np.tanh(d / max(tau_um, g['min_denominator']))
    domain = np.where(d < g['domain_inner_threshold_um'], 0,
                      np.where(np.abs(d) <= g['domain_band_width_um'], 1,
                      np.where(coords[:,0] > 0, 2, 3)))
    n = len(coords); P = get_constant('simulation_geometry', 'latent_dim')
    # Latent factors encode tumour field, band, spatial decay and domain indicators.
    Z = np.zeros((n, P))
    Z[:,0] = (m_true + 1) / 2
    Z[:,1] = (1 - m_true) / 2
    Z[:,2] = np.exp(-d**2 / (2*(tau_um + g['latent_band_sigma_um'])**2))
    Z[:,3] = np.where(d > g['latent_band_threshold_um'], np.exp(-np.maximum(d, 0) / g['latent_decay_scale_um']), 0.05)
    Z[:,4] = 0.8 * Z[:,2]
    for k in range(4):
        Z[domain==k, 5+k] += 1.0
    side = len(axis)
    for p in range(9, P):
        field = rng.normal(size=(side, side))
        for _ in range(3):
            field = 0.5*field + 0.125*(np.roll(field,1,0)+np.roll(field,-1,0)
                                       +np.roll(field,1,1)+np.roll(field,-1,1))
        Z[:,p] = field.ravel()
    if fixed_loadings:
        # Fixed random seed for deterministic reproduction.
        W = np.random.default_rng(FIXED_LOADINGS_SEED).normal(
            scale=g['loading_scale'], size=(P, n_genes))
    else:
        W = rng.normal(scale=g['loading_scale'], size=(P, n_genes))
    W[:5] *= g['loading_first_factor_boost']
    X = Z @ W + rng.normal(scale=noise, size=(n, n_genes))
    Xg = X.reshape(side, side, n_genes)
    neigh = 0.25*(np.roll(Xg,1,0)+np.roll(Xg,-1,0)+np.roll(Xg,1,1)+np.roll(Xg,-1,1))
    # Spatial expression smoothing mixes local gene signal with four-neighbour mean.
    X = ((1 - g['expression_neighbour_weight']) * Xg + g['expression_neighbour_weight'] * neigh).reshape(n, n_genes)
    result = {"coords": coords, "X": X, "signed_distance": d, "m_true": m_true,
              "domain_true": domain, "boundary_true": np.abs(d) <= spacing_um,
              "malignant_score": m_true + rng.normal(scale=g['malignant_score_noise_sd'], size=n),
              "tau_um": float(tau_um), "geometry": geometry,
              "spacing_um": float(spacing_um)}
    if fixed_loadings:
        diff = W[0] - W[1]
        result["W"] = W
        result["tumor_marker_idx"] = np.argsort(diff)[::-1][:FIXED_MARKER_PANEL_SIZE]
        result["stromal_marker_idx"] = np.argsort(-diff)[::-1][:FIXED_MARKER_PANEL_SIZE]
    return result
