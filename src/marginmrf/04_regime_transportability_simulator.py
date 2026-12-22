# Purpose: Regime transportability simulator (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP009 simulation transportability simulator.

New module; legacy simulate_margin() is not modified. All regimes use fixed
loadings (seed 20261219) and the same fixed W so that panel indices are
predeclared and regime comparisons are paired by geometry/tau/seed.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter, label as nd_label
from sklearn.metrics import normalized_mutual_info_score

from marginmrf import _signed_distance, get_constant  # Loaded first by the package shim.

GEOMETRIES = tuple(get_constant('simulation', 'geometries'))
TAUS = tuple(get_constant('simulation', 'taus'))
FIXED_LOADINGS_SEED = get_constant('simulation', 'fixed_loadings_seed')  # Random seed.
FIXED_LOADINGS_NOISE = get_constant('simulation', 'noise_sd')
TUMOR_IDX = list(get_constant('simulation', 'tumor_idx'))
STROMAL_IDX = list(get_constant('simulation', 'stromal_idx'))


def dataset_index(geometry, tau_um, seed):
    gi = GEOMETRIES.index(geometry)
    ti = TAUS.index(int(tau_um))
    return gi * 40 + ti * 10 + int(seed)


def _domain(mode, d, coords, idx):
    if mode == "current":
        return np.where(d < -200.0, 0, np.where(np.abs(d) <= 200.0, 1,
                           np.where(coords[:, 0] > 0.0, 2, 3))).astype(int)
    if mode == "tumour_stroma":
        return np.where(d < -200.0, 0, np.where(d < 0.0, 1,
                           np.where(d <= 200.0, 2, 3))).astype(int)
    if mode == "independent_voronoi":
        # Fixed random seed for deterministic reproduction.
        rng = np.random.default_rng(3_000_000 + idx)
        for _ in range(100):
            centers = rng.uniform(-1200.0, 1200.0, size=(4, 2))
            dd = ((coords[:, None, :] - centers[None, :, :]) ** 2).sum(axis=2)
            dom = dd.argmin(axis=1)
            if len(np.unique(dom)) == 4:
                return dom.astype(int)
        raise RuntimeError("could not draw four non-empty Voronoi domains")
    raise ValueError("unknown domain mode: " + mode)


def _latent_features(d, m_true, domain, n_genes, seed):
    n = len(d); P = 12
    Z = np.zeros((n, P))
    Z[:, 0] = (m_true + 1.0) / 2.0
    Z[:, 1] = (1.0 - m_true) / 2.0
    return Z


def _build_continuous(geometry, tau_um, seed, spacing_um, extent_um, n_genes,
                      noise, domain_mode):
    idx = dataset_index(geometry, tau_um, seed)
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(seed)
    axis = np.arange(-extent_um, extent_um + 1, spacing_um)
    xx, yy = np.meshgrid(axis, axis)
    coords = np.column_stack([xx.ravel(), yy.ravel()]).astype(float)
    d = _signed_distance(coords[:, 0], coords[:, 1], geometry)
    # True malignant field with signed distance d (negative inside tumour).
    m_true = -np.tanh(d / max(float(tau_um), 1.0))
    domain = _domain(domain_mode, d, coords, idx)
    n = len(coords); P = 12
    Z = np.zeros((n, P))
    Z[:, 0] = (m_true + 1.0) / 2.0
    Z[:, 1] = (1.0 - m_true) / 2.0
    Z[:, 2] = np.exp(-d**2 / (2.0 * (float(tau_um) + 100.0) ** 2))
    Z[:, 3] = np.where(d > -100.0, np.exp(-np.maximum(d, 0.0) / 400.0), 0.05)
    Z[:, 4] = 0.8 * Z[:, 2]
    for k in range(4):
        Z[domain == k, 5 + k] += 1.0
    side = len(axis)
    for p in range(9, P):
        field = rng.normal(size=(side, side))
        for _ in range(3):
            field = 0.5 * field + 0.125 * (np.roll(field, 1, 0) + np.roll(field, -1, 0)
                                           + np.roll(field, 1, 1) + np.roll(field, -1, 1))
        Z[:, p] = field.ravel()
    # Fixed random seed for deterministic reproduction.
    W = np.random.default_rng(FIXED_LOADINGS_SEED).normal(scale=0.7, size=(P, n_genes))
    W[:5] *= 1.6
    X = Z @ W + rng.normal(scale=noise, size=(n, n_genes))
    Xg = X.reshape(side, side, n_genes)
    neigh = 0.25 * (np.roll(Xg, 1, 0) + np.roll(Xg, -1, 0)
                    + np.roll(Xg, 1, 1) + np.roll(Xg, -1, 1))
    X = (0.7 * Xg + 0.3 * neigh).reshape(n, n_genes)
    malignant_score = m_true + rng.normal(scale=0.15, size=n)
    return {"coords": coords, "d": d, "m_true": m_true, "domain": domain,
            "Z": Z, "W": W, "X_cont": X, "malignant_score": malignant_score,
            "idx": idx, "axis": axis}


def _expression_realism(X_cont, idx):
    # Fixed random seed for deterministic reproduction.
    rng_c = np.random.default_rng(5_000_000 + idx)
    n, G = X_cont.shape
    logits = X_cont - X_cont.max(axis=1, keepdims=True)
    p = np.exp(logits); p = p / p.sum(axis=1, keepdims=True)
    L = np.exp(rng_c.normal(np.log(10000.0), 0.5, size=n))
    L = np.clip(L, 1000.0, 50000.0)
    mu = L[:, None] * p
    phi = 0.20
    n_nb = 1.0 / phi
    prob = 1.0 / (1.0 + phi * mu)
    counts = rng_c.negative_binomial(n_nb, prob)
    totals = counts.sum(axis=1)
    if (totals <= 0).any():
        raise AssertionError("zero count library in expression realism")
    norm = np.log1p(counts / totals[:, None] * 10000.0)
    return norm, counts


def _labels_from_geometry(d, coords, spacing_um, extent_um, mode, idx):
    exact = d < 0.0
    if mode == "exact":
        return exact.copy(), {"label_agreement": 1.0}
    # grid index map (same axis convention as simulate_margin)
    axis = np.arange(-extent_um, extent_um + 1, spacing_um)
    side = len(axis)
    gx = np.rint((coords[:, 0] + extent_um) / spacing_um).astype(int)
    gy = np.rint((coords[:, 1] + extent_um) / spacing_um).astype(int)
    if mode == "smooth":
        # Fixed random seed for deterministic reproduction.
        rng = np.random.default_rng(2_000_000 + idx)
        white = rng.normal(size=(side, side))
        sm = gaussian_filter(white, sigma=200.0 / float(spacing_um), mode="reflect")
        sm = (sm - sm.mean()) / (sm.std() + 1e-12)
        d_ann = d + 100.0 * sm[gx, gy]
        lab = d_ann < 0.0
        return lab, {"label_agreement": float((lab == exact).mean())}
    if mode == "majority_minregion":
        grid = np.zeros((side, side), dtype=bool)
        grid[gx, gy] = exact
        # two passes of 3x3 majority, edge-padded (9 votes -> no ties)
        for _ in range(2):
            pad = np.pad(grid.astype(int), 1, mode="edge")
            s = sum(pad[1 + dy:1 + dy + side, 1 + dx:1 + dx + side]
                    for dy in (-1, 0, 1) for dx in (-1, 0, 1))
            grid = s >= 5
        # remove 4-connected components smaller than 20 spots by flipping to opposite
        for _ in range(8):
            changed = False
            for val in (0, 1):
                lab, nobj = nd_label(grid == bool(val))
                for comp in range(1, nobj + 1):
                    m = lab == comp
                    if m.sum() < 20:
                        grid[m] = bool(1 - val)
                        changed = True
            if not changed:
                break
        lab = grid[gx, gy]
        return lab, {"label_agreement": float((lab == exact).mean())}
    raise ValueError("unknown annotation mode: " + mode)


def simulate_exp009(geometry, tau_um, seed, spacing_um=100.0, extent_um=1500.0,
                    n_genes=60, noise=0.35, domain_mode="current",
                    expression_mode="continuous", score_mode="oracle",
                    quality_lambda=0.0, annotation_mode="exact"):
    """Generate one EXP009 dataset and input score for the chosen regime."""
    b = _build_continuous(geometry, tau_um, seed, spacing_um, extent_um,
                          n_genes, noise, domain_mode)
    idx = b["idx"]; W = b["W"]; Z = b["Z"]; X = b["X_cont"]
    if expression_mode == "realism":
        # Fixed random seed for deterministic reproduction.
        overlapping = np.random.default_rng(4_000_000 + idx).normal(size=n_genes)
        W_eff = W + 0.35 * np.ones((12, 1)) * overlapping[None, :]
        rng = np.random.default_rng(seed)
        # Re-draw exactly as in _build_continuous, but with overlapping W_eff.
        # Use Z and same noise/smoothing; reuse X by replacing W@Z part.
        # To ensure same draw sequence, rebuild the noise from a fresh seed stream
        # as in _build_continuous: fields (9..11) consumed before X noise.
        for _p in range(9, 12):
            _ = rng.normal(size=(len(np.unique(b['coords'][:,0])), len(np.unique(b['coords'][:,1]))))
            # three smoothing passes do not consume RNG; consume exactly one draw per p.
        Xn = rng.normal(scale=noise, size=(len(b['coords']), n_genes))
        Xa = Z @ W_eff + Xn
        side = len(np.unique(b['coords'][:,0]))
        Xg = Xa.reshape(side, side, n_genes)
        neigh = 0.25 * (np.roll(Xg, 1, 0) + np.roll(Xg, -1, 0)
                        + np.roll(Xg, 1, 1) + np.roll(Xg, -1, 1))
        Xa = (0.7 * Xg + 0.3 * neigh).reshape(-1, n_genes)
        X_for_score, counts = _expression_realism(Xa, idx)
        b['X_cont'] = Xa; b['counts'] = counts; b['X_obs'] = X_for_score
    elif expression_mode == "continuous":
        X_for_score = X; b['counts'] = None; b['X_obs'] = X
    else:
        raise ValueError("unknown expression mode: " + expression_mode)

    if score_mode == "oracle":
        score = b['malignant_score'].copy()
    elif score_mode == "marker":
        # marker_score computed on the chosen expression layer, fixed panel only
        from marginmrf import marker_score  # Package-level shim export.
        Xs = (X_for_score - X_for_score.mean(0)) / (X_for_score.std(0) + 1e-8)
        tumor = np.asarray(TUMOR_IDX); stromal = np.asarray(STROMAL_IDX)
        score = Xs[:, tumor].mean(axis=1) - Xs[:, stromal].mean(axis=1)
        if quality_lambda > 0.0:
            # Fixed random seed for deterministic reproduction.
            eps = np.random.default_rng(1_000_000 + idx).normal(size=len(score))
            z = (score - score.mean()) / (score.std() + 1e-8)
            score = z + float(quality_lambda) * eps
        else:
            score = (score - score.mean()) / (score.std() + 1e-8)
    else:
        raise ValueError("unknown score mode: " + score_mode)

    eval_lab, info = _labels_from_geometry(b['d'], b['coords'], spacing_um,
                                           extent_um, annotation_mode, idx)
    b.update({"eval_labels": eval_lab, "label_agreement": info["label_agreement"],
              "score": np.asarray(score, dtype=float), "spacing_um": float(spacing_um),
              "extent_um": float(extent_um), "n_genes": int(n_genes),
              "noise": float(noise), "domain_mode": domain_mode,
              "expression_mode": expression_mode, "score_mode": score_mode,
              "quality_lambda": float(quality_lambda), "annotation_mode": annotation_mode})
    return b


def domain_inside_diagnostics(domain, inside):
    from sklearn.metrics import normalized_mutual_info_score
    nmi = float(normalized_mutual_info_score(domain.astype(int), inside.astype(int)))
    frac = []
    for k in range(4):
        m = domain == k
        frac.append(float(inside[m].mean()) if m.any() else float("nan"))
    return nmi, frac
