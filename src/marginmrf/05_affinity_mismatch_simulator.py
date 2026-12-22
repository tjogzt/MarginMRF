# Purpose: Affinity mismatch simulator (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP015 affinity-mismatch simulator.

Reuses the EXP014/EXP009 continuous geometry + marker-score framework.  The
malignant region is split into a core domain and an edge domain (top fraction
of tumour spots by signed distance).  Non-marker genes carry a fixed
four-domain expression code so the core/edge/stroma domain structure remains
detectable independently of the marker score.  Edge-domain marker expression
is attenuated by a scalar chosen (bisection) so that the mean core-edge score
gap increases by delta * SD(observed baseline score).
"""
from __future__ import annotations

import numpy as np

from marginmrf import (TUMOR_IDX, STROMAL_IDX, simulate_exp009, dataset_index, get_constant)  # Loaded earlier by the package shim.

DOMAIN_CODE_SEED = get_constant('simulation', 'domain_code_seed')  # Random seed.
DOMAIN_NOISE_SEED_BASE = get_constant('simulation', 'domain_noise_seed_base')  # Random seed base.
QUALITY_NOISE_SEED_BASE = get_constant('simulation', 'quality_noise_seed_base')  # Random seed base.
DOMAIN_AMPLITUDE = get_constant('simulation', 'domain_amplitude')
DOMAIN_NOISE_SD = get_constant('simulation', 'domain_noise_sd')
NONMARKER_IDX = np.asarray([j for j in range(60) if j not in set(TUMOR_IDX) | set(STROMAL_IDX)])


def edge_split(d, coords, edge_fraction):
    """Deterministic core/edge split: edge = top fraction of tumour by d."""
    y = d < 0.0
    tum = np.flatnonzero(y)
    n_edge = int(round(float(edge_fraction) * len(tum)))
    order = tum[np.argsort(-d[tum], kind="stable")]
    edge = np.zeros(len(d), dtype=bool)
    edge[order[:n_edge]] = True
    core = y & ~edge
    # four domains: 0 core, 1 edge, 2 stroma x>=0, 3 stroma x<0
    dom = np.where(core, 0, np.where(edge, 1, np.where(coords[:, 0] >= 0.0, 2, 3))).astype(int)
    return y, edge, core, dom, n_edge


def _marker_signal(X):
    Xs = (X - X.mean(0)) / (X.std(0) + 1e-8)
    sig = Xs[:, TUMOR_IDX].mean(1) - Xs[:, STROMAL_IDX].mean(1)
    return Xs, sig


def _standardize(v):
    return (v - v.mean()) / (v.std() + 1e-8)


def generate_mismatch(geometry, delta, edge_fraction, seed, tau_um=150.0,
                      quality_lambda=1.2):
    """Generate one mismatch dataset and its calibrated score."""
    idx = dataset_index(geometry, int(tau_um), int(seed))
    b = simulate_exp009(geometry, tau_um, seed, spacing_um=100.0, extent_um=1500.0,
                        n_genes=60, noise=0.35, domain_mode="current",
                        expression_mode="continuous", score_mode="marker",
                        quality_lambda=float(quality_lambda), annotation_mode="exact")
    X0 = np.asarray(b["X_obs"], dtype=float).copy()
    coords = np.asarray(b["coords"], dtype=float)
    d = np.asarray(b["d"], dtype=float)
    y, edge, core, dom, n_edge = edge_split(d, coords, edge_fraction)

    # Fixed domain expression code + seed-specific noise on non-marker genes.
    # Fixed random seed for deterministic reproduction.
    rc = np.random.default_rng(DOMAIN_CODE_SEED)
    code = rc.normal(size=(4, len(NONMARKER_IDX)))
    rn = np.random.default_rng(DOMAIN_NOISE_SEED_BASE + idx)
    Xdom_noise = rn.normal(scale=DOMAIN_NOISE_SD, size=(len(d), len(NONMARKER_IDX)))
    X = X0.copy()
    X[:, NONMARKER_IDX] = DOMAIN_AMPLITUDE * code[dom] + Xdom_noise

    Xs, sig = _marker_signal(X)
    # Fixed random seed for deterministic reproduction.
    eps = np.random.default_rng(QUALITY_NOISE_SEED_BASE + idx).normal(size=len(d))
    s0 = _standardize(sig) + quality_lambda * eps
    sd0 = float(s0.std())
    base_gap = float(s0[core].mean() - s0[edge].mean())
    target_shift = float(delta) * sd0
    target_gap = base_gap + target_shift

    ii = np.flatnonzero(edge)
    tids = np.asarray(TUMOR_IDX)

    def score_for_c(c):
        Xs2 = Xs.copy()
        Xs2[ii[:, None], tids[None, :]] -= c
        Xm = Xs2 * X.std(0) + X.mean(0)
        Xsm = (Xm - Xm.mean(0)) / (Xm.std(0) + 1e-8)
        sig2 = Xsm[:, TUMOR_IDX].mean(1) - Xsm[:, STROMAL_IDX].mean(1)
        z2 = _standardize(sig2)
        sc = z2 + quality_lambda * eps
        gap = float(sc[core].mean() - sc[edge].mean())
        return sc, gap, Xm

    sc0, gap0, Xm0 = score_for_c(0.0)
    if abs(gap0 - base_gap) > 1e-6:
        base_gap = gap0
        target_gap = base_gap + target_shift
    if float(delta) == 0.0:
        c = 0.0; sc = sc0; gap = gap0; Xm = Xm0
    else:
        lo, hi = 0.0, 1.0
        # grow hi until gap reaches target
        for _ in range(30):
            _, gh, _ = score_for_c(hi)
            if gh >= target_gap:
                break
            hi *= 2.0
        else:
            raise RuntimeError("could not bracket attenuation c for " + str((geometry, delta, edge_fraction, seed)))
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            _, gm, _ = score_for_c(mid)
            if gm < target_gap:
                lo = mid
            else:
                hi = mid
        c = 0.5 * (lo + hi)
        sc, gap, Xm = score_for_c(c)

    out = dict(X=Xm, score=sc, coords=coords, d=d, y=y, edge=edge, core=core, dom=dom,
               n_edge=int(n_edge), n_core=int(core.sum()),
               edge_fraction_actual=float(n_edge / max(int(y.sum()), 1)),
               delta=float(delta), edge_fraction=float(edge_fraction), seed=int(seed),
               geometry=geometry, tau_um=float(tau_um), quality_lambda=float(quality_lambda),
               c_attenuation=float(c), score_sd0=sd0,
               score_gap0=float(gap0), score_gap=float(gap),
               score_shift_achieved=float(gap - gap0), target_shift=target_shift,
               score_mean_edge=float(sc[edge].mean()), score_mean_core=float(sc[core].mean()),
               score_mean_stroma=float(sc[~y].mean()))
    # allow attribute-style placeholder above to have been harmless
    return out
