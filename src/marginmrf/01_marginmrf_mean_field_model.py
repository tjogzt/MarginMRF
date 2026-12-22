# Purpose: Anisotropic mean-field Markov random field for spatial tumour-margin
#          domain posteriors, edge boundary scores and apparent width estimators.
# Author: MarginMRF project team
# Created: 2026-12-19
# Inputs: X (spots x genes expression matrix), coords (spots x 2 microns array),
#         malignant_score (optional 1D score vector), MarginMRF dataclass fields
#         (frozen defaults read from configs/scientific_constants_v01.json).
# Outputs: fit_predict() -> dict with q, q_init, domain, boundary_prob,
#          edge_boundary, m_field, m0, affinity, gate and apparent tau estimates.
'''Frozen anisotropic mean-field MRF model with fixed SVD encoder.'''
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from marginmrf import get_constant


def build_knn_graph(coords, k=None):
    '''Build directed k-nearest-neighbour edges; returns (source, target, distance).'''
    k = get_constant('marginmrf_model', 'n_neighbours') if k is None else k
    tree = cKDTree(coords)
    dist, idx = tree.query(coords, k=k + 1)  # First column is the spot itself.
    i = np.repeat(np.arange(len(coords)), k)
    return i, idx[:, 1:].ravel(), dist[:, 1:].ravel()


def neighbour_mean(values, i, j, n):
    '''Average directed-edge values at each source spot.'''
    out = np.zeros((n,) + values.shape[1:])
    np.add.at(out, i, values[j])
    deg = np.bincount(i, minlength=n).astype(float)
    return out / np.maximum(deg, 1)[:, None]


def estimate_gradient(coords, values, i, j):
    '''Least-squares gradient of a scalar field from directed neighbour differences.'''
    n = len(coords); grad = np.zeros((n, 2))
    dx = coords[j, 0] - coords[i, 0]
    dy = coords[j, 1] - coords[i, 1]
    dv = values[j] - values[i]
    a11 = np.zeros(n); a12 = np.zeros(n); a22 = np.zeros(n)
    b1 = np.zeros(n); b2 = np.zeros(n)
    # Accumulate normal-equation entries for the local 2D linear fit.
    np.add.at(a11, i, dx * dx)
    np.add.at(a12, i, dx * dy)
    np.add.at(a22, i, dy * dy)
    np.add.at(b1, i, dx * dv)
    np.add.at(b2, i, dy * dv)
    det = a11 * a22 - a12 * a12
    trace = a11 + a22
    singular = (~np.isfinite(det) | (trace <= 0)
                | (np.abs(det) <= 1e-12 * trace * trace))
    good = ~singular
    grad[good, 0] = (a22[good] * b1[good] - a12[good] * b2[good]) / det[good]
    grad[good, 1] = (a11[good] * b2[good] - a12[good] * b1[good]) / det[good]
    # Fallback to a direct least-squares solve when the 2x2 system is singular.
    for a in np.flatnonzero(singular):
        nb = j[i == a]
        A = coords[nb] - coords[a]; b = values[nb] - values[a]
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
        grad[a] = sol
    return grad


@dataclass
class MarginMRF:
    '''Frozen two-stage mean-field model; None fields resolve from config.'''
    n_domains: int = None
    beta0: float = None
    kappa: float = None
    lambda_couple: float = None
    anisotropic: bool = True
    n_iter: int = None
    seed: int = 0

    def __post_init__(self):
        '''Resolve frozen scientific defaults from the versioned configuration.'''
        cfg = get_constant
        if self.n_domains is None: self.n_domains = cfg('marginmrf_model', 'n_domains')
        if self.beta0 is None: self.beta0 = cfg('marginmrf_model', 'beta0')
        if self.kappa is None: self.kappa = cfg('marginmrf_model', 'kappa')
        if self.lambda_couple is None: self.lambda_couple = cfg('marginmrf_model', 'lambda_couple')
        if self.n_iter is None: self.n_iter = cfg('marginmrf_model', 'max_iterations')

    def fit_predict(self, X, coords, malignant_score=None):
        '''Fit the fixed encoder and mean-field posterior, then derive edge scores.'''
        cfg = get_constant
        n = len(coords)
        i, j, dist = build_knn_graph(coords)
        eps = cfg('marginmrf_model', 'epsilon')
        # Fixed encoder: standardise gene columns, SVD, keep first C components.
        Xs = (X - X.mean(0)) / (X.std(0) + eps)
        # Fixed SVD encoder: no trainable parameters.
        U, S, _ = np.linalg.svd(Xs, full_matrices=False)
        comps = cfg('marginmrf_model', 'encoder_components')
        H = U[:, :comps] * S[:comps]
        H = H / (H.std(0) + eps)
        smooth = cfg('marginmrf_model', 'smoothing_weight')
        for _ in range(cfg('marginmrf_model', 'smoothing_passes')):
            H = smooth * H + (1 - smooth) * neighbour_mean(H, i, j, n)
        # Score input: noisy true field in simulation, marker score in cohorts.
        score = H[:, 0] if malignant_score is None else np.asarray(malignant_score, float)
        # Robust 2nd/98th percentile scaling to [-1, 1].
        lo, hi = np.percentile(score, [cfg('marginmrf_model', 'percentile_low'),
                                       cfg('marginmrf_model', 'percentile_high')])
        m0 = np.clip(cfg('marginmrf_model', 'field_scale') * (score - lo) / max(hi - lo, eps) - 1, -1, 1)
        # K-means on the fixed embedding supplies domain affinity anchors.
        # Deterministic K-means initialisation at fixed domain count.
        km = KMeans(n_clusters=self.n_domains, n_init=cfg('marginmrf_model', 'kmeans_n_init'),
                    random_state=self.seed).fit(H)
        proto = km.cluster_centers_
        D = ((H[:, None, :] - proto[None, :, :]) ** 2).sum(-1)
        D = cfg('marginmrf_model', 'distance_scale') * D / (np.median(D) + eps)
        affinity = np.array([m0[km.labels_ == k].mean() if np.any(km.labels_ == k)
                             else 0.0 for k in range(self.n_domains)])
        if self.anisotropic:
            # Gate downweights edges across strong expression/marker transitions.
            fd = np.linalg.norm(H[i] - H[j], axis=1)
            md = np.abs(m0[i] - m0[j])
            gate = 1 / (1 + np.exp(-(cfg('marginmrf_model', 'gate_expression_coef')
                                      * (fd - np.median(fd)) / (np.std(fd) + eps)
                                      + cfg('marginmrf_model', 'gate_marker_coef') * md
                                      - cfg('marginmrf_model', 'gate_offset'))))
            grad = estimate_gradient(coords, m0, i, j)
            edge_vec = coords[j] - coords[i]
            edge_vec = edge_vec / (np.linalg.norm(edge_vec, axis=1, keepdims=True) + eps)
            normal = grad[i] / (np.linalg.norm(grad[i], axis=1, keepdims=True) + eps)
            cosang = np.abs(np.sum(edge_vec * normal, axis=1))
            w = (1 - gate) * np.exp(-self.kappa * cosang)
            beta = self.beta0 * w / (np.mean(w) + eps)
        else:
            beta = np.full(len(i), self.beta0); gate = np.zeros(len(i))
        # Mean-field iteration with the frozen convergence criterion.
        logq = -D - self.lambda_couple * (m0[:, None] - affinity[None, :]) ** 2
        # Numerically stable softmax of the mean-field log posterior.
        q = np.exp(logq - logq.max(1, keepdims=True)); q /= q.sum(1, keepdims=True)
        q_init = q.copy()
        for _ in range(self.n_iter):
            # Aggregate anisotropic neighbour messages for each spot.
            msg = np.zeros_like(q); np.add.at(msg, i, beta[:, None] * q[j])
            logq = -D - self.lambda_couple * (m0[:, None] - affinity[None, :]) ** 2 + msg
            # Numerically stable softmax of the mean-field log posterior.
            q_new = np.exp(logq - logq.max(1, keepdims=True))
            q_new /= q_new.sum(1, keepdims=True)
            if np.max(np.abs(q_new - q)) < cfg('marginmrf_model', 'convergence_tol'):
                q = q_new; break
            q = q_new
        # D (edge disagreement) and C (D x marker-field difference) constructions.
        edge_boundary = 1 - np.sum(q[i] * q[j], axis=1)
        wm = cfg('marginmrf_model', 'm_field_marker_weight')
        wp = cfg('marginmrf_model', 'm_field_posterior_weight')
        m_field = wm * m0 + wp * (q @ affinity)
        edge_margin = edge_boundary * np.clip(
            np.abs(m_field[i] - m_field[j]) / cfg('marginmrf_model', 'edge_margin_clip'), 0, 1)
        node_boundary = np.zeros(n); np.add.at(node_boundary, i, edge_margin)
        node_boundary /= np.maximum(np.bincount(i, minlength=n), 1)
        # Apparent width estimators (no physical boundary-width ground truth).
        grad_m = estimate_gradient(coords, m_field, i, j)
        gmag = np.linalg.norm(grad_m, axis=1)
        band = np.abs(m_field) < cfg('marginmrf_model', 'band_threshold')
        min_band = cfg('marginmrf_model', 'min_band_spots')
        tau_est = float(1.0 / np.median(gmag[band])) if band.sum() >= min_band else float('nan')
        n_band = int(band.sum())
        median_gmag_band = (float(np.median(gmag[band])) if n_band > 0 else float('nan'))
        amplitude_est = float((np.percentile(m_field, cfg('marginmrf_model', 'percentile_high'))
                               - np.percentile(m_field, cfg('marginmrf_model', 'percentile_low'))) / 2.0)
        tau_est_corrected_um = (amplitude_est / median_gmag_band if n_band >= min_band else float('nan'))
        tau_status = 'ok' if n_band >= min_band else 'insufficient_band'
        return {'q': q, 'q_init': q_init, 'domain': q.argmax(1), 'boundary_prob': node_boundary,
                'edge_boundary': edge_boundary, 'm_field': m_field, 'm0': m0,
                'tau_est_um': tau_est, 'affinity': affinity, 'gate': gate,
                'n_band': n_band, 'median_gmag_band': median_gmag_band,
                'amplitude_est': amplitude_est,
                'tau_est_corrected_um': tau_est_corrected_um,
                'tau_status': tau_status}
