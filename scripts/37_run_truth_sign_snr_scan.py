#!/usr/bin/env python3
# Purpose: Run truth sign snr scan (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP014 / TASK014: simulation factorial scan of tau x score SNR x geometry x label variant.

Uses the EXP009 simulate_exp009 continuous simulator; fits q_aniso ONLY (no iso).
All label variants use Delaunay graphs of evaluable spots (recomputed after band exclusion)."""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import Delaunay

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF
from marginmrf import _signed_distance
from marginmrf import simulate_exp009

OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP014_simulation_causal_moderators"
CFG = json.loads((ROOT / "configs" / "EXP014_config_v01.json").read_text(encoding="utf-8"))


def _load_exp008():
    p = ROOT / "scripts" / "19_run_boundary_score_factorial.py"
    spec = importlib.util.spec_from_file_location("exp008_for_exp014", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


E8 = _load_exp008()
GEOMETRIES = ["compact", "infiltrative", "multifocal"]
TAUS = [25, 75, 150, 300]
SNR_LEVELS = [("high", 0.6), ("medium", 1.2), ("low", 2.0)]
SEEDS = list(range(10))
VARIANTS = [("truth_sign", 0), ("exclude_band_100", 100), ("exclude_band_200", 200)]
DAPC = ["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]
BASELINES = ["marker_score_gradient", "m_field_q_aniso_gradient"]
SHORT = {"D_disagreement": "D", "A_affinity_expected": "A", "P_tumour_state": "P",
         "C_current_product": "C", "marker_score_gradient": "marker_score_gradient",
         "m_field_q_aniso_gradient": "m_field_q_aniso_gradient"}


def build_coords_and_d(geometry):
    axis = np.arange(-1500.0, 1500.0 + 1.0, 100.0)
    xx, yy = np.meshgrid(axis, axis)
    coords = np.column_stack([xx.ravel(), yy.ravel()]).astype(float)
    d = _signed_distance(coords[:, 0], coords[:, 1], geometry)
    return coords, d


def _delaunay_edges(coords, keep):
    idx = np.flatnonzero(keep)
    tri = Delaunay(coords[idx])
    es = set()
    for t in tri.simplices:
        a, b, c = (int(t[0]), int(t[1]), int(t[2]))
        for x, y in ((a, b), (a, c), (b, c)):
            es.add((min(x, y), max(x, y)))
    loc = np.asarray(sorted(es), dtype=np.int64)
    # map local (kept-row-order) indices to original full indices
    ei = idx[loc[:, 0]]; ej = idx[loc[:, 1]]
    return ei, ej


def build_graphs():
    graphs = {}
    for geo in GEOMETRIES:
        coords, d = build_coords_and_d(geo)
        y0 = d < 0.0
        for vn, band in VARIANTS:
            keep = np.ones(len(d), dtype=bool) if band == 0 else (np.abs(d) >= float(band))
            ei, ej = _delaunay_edges(coords, keep)
            yedge = y0[ei] != y0[ej]
            graphs[(geo, vn)] = {"coords": coords, "d": d, "y0": y0, "keep": keep,
                                 "ei": ei, "ej": ej, "yedge": yedge,
                                 "n_edges": int(len(ei)), "n_positive_edges": int(yedge.sum())}
    return graphs


def fit_one(geometry, tau, snr_level, lam, seed):
    b = simulate_exp009(geometry, tau, seed, spacing_um=100.0, extent_um=1500.0, n_genes=60,
                        noise=0.35, domain_mode="current", expression_mode="continuous",
                        score_mode="marker", quality_lambda=float(lam), annotation_mode="exact")
    X = np.asarray(b["X_obs"], dtype=float)
    coords = np.asarray(b["coords"], dtype=float)
    score = np.asarray(b["score"], dtype=float)
    m_true = np.asarray(b["m_true"], dtype=float)
    out = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                    anisotropic=True, n_iter=40, seed=int(seed)).fit_predict(X, coords, score)
    q = np.asarray(out["q"], dtype=float)
    if not np.isfinite(q).all() or not np.allclose(q.sum(1), 1.0, atol=1e-10) or (q < -1e-12).any():
        raise AssertionError("q invalid for " + geometry + str(tau) + str(seed))
    aff = np.asarray(out["affinity"], dtype=float)
    mf = np.asarray(out["m_field"], dtype=float)
    if not (np.isfinite(aff).all() and np.isfinite(mf).all()):
        raise AssertionError("nonfinite aff/mf")
    return X, coords, score, m_true, out


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True); EXP.mkdir(parents=True, exist_ok=True)
    graphs = build_graphs()
    # sanity: all variants have positive and negative edges / enough boundary edges
    for k, g in graphs.items():
        if g["n_positive_edges"] < 10 or g["n_edges"] <= g["n_positive_edges"]:
            raise AssertionError("degenerate label variant graph: " + str(k) + " " + str(g["n_positive_edges"]))
    print("graphs: ", {(k[0], k[1]): (graphs[k]["n_edges"], graphs[k]["n_positive_edges"]) for k in graphs}, flush=True)

    wide = []
    long = []
    # Dataset-level graph structure counts are from graphs (tau/SNR/seed independent)
    did = 0
    for geo in GEOMETRIES:
        for tau in TAUS:
            for snr_level, lam in SNR_LEVELS:
                for seed in SEEDS:
                    X, coords, score, m_true, out = fit_one(geo, tau, snr_level, lam, seed)
                    q = np.asarray(out["q"]); aff = np.asarray(out["affinity"]); mf = np.asarray(out["m_field"])
                    if not np.allclose(coords, graphs[(geo, "truth_sign")]["coords"], atol=1e-9):
                        raise AssertionError("coordinate mismatch")
                    d = graphs[(geo, "truth_sign")]["d"]
                    y0 = d < 0.0
                    # sanity with simulator eval label
                    # (simulate_exp009 returns eval_labels d<0 for annotation_mode=exact)
                    aff_range = float(aff.max() - aff.min())
                    score_corr = float(np.corrcoef(score, m_true)[0, 1])
                    for vn, band in VARIANTS:
                        g = graphs[(geo, vn)]
                        keep = g["keep"]; ei = g["ei"]; ej = g["ej"]; yedge = g["yedge"]
                        sc, rz = E8._edge_scores(q, aff, mf, ei, ej)
                        if bool(rz) != (aff_range <= 0.0):
                            raise AssertionError("range_zero mismatch")
                        bases = {"marker_score_gradient": np.abs(score[ei] - score[ej]),
                                 "m_field_q_aniso_gradient": np.abs(mf[ei] - mf[ej])}
                        aucvals = {}
                        apvals = {}
                        for es in DAPC:
                            aucvals[es] = float(E8._safe_auc(yedge, sc[es]))
                            apvals[es] = float(E8._safe_ap(yedge, sc[es]))
                        for bs in BASELINES:
                            aucvals[bs] = float(E8._safe_auc(yedge, bases[bs]))
                            apvals[bs] = float(E8._safe_ap(yedge, bases[bs]))
                        y_lab = y0[keep]
                        score_auc = float(E8._safe_auc(y_lab, score[keep]))
                        mfield_auc = float(E8._safe_auc(y_lab, mf[keep]))
                        nlab = int(keep.sum()); nedge = int(g["n_edges"]); npos = int(g["n_positive_edges"])
                        boundary_prev = float(npos / nedge)
                        label_prev = float(y_lab.mean())
                        row = {
                            "dataset_id": "EXP014_D%04d" % did, "geometry": geo, "tau_um": int(tau),
                            "score_snr_level": snr_level, "quality_lambda": float(lam), "seed": int(seed),
                            "label_variant": vn, "band_um": int(band),
                            "n_labelled": nlab, "n_edges": nedge, "n_positive_edges": npos,
                            "boundary_edge_prevalence": boundary_prev, "label_prevalence": label_prev,
                            "score_tumour_auc": score_auc, "m_field_q_aniso_tumour_auc": mfield_auc,
                            "score_corr_mtrue": score_corr, "affinity_range": aff_range,
                            "affinity_range_zero": bool(aff_range <= 0.0),
                            "marker_score_gradient_auc": float(aucvals["marker_score_gradient"]),
                            "m_field_q_aniso_gradient_auc": float(aucvals["m_field_q_aniso_gradient"]),
                            "marker_score_gradient_auprc": float(apvals["marker_score_gradient"]),
                            "m_field_q_aniso_gradient_auprc": float(apvals["m_field_q_aniso_gradient"]),
                            "gradient_score_ratio": float(aucvals["marker_score_gradient"] / score_auc) if score_auc > 0 else np.nan,
                            "P_minus_D_auc": float(aucvals["P_tumour_state"] - aucvals["D_disagreement"]),
                            "D_minus_C_auc": float(aucvals["D_disagreement"] - aucvals["C_current_product"]),
                            "P_minus_D_auprc": float(apvals["P_tumour_state"] - apvals["D_disagreement"]),
                            "D_minus_C_auprc": float(apvals["D_disagreement"] - apvals["C_current_product"]),
                        }
                        for es in DAPC:
                            row[SHORT[es] + "_auc"] = aucvals[es]; row[SHORT[es] + "_auprc"] = apvals[es]
                        wide.append(row)
                        for es in DAPC + BASELINES:
                            long.append({
                                "dataset_id": row["dataset_id"], "geometry": geo, "tau_um": int(tau),
                                "score_snr_level": snr_level, "quality_lambda": float(lam), "seed": int(seed),
                                "label_variant": vn, "band_um": int(band), "edge_score": es,
                                "is_baseline": "yes" if es in BASELINES else "no",
                                "n_units": nedge, "positive_n": npos, "prevalence": boundary_prev,
                                "auc": aucvals[es], "auprc": apvals[es],
                                "score_tumour_auc": score_auc, "affinity_range": aff_range,
                                "boundary_edge_prevalence": boundary_prev, "n_labelled": nlab,
                            })
                    did += 1
                    if did % 30 == 0:
                        print("processed", did, "/360", round(time.time() - t0, 1), "s", flush=True)
    wide = pd.DataFrame(wide)
    long = pd.DataFrame(long)
    # Write deterministic output table for provenance tracking.
    wide.to_csv(OUT / "EXP014_factorial_metrics_wide_v01.csv", index=False)
    long.to_csv(OUT / "EXP014_factorial_metrics_v01.csv", index=False)
    print("wrote wide", wide.shape, "long", long.shape, "elapsed", round(time.time() - t0, 1), flush=True)
    print("nonfinite", int((~np.isfinite(wide.select_dtypes(include=[np.number]).to_numpy())).sum()), flush=True)


if __name__ == "__main__":
    main()
