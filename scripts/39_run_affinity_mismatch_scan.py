#!/usr/bin/env python3
# Purpose: Run affinity mismatch scan (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP015 affinity-mismatch simulation: 240 datasets, truth-sign only."""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import Delaunay
from scipy.stats import skew, kurtosis, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import generate_mismatch
from marginmrf import MarginMRF

OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP015_affinity_mismatch"
GEOMETRIES = ["compact", "infiltrative", "multifocal"]
DELTAS = [0.0, 0.5, 1.0, 1.5]
FRACS = [0.2, 0.4]
SEEDS = list(range(10))


def _load_exp008():
    p = ROOT / "scripts" / "19_run_boundary_score_factorial.py"
    spec = importlib.util.spec_from_file_location("exp008_for_exp015", p)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


E8 = _load_exp008()


def truth_delaunay(coords):
    tri = Delaunay(np.asarray(coords, dtype=float)); es = set()
    for t in tri.simplices:
        a, b, c = (int(t[0]), int(t[1]), int(t[2]))
        for x, y in ((a, b), (a, c), (b, c)):
            es.add((min(x, y), max(x, y)))
    ed = np.asarray(sorted(es), dtype=np.int64)
    return ed[:, 0], ed[:, 1]


def _safe_corr(a, b):
    if np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def main():
    t0 = time.time(); OUT.mkdir(parents=True, exist_ok=True); EXP.mkdir(parents=True, exist_ok=True)
    # coords are fixed; compute Delaunay truth-sign graph once and verify by geometry later
    from marginmrf import simulate_exp009
    bc = simulate_exp009("compact", 150, 0, quality_lambda=1.2)["coords"]
    ei, ej = truth_delaunay(bc)
    print("truth Delaunay edges", len(ei), flush=True)

    rows = []; did = 0
    for geo in GEOMETRIES:
        for delta in DELTAS:
            for frac in FRACS:
                for seed in SEEDS:
                    o = generate_mismatch(geo, delta, frac, seed)
                    X = o["X"]; coords = o["coords"]; score = o["score"]; y = o["y"]
                    if not np.allclose(coords, bc, atol=1e-9):
                        raise AssertionError("coord mismatch")
                    out = MarginMRF(4, .45, 1.5, .6, True, 40, seed=seed).fit_predict(X, coords, score)
                    q = np.asarray(out["q"]); aff = np.asarray(out["affinity"]); mf = np.asarray(out["m_field"])
                    if not np.isfinite(q).all() or not np.isfinite(aff).all() or not np.isfinite(mf).all():
                        raise AssertionError("nonfinite fit output")
                    yedge = y[ei] != y[ej]
                    sc, rz = E8._edge_scores(q, aff, mf, ei, ej)
                    if bool(rz) != (aff.max() - aff.min() <= 0.0):
                        raise AssertionError("range_zero mismatch")
                    vals = {}
                    for k in ["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]:
                        vals[k] = float(E8._safe_auc(yedge, sc[k]))
                    marker_grad = np.abs(score[ei] - score[ej])
                    mfield_grad = np.abs(mf[ei] - mf[ej])
                    marker_grad_auc = float(E8._safe_auc(yedge, marker_grad))
                    mfield_grad_auc = float(E8._safe_auc(yedge, mfield_grad))
                    # p and label-free proxy candidates
                    w = np.clip((aff + 1.0) / 2.0, 0.0, 1.0)
                    p = q @ w
                    aa = np.abs(aff); sa = aa.sum()
                    if sa > 0:
                        pn = aa / sa
                        nz = pn[pn > 0]
                        ent = float(-(nz * np.log(nz)).sum() / np.log(4.0))
                    else:
                        ent = float("nan")
                    try:
                        bc_p = float((skew(p, bias=False) ** 2 + 1.0) / (kurtosis(p, fisher=True, bias=False) + 3.0))
                    except Exception:
                        bc_p = float("nan")
                    corr_ps = _safe_corr(p, score)
                    sp_ps = float(spearmanr(p, score).statistic) if np.std(p) > 1e-12 else float("nan")
                    em = yedge
                    edge_mean_q = q[o["edge"]].mean(0)
                    edge_cluster = int(edge_mean_q.argmax())
                    row = {
                        "dataset_id": "EXP015_D%04d" % did, "geometry": geo,
                        "delta_score_sd": float(delta), "edge_fraction": float(frac), "seed": int(seed),
                        "n_tumour": int(y.sum()), "n_edge": int(o["n_edge"]), "n_core": int(o["n_core"]),
                        "edge_fraction_actual": float(o["edge_fraction_actual"]),
                        "c_attenuation": float(o["c_attenuation"]),
                        "target_score_shift": float(o["target_shift"]),
                        "achieved_score_shift": float(o["score_shift_achieved"]),
                        "score_gap0": float(o["score_gap0"]), "score_gap": float(o["score_gap"]),
                        "score_sd0": float(o["score_sd0"]), "score_sd_observed": float(np.std(score)),
                        "score_mean_edge": float(o["score_mean_edge"]), "score_mean_core": float(o["score_mean_core"]),
                        "score_mean_stroma": float(o["score_mean_stroma"]),
                        "score_tumour_auc": float(E8._safe_auc(y, score)),
                        "m_field_q_aniso_tumour_auc": float(E8._safe_auc(y, mf)),
                        "score_corr_mtrue": _safe_corr(score, -np.tanh(o["d"] / o["tau_um"])),
                        "marker_score_gradient_auc": marker_grad_auc,
                        "m_field_q_aniso_gradient_auc": mfield_grad_auc,
                        "marker_score_gradient_auprc": float(E8._safe_ap(yedge, marker_grad)),
                        "m_field_q_aniso_gradient_auprc": float(E8._safe_ap(yedge, mfield_grad)),
                        "D_auc": vals["D_disagreement"], "A_auc": vals["A_affinity_expected"],
                        "P_auc": vals["P_tumour_state"], "C_auc": vals["C_current_product"],
                        "D_auprc": float(E8._safe_ap(yedge, sc["D_disagreement"])),
                        "A_auprc": float(E8._safe_ap(yedge, sc["A_affinity_expected"])),
                        "P_auprc": float(E8._safe_ap(yedge, sc["P_tumour_state"])),
                        "C_auprc": float(E8._safe_ap(yedge, sc["C_current_product"])),
                        "P_minus_D_auc": vals["P_tumour_state"] - vals["D_disagreement"],
                        "D_minus_C_auc": vals["D_disagreement"] - vals["C_current_product"],
                        "P_minus_D_auprc": float(E8._safe_ap(yedge, sc["P_tumour_state"]) - E8._safe_ap(yedge, sc["D_disagreement"])),
                        "D_minus_C_auprc": float(E8._safe_ap(yedge, sc["D_disagreement"]) - E8._safe_ap(yedge, sc["C_current_product"])),
                        "affinity_range": float(aff.max() - aff.min()),
                        "affinity_vector_entropy": ent,
                        "corr_p_marker_score": corr_ps,
                        "corr_p_marker_score_spearman": sp_ps,
                        "p_bimodality_coefficient": bc_p,
                        "p_mean_edge": float(p[o["edge"]].mean()),
                        "p_mean_stroma": float(p[~y].mean()),
                        "edge_q_purity": float(np.max(edge_mean_q)),
                        "edge_cluster_affinity": float(aff[edge_cluster]),
                        "edge_cluster_argmax_q": edge_cluster,
                        "n_edges": int(len(ei)), "n_positive_edges": int(yedge.sum()),
                        "boundary_edge_prevalence": float(yedge.mean()),
                        "label_prevalence": float(y.mean()),
                    }
                    rows.append(row); did += 1
                    if did % 30 == 0:
                        print("processed", did, "/240", round(time.time() - t0, 1), "s", flush=True)
    df = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    df.to_csv(OUT / "EXP015_mismatch_metrics_v01.csv", index=False)
    print("wrote", df.shape, "elapsed", round(time.time() - t0, 1), flush=True)

    # Cell summary (geometry x delta x edge-fraction; n=10 seed datasets per cell).
    keys = ["geometry", "delta_score_sd", "edge_fraction"]
    agg = {}
    for c in ["D_auc", "A_auc", "P_auc", "C_auc", "P_minus_D_auc", "D_minus_C_auc",
              "marker_score_gradient_auc", "m_field_q_aniso_gradient_auc",
              "score_tumour_auc", "affinity_range", "affinity_vector_entropy",
              "corr_p_marker_score", "p_bimodality_coefficient", "boundary_edge_prevalence",
              "achieved_score_shift", "c_attenuation", "edge_q_purity", "edge_cluster_affinity",
              "p_mean_edge", "p_mean_stroma"]:
        agg[c] = (c, "mean")
        if c in ("D_auc", "A_auc", "P_auc", "C_auc", "P_minus_D_auc", "D_minus_C_auc"):
            agg[c + "_sd"] = (c, "std")
    cs = df.groupby(keys, as_index=False).agg(n_seeds=("seed", "nunique"), **agg)
    cs["D_lt_A"] = cs.D_auc < cs.A_auc
    cs["A_lt_P"] = cs.A_auc < cs.P_auc
    cs["A_between_D_P"] = cs.D_lt_A & cs.A_lt_P
    cs["P_minus_D_negative"] = cs.P_minus_D_auc < 0
    # Write deterministic output table for provenance tracking.
    cs.to_csv(OUT / "EXP015_mismatch_cell_summary_v01.csv", index=False)
    print("wrote cell summary", cs.shape, flush=True)


if __name__ == "__main__":
    main()
