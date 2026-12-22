#!/usr/bin/env python3
# Purpose: Run boundary score factorial (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP008: boundary-score estimand alignment and factorial decomposition."""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF, build_knn_graph
from marginmrf import simulate_margin

CONFIG_PATH = ROOT / "configs" / "EXP008_config_v01.json"
EXP_DIR = ROOT / "experiments" / "EXP008_boundary_score_factorial"
SIM_PATH = ROOT / "results" / "metrics" / "EXP008_simulation_metrics.csv"
HER2_PATH = ROOT / "results" / "metrics" / "EXP008_her2st_metrics.csv"
CONTRAST_PATH = ROOT / "results" / "metrics" / "EXP008_primary_contrasts.csv"
GATE_PATH = EXP_DIR / "EXP008_advancement_gate_v01.csv"
FIG_BASE = ROOT / "results" / "figures" / "main" / "FigEXP008_boundary_score_factorial_v01"
SOURCE_PATH = ROOT / "results" / "figures" / "source_data" / "FigEXP008_boundary_score_factorial_v01_source_data.csv"

Q_SOURCES = ["q_aniso", "q_iso", "q_init"]
EDGE_SCORES = ["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]
AGGREGATIONS = ["mean_k6", "max_k6", "or_k6", "mean_grid4", "or_grid4"]
SIM_GEOM = ["compact", "infiltrative", "multifocal"]
SIM_TAUS = [25, 75, 150, 300]
SIM_SEEDS = list(range(10))
N_BOOT = 10000
BOOT_SEED = 0


def _load_exp006():
    p = ROOT / "scripts" / "17_run_her2st_pilot.py"
    spec = importlib.util.spec_from_file_location("exp006_her2st_pilot", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


exp006 = _load_exp006()


def _safe_auc(y, s):
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    if len(y) == 0 or not np.isfinite(s).all() or y.all() or (not y.any()):
        return float("nan")
    # Primary estimand: edge-level ROC-AUC against annotation truth.
    return float(roc_auc_score(y, s))


def _safe_ap(y, s):
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    if len(y) == 0 or not np.isfinite(s).all() or y.all() or (not y.any()):
        return float("nan")
    return float(average_precision_score(y, s))


def _node_mean(edge_values, i, n):
    out = np.zeros(n, dtype=float)
    np.add.at(out, i, edge_values)
    deg = np.bincount(i, minlength=n).astype(float)
    return out / np.maximum(deg, 1.0)


def grid4_edges(coords, spacing_um):
    """Unordered 4-neighbour grid-adjacent spot pairs from coordinates only."""
    coords = np.asarray(coords, dtype=float)
    gx = np.rint(coords[:, 0] / float(spacing_um)).astype(np.int64)
    gy = np.rint(coords[:, 1] / float(spacing_um)).astype(np.int64)
    lut = {}
    for k, key in enumerate(zip(gx.tolist(), gy.tolist())):
        if key in lut:
            raise AssertionError("duplicate rounded grid coordinate: " + str(key))
        lut[key] = k
    ei = []; ej = []
    for k, (x, y) in enumerate(zip(gx.tolist(), gy.tolist())):
        for dx, dy in ((1, 0), (0, 1)):
            j = lut.get((x + dx, y + dy))
            if j is not None:
                ei.append(k); ej.append(j)
    return np.asarray(ei, dtype=np.int64), np.asarray(ej, dtype=np.int64)


def _edge_scores(q, affinity, m_field, i, j):
    """Return the four pre-specified edge scores in [0,1] for pairs (i,j)."""
    q = np.asarray(q, dtype=float); affinity = np.asarray(affinity, dtype=float)
    i = np.asarray(i, dtype=np.int64); j = np.asarray(j, dtype=np.int64)
    qi = q[i]; qj = q[j]
    D = 1.0 - np.sum(qi * qj, axis=1)
    ar = float(affinity.max() - affinity.min())
    if ar <= 0.0:
        A = np.zeros(len(i), dtype=float); range_zero = True
    else:
        W = np.abs(affinity[:, None] - affinity[None, :]) / ar
        A = np.einsum("ek,kl,el->e", qi, W, qj)
        range_zero = False
    w = np.clip((affinity + 1.0) / 2.0, 0.0, 1.0)
    p = q @ w
    P = p[i] * (1.0 - p[j]) + (1.0 - p[i]) * p[j]
    C = D * np.clip(np.abs(m_field[i] - m_field[j]) / 0.5, 0.0, 1.0)
    out = {"D_disagreement": np.clip(D, 0.0, 1.0),
           "A_affinity_expected": np.clip(A, 0.0, 1.0),
           "P_tumour_state": np.clip(P, 0.0, 1.0),
           "C_current_product": np.clip(C, 0.0, 1.0)}
    for k, v in out.items():
        if not np.isfinite(v).all() or v.min() < -1e-12 or v.max() > 1 + 1e-12:
            raise AssertionError("edge score out of [0,1]: " + k)
    return out, range_zero


def aggregate(agg, i, n, edge):
    """Five pre-specified node aggregations from directed edge scores."""
    i = np.asarray(i, dtype=np.int64); edge = np.asarray(edge, dtype=float)
    if agg in ("mean_k6", "mean_grid4"):
        return _node_mean(edge, i, n)
    if agg == "max_k6":
        out = np.zeros(n, dtype=float)
        np.maximum.at(out, i, edge)
        return out
    if agg in ("or_k6", "or_grid4"):
        prod = np.ones(n, dtype=float)
        np.multiply.at(prod, i, 1.0 - edge)
        return 1.0 - prod
    raise ValueError("unknown aggregation: " + str(agg))


def _sym_edges(i, j):
    return np.concatenate([i, j]), np.concatenate([j, i])


def _q_and_mf(out_aniso, out_iso):
    qa = np.asarray(out_aniso["q"], dtype=float)
    qi = np.asarray(out_iso["q"], dtype=float)
    qinit = np.asarray(out_aniso["q_init"], dtype=float)
    if not np.allclose(qinit, np.asarray(out_iso["q_init"], dtype=float), atol=1e-12):
        raise AssertionError("q_init differs between aniso and iso fits")
    if not np.allclose(out_aniso["m0"], out_iso["m0"], atol=1e-12):
        raise AssertionError("m0 differs between aniso and iso fits")
    if not np.allclose(out_aniso["affinity"], out_iso["affinity"], atol=1e-12):
        raise AssertionError("affinity differs between aniso and iso fits")
    m0 = np.asarray(out_aniso["m0"], dtype=float)
    aff = np.asarray(out_aniso["affinity"], dtype=float)
    qs = {"q_aniso": qa, "q_iso": qi, "q_init": qinit}
    mf = {k: 0.7 * m0 + 0.3 * (v @ aff) for k, v in qs.items()}
    for k in ("q_aniso", "q_iso"):
        ref = out_aniso["m_field"] if k == "q_aniso" else out_iso["m_field"]
        if not np.allclose(mf[k], ref, atol=1e-12):
            raise AssertionError("m_field_q does not match fitted m_field for " + k)
    for k, v in qs.items():
        if not np.allclose(v.sum(axis=1), 1.0, atol=1e-12) or (v < -1e-12).any():
            raise AssertionError("q rows invalid for " + k)
    return qs, mf


def _metric_row(scope, label_set, level, q_source, edge_score, aggregation, y, s, **extra):
    return {"scope": scope, "label_set": label_set, "level": level,
            "q_source": q_source, "edge_score": edge_score, "aggregation": aggregation,
            "n_units": int(len(y)), "positive_n": int(np.asarray(y).sum()),
            "prevalence": float(np.mean(y)),
            "auc": _safe_auc(y, s), "auprc": _safe_ap(y, s), **extra}


def build_simulation(cfg):
    sp = cfg["simulation_protocol"]
    rows = []
    for geom in SIM_GEOM:
        for tau in SIM_TAUS:
            for seed in SIM_SEEDS:
                sim = simulate_margin(geometry=geom, tau_um=tau, seed=seed,
                                      spacing_um=100.0, extent_um=1500.0, n_genes=60, noise=0.35)
                coords = sim["coords"]; d = sim["signed_distance"]; n = len(coords)
                out_a = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                                  anisotropic=True, n_iter=40, seed=seed).fit_predict(sim["X"], coords, sim["malignant_score"])
                out_i = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                                  anisotropic=False, n_iter=40, seed=seed).fit_predict(sim["X"], coords, sim["malignant_score"])
                qs, mfs = _q_and_mf(out_a, out_i)
                i6, j6, _ = build_knn_graph(coords, k=6)
                gi, gj = grid4_edges(coords, 100.0)
                gdi, gdj = _sym_edges(gi, gj)
                inside = d < 0.0
                edge_truth = inside[gi] != inside[gj]
                adj_truth = np.zeros(n, dtype=bool)
                adj_truth[gi[edge_truth]] = True
                adj_truth[gj[edge_truth]] = True
                band_truth = np.asarray(sim["boundary_true"], dtype=bool)
                deg4 = np.bincount(gdi, minlength=n)
                iso_n = int((deg4 == 0).sum())
                dataset_id = f"{geom}_tau{tau}_seed{seed}"
                for qsrc in Q_SOURCES:
                    q = qs[qsrc]; mf = mfs[qsrc]
                    sc6, rz6 = _edge_scores(q, out_a["affinity"], mf, i6, j6)
                    scg, rzg = _edge_scores(q, out_a["affinity"], mf, gi, gj)
                    scgd, rzd = _edge_scores(q, out_a["affinity"], mf, gdi, gdj)
                    if rz6 or rzg or rzd:
                        raise AssertionError("zero affinity range in simulation")
                    for es in EDGE_SCORES:
                        rows.append(_metric_row("simulation", "edge_sign_change", "edge", qsrc, es, "edge",
                                                edge_truth, scg[es], dataset_id=dataset_id,
                                                geometry=geom, tau_true_um=float(tau), seed=int(seed),
                                                grid4_isolated_n=iso_n, affinity_range_zero=False))
                        for agg in AGGREGATIONS:
                            if agg.endswith("k6"):
                                base = sc6[es]; ii = i6
                            else:
                                base = scgd[es]; ii = gdi
                            node_score = aggregate(agg, ii, n, base)
                            rows.append(_metric_row("simulation", "node_adjacency", "node_adjacency", qsrc, es, agg,
                                                    adj_truth, node_score, dataset_id=dataset_id,
                                                    geometry=geom, tau_true_um=float(tau), seed=int(seed),
                                                    grid4_isolated_n=iso_n, affinity_range_zero=False))
                            rows.append(_metric_row("simulation", "node_band", "node_band", qsrc, es, agg,
                                                    band_truth, node_score, dataset_id=dataset_id,
                                                    geometry=geom, tau_true_um=float(tau), seed=int(seed),
                                                    grid4_isolated_n=iso_n, affinity_range_zero=False))
        print("simulation geometry done", geom, flush=True)
    return pd.DataFrame(rows)


def build_her2st(cfg):
    rows = []
    for sec in cfg["annotated_section_ids"]:
        prepared = exp006._prepare_section(sec, cfg)
        ann = exp006._annotate_section(sec, prepared, cfg)
        coords = prepared["coords"]; n = len(coords)
        out_a = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                          anisotropic=True, n_iter=40, seed=0).fit_predict(prepared["X"], coords, prepared["score"])
        out_i = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                          anisotropic=False, n_iter=40, seed=0).fit_predict(prepared["X"], coords, prepared["score"])
        qs, mfs = _q_and_mf(out_a, out_i)
        if ann["n_eval_spots"] != n:
            raise AssertionError("annotated evaluation is not the full fitted spot set for " + sec)
        i6, j6, _ = build_knn_graph(coords, k=6)
        gi, gj = grid4_edges(coords, float(cfg["spacing_um"]))
        gdi, gdj = _sym_edges(gi, gj)
        deg4 = np.bincount(gdi, minlength=n); iso_n = int((deg4 == 0).sum())
        truth = {"primary": (ann["primary"], ann["boundary_primary"]),
                 "sensitivity": (ann["sensitivity"], ann["boundary_sensitivity"])}
        edge_y = {ls: (truth[ls][0][gi] != truth[ls][0][gj]) for ls in ("primary", "sensitivity")}
        for qsrc in Q_SOURCES:
            q = qs[qsrc]; mf = mfs[qsrc]
            sc6, _ = _edge_scores(q, out_a["affinity"], mf, i6, j6)
            scg, _ = _edge_scores(q, out_a["affinity"], mf, gi, gj)
            scgd, _ = _edge_scores(q, out_a["affinity"], mf, gdi, gdj)
            for es in EDGE_SCORES:
                for ls in ("primary", "sensitivity"):
                    rows.append(_metric_row("her2st", ls, "edge", qsrc, es, "edge", edge_y[ls], scg[es],
                                            section_id=sec, grid4_isolated_n=iso_n, affinity_range_zero=False))
                for agg in AGGREGATIONS:
                    if agg.endswith("k6"):
                        base = sc6[es]; ii = i6
                    else:
                        base = scgd[es]; ii = gdi
                    node_score = aggregate(agg, ii, n, base)
                    for ls in ("primary", "sensitivity"):
                        rows.append(_metric_row("her2st", ls, "node", qsrc, es, agg, truth[ls][1], node_score,
                                                section_id=sec, grid4_isolated_n=iso_n, affinity_range_zero=False))
        print("HER2ST section done", sec, flush=True)
    return pd.DataFrame(rows)


def make_contrast_defs():
    out = []
    def add(fam, cid, desc, level, a, b, role="primary"):
        out.append({"family": fam, "contrast_id": cid, "contrast": desc, "level": level,
                    "a_q": a[0], "a_score": a[1], "a_agg": a[2],
                    "b_q": b[0], "b_score": b[1], "b_agg": b[2], "role": role})
    # 1. multiplier effect (D - C): primary q_aniso; secondary q_iso, q_init
    add("multiplier", "D_minus_C__q_aniso", "D_disagreement - C_current_product | q_aniso | edge",
        "edge", ("q_aniso", "D_disagreement", "edge"), ("q_aniso", "C_current_product", "edge"), "primary")
    add("multiplier", "D_minus_C__q_iso", "D_disagreement - C_current_product | q_iso | edge",
        "edge", ("q_iso", "D_disagreement", "edge"), ("q_iso", "C_current_product", "edge"), "secondary")
    add("multiplier", "D_minus_C__q_init", "D_disagreement - C_current_product | q_init | edge",
        "edge", ("q_init", "D_disagreement", "edge"), ("q_init", "C_current_product", "edge"), "secondary")
    # 2. affinity weighting within q_aniso edge
    add("affinity", "A_minus_D__q_aniso", "A_affinity_expected - D_disagreement | q_aniso | edge",
        "edge", ("q_aniso", "A_affinity_expected", "edge"), ("q_aniso", "D_disagreement", "edge"))
    add("affinity", "P_minus_D__q_aniso", "P_tumour_state - D_disagreement | q_aniso | edge",
        "edge", ("q_aniso", "P_tumour_state", "edge"), ("q_aniso", "D_disagreement", "edge"))
    # 3. q-source effect within D and within A, edge
    for es in ("D_disagreement", "A_affinity_expected"):
        for qa, qb in (("q_aniso", "q_iso"), ("q_aniso", "q_init"), ("q_iso", "q_init")):
            add("q_source", f"{qa}_minus_{qb}__{es}", f"{qa} - {qb} | {es} | edge", "edge",
                (qa, es, "edge"), (qb, es, "edge"))
    # 4. aggregation effect on node adjacency truth within D, A, C
    for es in ("D_disagreement", "A_affinity_expected", "C_current_product"):
        for agg in ("or_k6", "max_k6", "or_grid4"):
            add("aggregation", f"{agg}_minus_mean_k6__{es}", f"{agg} - mean_k6 | {es} | node adjacency",
                "node_adjacency", ("q_aniso", es, agg), ("q_aniso", es, "mean_k6"))
    return out


def _series(df, level, q, score, agg, metric):
    if level == "edge":
        sub = df[(df["level"] == "edge") & (df["q_source"] == q) & (df["edge_score"] == score)]
        if "aggregation" in sub:
            sub = sub[sub["aggregation"] == "edge"]
    else:
        sub = df[(df["level"] == "node_adjacency") & (df["q_source"] == q) &
                 (df["edge_score"] == score) & (df["aggregation"] == agg)]
    return sub.set_index("dataset_id")[metric].sort_index()


def _her2_series(df, label_set, level, q, score, agg, metric):
    if level == "edge":
        sub = df[(df["scope"] == "her2st") & (df["label_set"] == label_set) &
                 (df["level"] == "edge") & (df["q_source"] == q) & (df["edge_score"] == score) &
                 (df["aggregation"] == "edge")]
    else:
        sub = df[(df["scope"] == "her2st") & (df["label_set"] == label_set) &
                 (df["level"] == "node") & (df["q_source"] == q) & (df["edge_score"] == score) &
                 (df["aggregation"] == agg)]
    return sub.set_index("section_id")[metric].sort_index()


def build_contrasts(sim_df, her2_df, defs):
    meta = sim_df[["dataset_id", "geometry", "tau_true_um"]].drop_duplicates().set_index("dataset_id")
    out = []
    for c in defs:
        for metric in ("auc", "auprc"):
            a = _series(sim_df, c["level"], c["a_q"], c["a_score"], c["a_agg"], metric)
            b = _series(sim_df, c["level"], c["b_q"], c["b_score"], c["b_agg"], metric)
            common = a.index.intersection(b.index); d = (a.loc[common] - b.loc[common]); n = len(d)
            if n != 120:
                raise AssertionError(f"simulation contrast n={n} !=120 for {c['contrast_id']}")
            def row(stratum_type, stratum_value, dd, n_boot=None):
                r = {"scope": "simulation", "label_set": c["level"], "contrast_family": c["family"],
                     "contrast_id": c["contrast_id"], "contrast": c["contrast"], "role": c["role"],
                     "level": c["level"], "metric": metric, "stratum_type": stratum_type,
                     "stratum_value": stratum_value, "n_pairs": int(len(dd)),
                     "mean_diff": float(np.mean(dd)), "median_diff": float(np.median(dd)),
                     "fraction_positive": float(np.mean(np.asarray(dd) > 0.0)),
                     # Patient-level percentile bootstrap with frozen seed and resample count.
                     "ci_low": np.nan, "ci_high": np.nan, "bootstrap_seed": np.nan, "n_boot": 0}
                if n_boot:
                    # Fixed random seed for deterministic reproduction.
                    rng = np.random.default_rng(BOOT_SEED)
                    vals = np.asarray(dd); idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
                    boot = vals[idx].mean(axis=1)
                    r["ci_low"] = float(np.percentile(boot, 2.5)); r["ci_high"] = float(np.percentile(boot, 97.5))
                    # Patient-level percentile bootstrap with frozen seed and resample count.
                    r["bootstrap_seed"] = BOOT_SEED; r["n_boot"] = n_boot
                return r
            out.append(row("overall", "all", d.to_numpy(), N_BOOT))
            for stype, scol in (("tau", "tau_true_um"), ("geometry", "geometry")):
                g = meta.loc[common, scol].to_numpy()
                for val in sorted(set(g.tolist())):
                    dd = d.to_numpy()[g == val]
                    out.append(row(stype, str(val), dd))
        # HER2ST descriptive consistency: both label sets, no strata/bootstrap
        for ls in ("primary", "sensitivity"):
            for metric in ("auc", "auprc"):
                a = _her2_series(her2_df, ls, c["level"], c["a_q"], c["a_score"], c["a_agg"], metric)
                b = _her2_series(her2_df, ls, c["level"], c["b_q"], c["b_score"], c["b_agg"], metric)
                common = a.index.intersection(b.index); dd = (a.loc[common] - b.loc[common]).to_numpy()
                if len(dd) != 8:
                    raise AssertionError(f"HER2ST contrast n={len(dd)} !=8 for {c['contrast_id']} {ls}")
                out.append({"scope": "her2st", "label_set": ls, "contrast_family": c["family"],
                            "contrast_id": c["contrast_id"], "contrast": c["contrast"], "role": c["role"],
                            "level": c["level"], "metric": metric, "stratum_type": "overall",
                            "stratum_value": "8_sections", "n_pairs": 8,
                            "mean_diff": float(np.mean(dd)), "median_diff": float(np.median(dd)),
                            "fraction_positive": float(np.mean(dd > 0.0)),
                            # Patient-level percentile bootstrap with frozen seed and resample count.
                            "ci_low": np.nan, "ci_high": np.nan, "bootstrap_seed": np.nan, "n_boot": 0})
    return pd.DataFrame(out)


def _mean_auc(df, level, q, score, agg, scope=None, label_set=None, **filters):
    d = df[(df["level"] == level) & (df["q_source"] == q) & (df["edge_score"] == score) & (df["aggregation"] == agg)]
    if scope is not None and "scope" in d:
        d = d[d["scope"] == scope]
    if label_set is not None and "label_set" in d:
        d = d[d["label_set"] == label_set]
    for k, v in filters.items():
        d = d[d[k] == v]
    return float(d["auc"].mean())


def build_advancement_gate(sim_df, her2_df):
    sim_edges = sim_df[sim_df["level"] == "edge"]
    base_sim = _mean_auc(sim_df, "edge", "q_aniso", "C_current_product", "edge")
    base_tau = {t: float(sim_edges[(sim_edges["q_source"] == "q_aniso") & (sim_edges["edge_score"] == "C_current_product") &
                                    (sim_edges["tau_true_um"] == t)]["auc"].mean()) for t in SIM_TAUS}
    hbase_edge = {ls: _mean_auc(her2_df, "edge", "q_aniso", "C_current_product", "edge", "her2st", ls)
                  for ls in ("primary", "sensitivity")}
    hbase_node = {ls: _mean_auc(her2_df, "node", "q_aniso", "C_current_product", "mean_k6", "her2st", ls)
                  for ls in ("primary", "sensitivity")}
    rows = []
    for q in Q_SOURCES:
        for es in EDGE_SCORES:
            for agg in AGGREGATIONS:
                se = float(sim_edges[(sim_edges["q_source"] == q) & (sim_edges["edge_score"] == es)]["auc"].mean())
                tau_d = []
                for t in SIM_TAUS:
                    v = float(sim_edges[(sim_edges["q_source"] == q) & (sim_edges["edge_score"] == es) &
                                        (sim_edges["tau_true_um"] == t)]["auc"].mean())
                    tau_d.append(v - base_tau[t])
                he_p = _mean_auc(her2_df, "edge", q, es, "edge", "her2st", "primary")
                he_s = _mean_auc(her2_df, "edge", q, es, "edge", "her2st", "sensitivity")
                hn_p = _mean_auc(her2_df, "node", q, es, agg, "her2st", "primary")
                hn_s = _mean_auc(her2_df, "node", q, es, agg, "her2st", "sensitivity")
                diff_e = se - base_sim
                worst_tau = float(min(tau_d))
                gate_sim = diff_e >= 0.01
                gate_tau = all(x >= -0.01 for x in tau_d)
                gate_edge = min(he_p - hbase_edge["primary"], he_s - hbase_edge["sensitivity"]) >= -0.01
                gate_node = min(hn_p - hbase_node["primary"], hn_s - hbase_node["sensitivity"]) >= -0.01
                rows.append({"q_source": q, "edge_score": es, "aggregation": agg,
                             "sim_edge_mean_auc": se, "sim_edge_diff_vs_current": diff_e,
                             "sim_worst_tau_diff": worst_tau,
                             "her2st_edge_diff_primary": he_p - hbase_edge["primary"],
                             "her2st_edge_diff_sensitivity": he_s - hbase_edge["sensitivity"],
                             "her2st_node_diff_primary": hn_p - hbase_node["primary"],
                             "her2st_node_diff_sensitivity": hn_s - hbase_node["sensitivity"],
                             "gate_sim_improve_ge_0.01": bool(gate_sim), "gate_tau_no_worse_gt_0.01": bool(gate_tau),
                             "gate_her2st_edge_no_worse_gt_0.01": bool(gate_edge),
                             "gate_her2st_node_no_worse_gt_0.01": bool(gate_node),
                             "advancement_pass": bool(gate_sim and gate_tau and gate_edge and gate_node),
                             "is_current_comparator": bool(q == "q_aniso" and es == "C_current_product" and agg == "mean_k6")})
    return pd.DataFrame(rows)


def make_figure(sim_df, her2_df, contrasts):
    fig = plt.figure(figsize=(15.0, 10.5), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0])
    ax_a = fig.add_subplot(gs[0, 0]); ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0]); ax_d = fig.add_subplot(gs[1, 1])

    se = sim_df[sim_df["level"] == "edge"]
    mat = se.groupby(["q_source", "edge_score"])["auc"].mean().unstack().reindex(index=Q_SOURCES, columns=EDGE_SCORES)
    im = ax_a.imshow(mat.to_numpy(dtype=float), aspect="auto", cmap="viridis", vmin=0.5, vmax=1.0)
    ax_a.set_xticks(range(4), ["D", "A", "P", "C"]); ax_a.set_yticks(range(3), Q_SOURCES)
    for i in range(3):
        for j in range(4):
            v = mat.iloc[i, j]; ax_a.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=7.5,
                                            color="white" if v < 0.78 else "black")
    ax_a.set_title("a  Simulation edge-level mean AUC (120 datasets)", fontsize=10, loc="left")
    fig.colorbar(im, ax=ax_a, fraction=0.035, pad=0.01)

    na = sim_df[(sim_df["level"] == "node_adjacency") & (sim_df["q_source"] == "q_aniso")]
    piv = na.pivot_table(index="aggregation", columns="edge_score", values="auc", aggfunc="mean").reindex(index=AGGREGATIONS, columns=EDGE_SCORES)
    im2 = ax_b.imshow(piv.to_numpy(dtype=float), aspect="auto", cmap="viridis", vmin=0.55, vmax=0.95)
    ax_b.set_xticks(range(4), ["D", "A", "P", "C"]); ax_b.set_yticks(range(5), AGGREGATIONS, fontsize=7)
    for i in range(5):
        for j in range(4):
            v = piv.iloc[i, j]; ax_b.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=6.5,
                                            color="white" if v < 0.76 else "black")
    ax_b.set_title("b  Simulation node-adjacency mean AUC | q_aniso", fontsize=10, loc="left")
    fig.colorbar(im2, ax=ax_b, fraction=0.035, pad=0.01)

    cc = contrasts[(contrasts["scope"] == "simulation") & (contrasts["metric"] == "auc") &
                   (contrasts["stratum_type"] == "overall")].drop_duplicates("contrast_id").reset_index(drop=True)
    y = np.arange(len(cc))[::-1]
    ax_c.errorbar(cc["mean_diff"], y, xerr=[cc["mean_diff"] - cc["ci_low"], cc["ci_high"] - cc["mean_diff"]],
                  fmt="o", ms=3, color="#0072B2", ecolor="#777777", lw=0.8, capsize=1.5)
    ax_c.axvline(0.0, color="grey", lw=0.8)
    ax_c.set_yticks(y, [f"{r.contrast_family}: {r.contrast_id}" for r in cc.itertuples()], fontsize=5.0)
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ax_c.set_xlabel("Simulation paired AUC difference (mean, 95% bootstrap CI)")
    ax_c.set_title("c  Pre-specified contrasts (overall, 120 datasets)", fontsize=10, loc="left")

    he = her2_df[(her2_df["scope"] == "her2st") & (her2_df["label_set"] == "primary") & (her2_df["level"] == "edge")]
    hm = he.groupby(["q_source", "edge_score"])["auc"].mean().unstack().reindex(index=Q_SOURCES, columns=EDGE_SCORES)
    im3 = ax_d.imshow(hm.to_numpy(dtype=float), aspect="auto", cmap="viridis", vmin=0.45, vmax=0.75)
    ax_d.set_xticks(range(4), ["D", "A", "P", "C"]); ax_d.set_yticks(range(3), Q_SOURCES)
    for i in range(3):
        for j in range(4):
            v = hm.iloc[i, j]; ax_d.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=7.5,
                                            color="white" if v < 0.58 else "black")
    ax_d.set_title("d  HER2ST edge-level mean AUC (primary labels, n=8; descriptive)", fontsize=10, loc="left")
    fig.colorbar(im3, ax=ax_d, fraction=0.035, pad=0.01)
    fig.suptitle("EXP008 boundary-score estimand alignment and factorial decomposition", fontsize=12)
    fig.savefig(str(FIG_BASE) + ".pdf", bbox_inches="tight")
    fig.savefig(str(FIG_BASE) + ".png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_source_data(sim_df, her2_df, contrasts):
    recs = []
    se = sim_df[sim_df["level"] == "edge"]
    for (q, es), g in se.groupby(["q_source", "edge_score"]):
        recs.append({"panel": "a", "record_type": "sim_edge_cell_mean", "q_source": q, "edge_score": es,
                     "aggregation": "edge", "value": float(g["auc"].mean()), "aux1": float(g["auprc"].mean()), "aux2": float(g["prevalence"].mean()), "aux3": ""})
    na = sim_df[(sim_df["level"] == "node_adjacency") & (sim_df["q_source"] == "q_aniso")]
    for (es, agg), g in na.groupby(["edge_score", "aggregation"]):
        recs.append({"panel": "b", "record_type": "sim_node_cell_mean", "q_source": "q_aniso", "edge_score": es,
                     "aggregation": agg, "value": float(g["auc"].mean()), "aux1": float(g["auprc"].mean()), "aux2": float(g["prevalence"].mean()), "aux3": ""})
    cc = contrasts[(contrasts["scope"] == "simulation") & (contrasts["metric"] == "auc") & (contrasts["stratum_type"] == "overall")].drop_duplicates("contrast_id")
    for r in cc.itertuples(index=False):
        recs.append({"panel": "c", "record_type": "sim_contrast_overall_auc", "q_source": "", "edge_score": "", "aggregation": "",
                     "value": r.mean_diff, "aux1": r.ci_low, "aux2": r.ci_high, "aux3": r.contrast_id})
    he = her2_df[(her2_df["scope"] == "her2st") & (her2_df["label_set"] == "primary") & (her2_df["level"] == "edge")]
    for (q, es), g in he.groupby(["q_source", "edge_score"]):
        recs.append({"panel": "d", "record_type": "her2st_edge_cell_mean", "q_source": q, "edge_score": es,
                     "aggregation": "edge", "value": float(g["auc"].mean()), "aux1": float(g["auprc"].mean()), "aux2": float(g["prevalence"].mean()), "aux3": ""})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(recs).to_csv(SOURCE_PATH, index=False, float_format="%.12g")


def check_regressions(sim_df, her2_df, cfg):
    res = {}
    # HER2ST exact reproduction gates
    # Read frozen source data or metrics from the project root.
    exp6 = pd.read_csv(ROOT / "results" / "metrics" / "EXP006_her2st_pilot_metrics.csv")
    exp7 = pd.read_csv(ROOT / "results" / "metrics" / "EXP007_her2st_baselines_metrics.csv")
    for q, score, model_name, outname in [
        ("q_aniso", "C_current_product", "anisotropic", "aniso_current"),
        ("q_iso", "C_current_product", "isotropic", "iso_current")]:
        mine = _her2_series(her2_df, "primary", "node", q, score, "mean_k6", "auc").sort_index()
        ref = exp6[(exp6["model"] == model_name) & (exp6["annotated"] == True)].set_index("section_id")["boundary_auc_primary"].sort_index()
        diff = float(np.max(np.abs(mine.to_numpy() - ref.to_numpy())))
        res[outname + "_max_abs_diff"] = diff
        res[outname + "_mean"] = float(mine.mean())
        res[outname + "_mean_ref"] = float(ref.mean())
        if diff > 5e-7:
            raise AssertionError("EXP006 reproduction failed: " + outname + " diff=" + str(diff))
    mine_d = _her2_series(her2_df, "primary", "node", "q_aniso", "D_disagreement", "mean_k6", "auc").sort_index()
    ref_d = exp7[(exp7["method"] == "aniso_edge_domain_disagreement")].set_index("section_id")["boundary_auc_primary"].sort_index()
    res["edge_domain_max_abs_diff"] = float(np.max(np.abs(mine_d.to_numpy() - ref_d.to_numpy())))
    res["edge_domain_mean"] = float(mine_d.mean()); res["edge_domain_mean_ref"] = float(ref_d.mean())
    if res["edge_domain_max_abs_diff"] > 5e-7:
        raise AssertionError("EXP007 edge-domain reproduction failed")
    # EXP001 seeds 0-2 current construction reproduction
    # Read frozen source data or metrics from the project root.
    ref1 = pd.read_csv(ROOT / "results" / "metrics" / "EXP001_simulation_metrics.csv")
    ref1 = ref1[ref1["seed"] <= 2].copy()
    for q, model_name in [("q_aniso", "anisotropic"), ("q_iso", "isotropic")]:
        mine = sim_df[(sim_df["level"] == "node_band") & (sim_df["q_source"] == q) &
                      (sim_df["edge_score"] == "C_current_product") & (sim_df["aggregation"] == "mean_k6") &
                      (sim_df["seed"] <= 2)].copy()
        mine = mine.rename(columns={"tau_true_um": "tau_true_um"})
        ref = ref1[ref1["model"] == model_name][["geometry", "tau_true_um", "seed", "boundary_auc"]]
        m = mine.merge(ref, on=["geometry", "tau_true_um", "seed"], suffixes=("_mine", "_ref"))
        dif = float(np.max(np.abs(m["auc"].to_numpy() - m["boundary_auc"].to_numpy())))
        res["exp001_" + model_name + "_n"] = int(len(m))
        res["exp001_" + model_name + "_max_abs_diff"] = dif
        if len(m) != 36 or dif > 5e-7:
            raise AssertionError("EXP001 reproduction failed " + model_name + " n=" + str(len(m)) + " diff=" + str(dif))
    return res


def validate(sim_df, her2_df, contrasts, gate):
    assert len(sim_df) == 120 * 3 * (4 + 4 * 5 * 2), (len(sim_df))  # 120*3*(4 edge + 20 node_levels*2) = 15840
    assert len(her2_df) == 8 * (3 * 4 * 2 + 3 * 4 * 5 * 2), len(her2_df)  # 1152
    for c in ["auc", "auprc"]:
        if not np.isfinite(sim_df[c]).all() or not np.isfinite(her2_df[c]).all():
            raise AssertionError("nonfinite " + c)
    if not sim_df.groupby("dataset_id")["dataset_id"].size().eq(132).all():
        raise AssertionError("sim dataset cell count != 132")
    if not her2_df.groupby("section_id")["section_id"].size().eq(144).all():
        raise AssertionError("HER2ST section cell count != 144")
    assert len(contrasts) > 0
    assert len(gate) == 60
    print("VALIDATION OK: sim", len(sim_df), "her2st", len(her2_df), "contrasts", len(contrasts), "gate candidates", len(gate))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    for p in (EXP_DIR, SIM_PATH.parent, FIG_BASE.parent, SOURCE_PATH.parent):
        p.mkdir(parents=True, exist_ok=True)
    sim_df = build_simulation(cfg)
    her2_df = build_her2st(cfg)
    defs = make_contrast_defs()
    contrasts = build_contrasts(sim_df, her2_df, defs)
    gate = build_advancement_gate(sim_df, her2_df)
    reg = check_regressions(sim_df, her2_df, cfg)
    validate(sim_df, her2_df, contrasts, gate)
    print("regression gate values", json.dumps(reg, ensure_ascii=False))
    print("advancement_pass", int(gate["advancement_pass"].sum()), "of", len(gate))
    if args.dry_run:
        print("DRY-RUN complete; no output files written; elapsed", round(time.time() - t0, 1))
        return
    # Write deterministic output table for provenance tracking.
    sim_df.to_csv(SIM_PATH, index=False, float_format="%.12g")
    her2_df.to_csv(HER2_PATH, index=False, float_format="%.12g")
    contrasts.to_csv(CONTRAST_PATH, index=False, float_format="%.12g")
    # Write deterministic output table for provenance tracking.
    gate.to_csv(GATE_PATH, index=False, float_format="%.12g")
    make_figure(sim_df, her2_df, contrasts)
    make_source_data(sim_df, her2_df, contrasts)
    Path(EXP_DIR / "EXP008_regression_gates_v01.json").write_text(json.dumps(reg, ensure_ascii=False, indent=2) + "\n")
    print("wrote", SIM_PATH, HER2_PATH, CONTRAST_PATH, GATE_PATH)
    print("wrote", str(FIG_BASE) + ".pdf", str(FIG_BASE) + ".png", SOURCE_PATH)
    print("elapsed_seconds", round(time.time() - t0, 3))
    print("EXP008 complete")


if __name__ == "__main__":
    main()
