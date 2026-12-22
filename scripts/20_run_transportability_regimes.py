#!/usr/bin/env python3
# Purpose: Run transportability regimes (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP009 — simulation transportability and construct-validity decomposition."""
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF, build_knn_graph
from marginmrf import simulate_exp009, domain_inside_diagnostics, GEOMETRIES, TAUS

CONFIG_PATH = ROOT / "configs" / "EXP009_config_v01.json"
EXP_DIR = ROOT / "experiments" / "EXP009_simulation_transportability"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP009_regime_metrics.csv"
CONTRAST_PATH = ROOT / "results" / "metrics" / "EXP009_primary_contrasts.csv"
CALIB_PATH = ROOT / "results" / "metrics" / "EXP009_calibration_diagnostics.csv"
SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP009_regime_summary_v01.csv"
FIG_BASE = ROOT / "results" / "figures" / "main" / "FigEXP009_simulation_transportability_v01"
SOURCE_PATH = ROOT / "results" / "figures" / "source_data" / "FigEXP009_simulation_transportability_v01_source_data.csv"
SEED = 0
N_BOOT = 10000
CONTRASTS = [("D_minus_C", "D_disagreement", "C_current_product"),
             ("A_minus_C", "A_affinity_expected", "C_current_product"),
             ("P_minus_C", "P_tumour_state", "C_current_product"),
             ("A_minus_D", "A_affinity_expected", "D_disagreement"),
             ("P_minus_D", "P_tumour_state", "D_disagreement")]
EDGE_SCORES = ["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]
Q_SOURCES = ["q_aniso", "q_iso", "q_init"]
Q_ENTROPY_KEYS = ["q_aniso", "q_iso"]


def _load_exp008():
    p = ROOT / "scripts" / "19_run_boundary_score_factorial.py"
    spec = importlib.util.spec_from_file_location("exp008_factorial", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


e8 = _load_exp008()


def grid4_edges(coords, spacing_um):
    """Unordered 4-neighbour grid-adjacent pairs from coordinates only.

    Uses unique coordinate positions rather than absolute rounding, so it is
    correct for offset axes such as -1500..1500 with spacing 200.
    """
    coords = np.asarray(coords, dtype=float)
    ux = np.unique(coords[:, 0]); uy = np.unique(coords[:, 1])
    gx = np.searchsorted(ux, coords[:, 0]); gy = np.searchsorted(uy, coords[:, 1])
    lut = {(int(x), int(y)): k for k, (x, y) in enumerate(zip(gx.tolist(), gy.tolist()))}
    if len(lut) != len(coords):
        raise AssertionError("duplicate coordinate pair")
    ei = []; ej = []
    for k, (x, y) in enumerate(zip(gx.tolist(), gy.tolist())):
        for dx, dy in ((1, 0), (0, 1)):
            j = lut.get((x + dx, y + dy))
            if j is not None:
                ei.append(k); ej.append(j)
    return np.asarray(ei, dtype=np.int64), np.asarray(ej, dtype=np.int64)


def _entropy(q):
    q = np.asarray(q, dtype=float)
    return float(-np.sum(q * np.log(q + 1e-300), axis=1).mean())


def _corr(a, b):
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    if a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


# Patient-level percentile bootstrap with frozen seed and resample count.
def _bootstrap_ci(vals, seed=0, n_boot=N_BOOT):
    vals = np.asarray(vals, dtype=float); n = len(vals)
    # Fixed random seed for deterministic reproduction.
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = vals[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def build_all(cfg):
    metrics_rows = []
    calib_rows = []
    for regime in cfg["regimes"]:
        rid = regime["id"]; fam = regime["family"]; spacing = float(regime["spacing_um"])
        t0 = time.time(); n_ds = 0
        for geom in GEOMETRIES:
            for tau in TAUS:
                for seed in range(10):
                    sim = simulate_exp009(geom, tau, seed, spacing_um=spacing,
                                          domain_mode=regime["domain_mode"],
                                          expression_mode=regime["expression_mode"],
                                          score_mode=regime["score_mode"],
                                          quality_lambda=float(regime["quality_lambda"]),
                                          annotation_mode=regime["annotation_mode"])
                    coords = sim["coords"]; d = sim["d"]; n = len(coords)
                    X = sim["X_obs"]; score = sim["score"]; eval_lab = sim["eval_labels"]
                    exact_lab = d < 0.0
                    out_a = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                                      anisotropic=True, n_iter=40, seed=seed).fit_predict(X, coords, score)
                    out_i = MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6,
                                      anisotropic=False, n_iter=40, seed=seed).fit_predict(X, coords, score)
                    qs, mfs = e8._q_and_mf(out_a, out_i)
                    i6, j6, _ = build_knn_graph(coords, k=6)
                    gi, gj = grid4_edges(coords, spacing)
                    edge_y = eval_lab[gi] != eval_lab[gj]
                    adj_truth = np.zeros(n, dtype=bool)
                    adj_truth[gi[edge_y]] = True; adj_truth[gj[edge_y]] = True
                    dataset_id = f"{geom}_tau{tau}_seed{seed}"
                    aff = np.asarray(out_a["affinity"], dtype=float)
                    q_ent = {k: _entropy(qs[k]) for k in Q_ENTROPY_KEYS}
                    nmi, dom_fracs = domain_inside_diagnostics(sim["domain"], exact_lab)
                    calib_rows.append({
                        "regime": rid, "regime_family": fam, "dataset_id": dataset_id,
                        "geometry": geom, "tau_true_um": float(tau), "seed": int(seed),
                        "spacing_um": spacing, "n_spots": int(n), "n_eval_spots": int(n),
                        "n_grid4_edges": int(len(gi)), "n_positive_grid4_edges": int(edge_y.sum()),
                        "eval_label_prevalence": float(eval_lab.mean()),
                        "boundary_edge_prevalence": float(edge_y.mean()),
                        "label_agreement_with_exact": float(sim["label_agreement"]),
                        "score_corr_mtrue": _corr(score, sim["m_true"]),
                        "score_tumour_auc_exact": e8._safe_auc(exact_lab, score),
                        "score_tumour_auc_eval": e8._safe_auc(eval_lab, score),
                        "mfield_tumour_auc_exact": e8._safe_auc(exact_lab, out_a["m_field"]),
                        "mfield_tumour_auc_eval": e8._safe_auc(eval_lab, out_a["m_field"]),
                        "affinity_range": float(aff.max() - aff.min()),
                        "q_aniso_entropy_mean": q_ent["q_aniso"],
                        "q_iso_entropy_mean": q_ent["q_iso"],
                        "domain_inside_nmi": float(nmi),
                        "domain_inside_frac_0": dom_fracs[0], "domain_inside_frac_1": dom_fracs[1],
                        "domain_inside_frac_2": dom_fracs[2], "domain_inside_frac_3": dom_fracs[3],
                        "n_domains_observed": int(len(np.unique(sim["domain"]))),
                    })
                    for qsrc in Q_SOURCES:
                        qv = qs[qsrc]; mfv = mfs[qsrc]
                        scg, rzg = e8._edge_scores(qv, aff, mfv, gi, gj)
                        sc6, rz6 = e8._edge_scores(qv, aff, mfv, i6, j6)
                        if rzg or rz6:
                            raise AssertionError("zero affinity range: " + rid + " " + dataset_id)
                        for es in EDGE_SCORES:
                            s_edge = scg[es]
                            node_mean = e8.aggregate("mean_k6", i6, n, sc6[es])
                            node_max = e8.aggregate("max_k6", i6, n, sc6[es])
                            metrics_rows.append({
                                "regime": rid, "regime_family": fam, "dataset_id": dataset_id,
                                "geometry": geom, "tau_true_um": float(tau), "seed": int(seed),
                                "spacing_um": spacing, "q_source": qsrc, "edge_score": es,
                                "edge_auc": e8._safe_auc(edge_y, s_edge),
                                "edge_auprc": e8._safe_ap(edge_y, s_edge),
                                "node_adjacency_mean_k6_auc": e8._safe_auc(adj_truth, node_mean),
                                "node_adjacency_mean_k6_auprc": e8._safe_ap(adj_truth, node_mean),
                                "node_adjacency_max_k6_auc": e8._safe_auc(adj_truth, node_max),
                                "node_adjacency_max_k6_auprc": e8._safe_ap(adj_truth, node_max),
                                "n_edges": int(len(gi)), "positive_edges": int(edge_y.sum()),
                                "boundary_edge_prevalence": float(edge_y.mean()),
                                "node_adjacency_positive_n": int(adj_truth.sum()),
                                "node_adjacency_prevalence": float(adj_truth.mean()),
                            })
                    n_ds += 1
        print(f"regime {rid} done: {n_ds} datasets, {time.time()-t0:.1f}s", flush=True)
    return pd.DataFrame(metrics_rows), pd.DataFrame(calib_rows)


def build_contrasts(metrics, cfg):
    m = metrics[(metrics["q_source"] == "q_aniso")].copy()
    wide = m.pivot_table(index=["regime", "dataset_id"], columns="edge_score", values="edge_auc", aggfunc="first")
    meta = m[["regime", "dataset_id", "geometry", "tau_true_um"]].drop_duplicates().set_index(["regime", "dataset_id"])
    base = wide.loc["baseline_oracle_100"]
    rows = []
    for regime in cfg["regimes"]:
        rid = regime["id"]; w = wide.loc[rid]
        for cname, a, b in CONTRASTS:
            diff = (w[a] - w[b])
            base_pair = base[a] - base[b]
            inter = (diff - base_pair.loc[diff.index]) if rid != "baseline_oracle_100" else pd.Series(0.0, index=diff.index)
            dd = diff.to_numpy(); ii = inter.to_numpy(); mm = meta.loc[rid]
            def row(stratum_type, stratum_value, mask):
                vals_d = dd[mask]; vals_i = ii[mask]
                r = {"regime": rid, "regime_family": regime["family"], "contrast": cname,
                     "contrast_def": a + " minus " + b, "metric": "q_aniso_edge_auc",
                     "stratum_type": stratum_type, "stratum_value": stratum_value,
                     "n_pairs": int(mask.sum()),
                     "mean_diff": float(vals_d.mean()) if len(vals_d) else float("nan"),
                     "median_diff": float(np.median(vals_d)) if len(vals_d) else float("nan"),
                     "fraction_positive": float(np.mean(vals_d > 0.0)) if len(vals_d) else float("nan"),
                     "interaction_mean": float(vals_i.mean()) if len(vals_i) else float("nan"),
                     "interaction_median": float(np.median(vals_i)) if len(vals_i) else float("nan"),
                     "interaction_fraction_positive": float(np.mean(vals_i > 0.0)) if len(vals_i) else float("nan"),
                     "ci_low": np.nan, "ci_high": np.nan,
                     "interaction_ci_low": np.nan, "interaction_ci_high": np.nan,
                     # Patient-level percentile bootstrap with frozen seed and resample count.
                     "bootstrap_seed": np.nan, "n_boot": 0}
                return r
            allmask = np.ones(len(diff), dtype=bool)
            r = row("overall", "all", allmask)
            # Patient-level percentile bootstrap with frozen seed and resample count.
            lo, hi = _bootstrap_ci(dd); r["ci_low"] = lo; r["ci_high"] = hi
            ilo, ihi = _bootstrap_ci(ii); r["interaction_ci_low"] = ilo; r["interaction_ci_high"] = ihi
            r["bootstrap_seed"] = 0; r["n_boot"] = N_BOOT
            rows.append(r)
            for stype, col in (("tau", "tau_true_um"), ("geometry", "geometry")):
                for val in sorted(mm[col].unique().tolist()):
                    rows.append(row(stype, str(val), (mm[col].to_numpy() == val)))
    return pd.DataFrame(rows)


def build_summary(metrics, calib, cfg):
    rows = []
    for regime in cfg["regimes"]:
        rid = regime["id"]
        for q in Q_SOURCES:
            d = metrics[(metrics["regime"] == rid) & (metrics["q_source"] == q)]
            r = {"regime": rid, "regime_family": regime["family"], "q_source": q}
            for es in EDGE_SCORES:
                e = d[d["edge_score"] == es]
                r["edge_auc_" + es] = float(e["edge_auc"].mean())
                r["edge_auprc_" + es] = float(e["edge_auprc"].mean())
                r["node_adj_auc_mean_k6_" + es] = float(e["node_adjacency_mean_k6_auc"].mean())
                r["node_adj_auc_max_k6_" + es] = float(e["node_adjacency_max_k6_auc"].mean())
            rows.append(r)
    sumdf = pd.DataFrame(rows)
    cal = calib.groupby("regime").agg(
        calibration_n=("dataset_id", "size"),
        score_corr_mtrue=("score_corr_mtrue", "mean"),
        score_tumour_auc_exact=("score_tumour_auc_exact", "mean"),
        score_tumour_auc_eval=("score_tumour_auc_eval", "mean"),
        mfield_tumour_auc_exact=("mfield_tumour_auc_exact", "mean"),
        mfield_tumour_auc_eval=("mfield_tumour_auc_eval", "mean"),
        eval_label_prevalence=("eval_label_prevalence", "mean"),
        boundary_edge_prevalence=("boundary_edge_prevalence", "mean"),
        label_agreement_with_exact=("label_agreement_with_exact", "mean"),
        affinity_range=("affinity_range", "mean"),
        q_aniso_entropy_mean=("q_aniso_entropy_mean", "mean"),
        q_iso_entropy_mean=("q_iso_entropy_mean", "mean"),
        domain_inside_nmi=("domain_inside_nmi", "mean"),
        n_spots=("n_spots", "mean"),
    ).reset_index()
    return sumdf.merge(cal, on="regime", how="left")


def make_figure(metrics, contrasts, summary, calib):
    fig = plt.figure(figsize=(15.0, 11.0), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0])
    ax_a = fig.add_subplot(gs[0, 0]); ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0]); ax_d = fig.add_subplot(gs[1, 1])
    regimes = list(dict.fromkeys(metrics["regime"].tolist()))
    short = {r: r.replace("_", "\n") for r in regimes}

    # panel a: q_aniso edge AUC for D/A/P/C by regime
    m = metrics[(metrics["q_source"] == "q_aniso") & (metrics["edge_score"] != "C_current_product")]
    # include C? better all four
    m = metrics[(metrics["q_source"] == "q_aniso")]
    piv = m.groupby(["regime", "edge_score"])["edge_auc"].mean().unstack().reindex(index=regimes, columns=EDGE_SCORES)
    im = ax_a.imshow(piv.to_numpy(dtype=float), aspect="auto", cmap="viridis", vmin=0.45, vmax=0.95)
    ax_a.set_xticks(range(4), ["D", "A", "P", "C"]); ax_a.set_yticks(range(len(regimes)), regimes, fontsize=5.5)
    for i in range(len(regimes)):
        for j in range(4):
            ax_a.text(j, i, f"{piv.iloc[i,j]:.2f}", ha="center", va="center", fontsize=5.0,
                      color="white" if piv.iloc[i,j] < 0.74 else "black")
    ax_a.set_title("a  Simulation edge AUC | q_aniso", fontsize=10, loc="left")
    fig.colorbar(im, ax=ax_a, fraction=0.035, pad=0.01)

    # panel b: baseline-referenced interactions D-C and P-D
    cc = contrasts[(contrasts["stratum_type"] == "overall") & (contrasts["contrast"].isin(["D_minus_C", "P_minus_D"]))]
    y = np.arange(len(regimes))
    for k, (c, col, off) in enumerate([("D_minus_C", "#0072B2", -0.17), ("P_minus_D", "#D55E00", 0.17)]):
        d = cc[cc["contrast"] == c].set_index("regime").reindex(regimes)
        ax_b.errorbar(d["interaction_mean"], y + off, xerr=[d["interaction_mean"] - d["interaction_ci_low"], d["interaction_ci_high"] - d["interaction_mean"]],
                      fmt="o", ms=3, color=col, ecolor=col, lw=0.9, capsize=2, label=c.replace("_", " "))
    ax_b.axvline(0, color="grey", lw=0.8)
    ax_b.set_yticks(y, regimes, fontsize=5.5); ax_b.invert_yaxis()
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ax_b.set_xlabel("Interaction vs baseline (AUC; mean, 95% bootstrap CI)")
    ax_b.set_title("b  D−C and P−D interaction vs baseline", fontsize=10, loc="left")
    ax_b.legend(fontsize=6, loc="lower right")

    # panel c: calibration - score corr and mfield AUC by regime
    s = summary[summary["q_source"] == "q_aniso"].set_index("regime").reindex(regimes)
    ax_c.plot(s["score_corr_mtrue"], y, "o-", ms=3, lw=0.8, label="score corr m_true", color="#0072B2")
    ax_c.plot(s["score_tumour_auc_eval"], y, "s-", ms=3, lw=0.8, label="score tumour AUC (eval)", color="#009E73")
    ax_c.plot(s["mfield_tumour_auc_eval"], y, "^-", ms=3, lw=0.8, label="m_field tumour AUC (eval)", color="#D55E00")
    ax_c.set_yticks(y, regimes, fontsize=5.5); ax_c.invert_yaxis()
    ax_c.set_xlabel("Calibration value"); ax_c.set_xlim(0.0, 1.05)
    ax_c.set_title("c  Calibration diagnostics", fontsize=10, loc="left"); ax_c.legend(fontsize=6, loc="lower left")

    # panel d: D-C contrast by regime and tau
    dc = contrasts[(contrasts["contrast"] == "D_minus_C") & (contrasts["stratum_type"] == "tau")]
    taus = [25, 75, 150, 300]
    mat = dc.pivot_table(index="regime", columns="stratum_value", values="mean_diff", aggfunc="first").reindex(index=regimes, columns=[str(x) for x in taus])
    im2 = ax_d.imshow(mat.to_numpy(dtype=float), aspect="auto", cmap="RdBu_r", vmin=-0.4, vmax=0.4)
    ax_d.set_xticks(range(4), [str(x) for x in taus]); ax_d.set_yticks(range(len(regimes)), regimes, fontsize=5.5)
    for i in range(len(regimes)):
        for j in range(4):
            ax_d.text(j, i, f"{mat.iloc[i,j]:+.2f}", ha="center", va="center", fontsize=5.0,
                      color="white" if abs(mat.iloc[i,j]) > 0.27 else "black")
    ax_d.set_title("d  D−C paired AUC difference by tau", fontsize=10, loc="left")
    fig.colorbar(im2, ax=ax_d, fraction=0.035, pad=0.01)
    fig.suptitle("EXP009 simulation transportability and construct-validity decomposition", fontsize=12)
    fig.savefig(str(FIG_BASE) + ".pdf", bbox_inches="tight")
    fig.savefig(str(FIG_BASE) + ".png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_source_data(metrics, contrasts, summary, calib):
    recs = []
    m = metrics[metrics["q_source"] == "q_aniso"]
    for (reg, es), g in m.groupby(["regime", "edge_score"]):
        recs.append({"panel": "a", "record_type": "regime_edge_auc", "regime": reg, "edge_score": es,
                     "contrast": "", "stratum_type": "", "stratum_value": "", "value": float(g["edge_auc"].mean()),
                     "aux1": float(g["edge_auprc"].mean()), "aux2": "", "aux3": ""})
    cc = contrasts[(contrasts["stratum_type"] == "overall") & (contrasts["contrast"].isin(["D_minus_C", "P_minus_D"]))]
    for r in cc.itertuples(index=False):
        recs.append({"panel": "b", "record_type": "contrast_interaction", "regime": r.regime, "edge_score": "",
                     "contrast": r.contrast, "stratum_type": "overall", "stratum_value": "all",
                     "value": r.interaction_mean, "aux1": r.interaction_ci_low, "aux2": r.interaction_ci_high, "aux3": r.mean_diff})
    s = summary[summary["q_source"] == "q_aniso"]
    for r in s.itertuples(index=False):
        recs.append({"panel": "c", "record_type": "calibration", "regime": r.regime, "edge_score": "",
                     "contrast": "", "stratum_type": "", "stratum_value": "",
                     "value": r.score_corr_mtrue, "aux1": r.score_tumour_auc_eval, "aux2": r.mfield_tumour_auc_eval, "aux3": ""})
    dc = contrasts[(contrasts["contrast"] == "D_minus_C") & (contrasts["stratum_type"] == "tau")]
    for r in dc.itertuples(index=False):
        recs.append({"panel": "d", "record_type": "D_minus_C_by_tau", "regime": r.regime, "edge_score": "",
                     "contrast": "D_minus_C", "stratum_type": "tau", "stratum_value": r.stratum_value,
                     "value": r.mean_diff, "aux1": r.median_diff, "aux2": r.fraction_positive, "aux3": r.interaction_mean})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(recs).to_csv(SOURCE_PATH, index=False, float_format="%.12g")


def validate(metrics, calib, contrasts, cfg):
    nreg = len(cfg["regimes"])
    assert len(metrics) == nreg * 120 * 3 * 4, len(metrics)
    assert len(calib) == nreg * 120, len(calib)
    assert len(contrasts) == nreg * 5 * (1 + 4 + 3), len(contrasts)
    for c in ("edge_auc", "edge_auprc", "node_adjacency_mean_k6_auc", "node_adjacency_mean_k6_auprc",
              "node_adjacency_max_k6_auc", "node_adjacency_max_k6_auprc"):
        if not np.isfinite(metrics[c]).all():
            raise AssertionError("nonfinite metric " + c)
    if not np.isfinite(calib[["score_corr_mtrue", "score_tumour_auc_exact", "score_tumour_auc_eval",
                               "mfield_tumour_auc_exact", "mfield_tumour_auc_eval", "affinity_range",
                               "q_aniso_entropy_mean", "domain_inside_nmi"]].to_numpy()).all():
        raise AssertionError("nonfinite calibration")
    print("VALIDATION OK metrics", len(metrics), "calib", len(calib), "contrasts", len(contrasts))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--dry-run", action="store_true"); args = ap.parse_args()
    t0 = time.time(); cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    for p in (EXP_DIR, METRICS_PATH.parent, FIG_BASE.parent, SOURCE_PATH.parent):
        p.mkdir(parents=True, exist_ok=True)
    metrics, calib = build_all(cfg)
    contrasts = build_contrasts(metrics, cfg)
    summary = build_summary(metrics, calib, cfg)
    validate(metrics, calib, contrasts, cfg)
    if args.dry_run:
        print("DRY-RUN complete", len(metrics), len(calib), len(contrasts)); return
    # Write deterministic output table for provenance tracking.
    metrics.to_csv(METRICS_PATH, index=False, float_format="%.12g")
    calib.to_csv(CALIB_PATH, index=False, float_format="%.12g")
    contrasts.to_csv(CONTRAST_PATH, index=False, float_format="%.12g")
    # Write deterministic output table for provenance tracking.
    summary.to_csv(SUMMARY_PATH, index=False, float_format="%.12g")
    make_figure(metrics, contrasts, summary, calib)
    make_source_data(metrics, contrasts, summary, calib)
    print("wrote", METRICS_PATH, CALIB_PATH, CONTRAST_PATH, SUMMARY_PATH)
    print("wrote", str(FIG_BASE) + ".pdf", str(FIG_BASE) + ".png", SOURCE_PATH)
    print("elapsed_seconds", round(time.time() - t0, 3)); print("EXP009 complete")


if __name__ == "__main__":
    main()
