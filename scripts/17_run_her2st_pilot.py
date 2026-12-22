#!/usr/bin/env python3
# Purpose: Run her2st pilot (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP006: HER2ST real-data feasibility pilot with a pre-registered marker panel."""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import MarginMRF
from marginmrf import marker_score
from marginmrf import boundary_true_from_grid
from marginmrf import estimate_signed_distance, fit_tau_profile

CONFIG_PATH = ROOT / "configs" / "EXP006_config_v01.json"
DATA = ROOT / "data" / "raw" / "HER2ST"
METRICS_PATH = ROOT / "results" / "metrics" / "EXP006_her2st_pilot_metrics.csv"
EVAL_SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP006_her2st_annotated_summary_v01.csv"
TAU_SUMMARY_PATH = ROOT / "results" / "metrics" / "EXP006_her2st_tau_summary_v01.csv"
EXPERIMENT_DIR = ROOT / "experiments" / "EXP006_her2st_pilot"
WARNINGS_PATH = EXPERIMENT_DIR / "EXP006_warnings_v01.csv"
FIG_MAIN = ROOT / "results" / "figures" / "main"
FIG_SOURCE = ROOT / "results" / "figures" / "source_data"

METRIC_COLUMNS = [
    "section_id", "patient_id", "annotated", "n_spots", "spacing_um", "model",
    "tau_profile_um", "tau_v0_um", "n_band", "profile_status",
    "boundary_auc_primary", "tumor_auc_primary",
    "boundary_auc_sensitivity", "tumor_auc_sensitivity",
    "eval_status_primary", "eval_status_sensitivity",
    "n_eval_spots", "primary_positive_n", "primary_boundary_true_n",
    "sensitivity_positive_n", "sensitivity_boundary_true_n",
    "fit_status", "tau_status", "n_genes_used", "panel_genes_found",
    "panel_genes_missing", "s_est_status",
]
EVAL_METRICS = ["boundary_auc_primary", "tumor_auc_primary",
                "boundary_auc_sensitivity", "tumor_auc_sensitivity"]


def _targets(cfg):
    ex_stem = FIG_MAIN / cfg["figure"]["example_name"]
    pa_stem = FIG_MAIN / cfg["figure"]["paired_name"]
    return {
        "metrics": METRICS_PATH,
        "eval_summary": EVAL_SUMMARY_PATH,
        "tau_summary": TAU_SUMMARY_PATH,
        "warnings": WARNINGS_PATH,
        "example_pdf": Path(str(ex_stem) + ".pdf"),
        "example_png": Path(str(ex_stem) + ".png"),
        "example_source": FIG_SOURCE / (cfg["figure"]["example_name"] + "_source_data.csv"),
        "paired_pdf": Path(str(pa_stem) + ".pdf"),
        "paired_png": Path(str(pa_stem) + ".png"),
        "paired_source": FIG_SOURCE / (cfg["figure"]["paired_name"] + "_source_data.csv"),
    }


def _guard_targets(targets):
    collisions = sorted(str(p) for p in targets.values() if p.exists())
    if collisions:
        print("REFUSING to overwrite existing EXP006 output paths:")
        for c in collisions:
            print("  COLLISION:", c)
        raise SystemExit(2)


def _prepare_section(sec, cfg):
    # Read frozen source data or metrics from the project root.
    c = pd.read_csv(DATA / "count-matrices" / (sec + ".tsv.gz"), sep="\t", index_col=0)
    sel = pd.read_csv(DATA / "spot-selections" / (sec + "_selection.tsv.gz"), sep="\t")
    cidx = c.index.astype(str)
    if cidx.duplicated().any():
        raise AssertionError("duplicate count spot ids in " + sec)
    if pd.Index(c.columns.astype(str)).duplicated().any():
        raise AssertionError("duplicate gene names in " + sec)
    skey = sel["x"].astype(str) + "x" + sel["y"].astype(str)
    selected = sel["selected"] == 1
    in_sel = np.asarray(cidx.isin(set(skey[selected])))
    totals = c.sum(axis=1).to_numpy(dtype=float)
    use = in_sel & (totals > 0)
    c2 = c.loc[use]
    used_idx = c2.index.astype(str).to_numpy()
    totals2 = c2.sum(axis=1).to_numpy(dtype=float)
    if len(c2) < 30:
        raise AssertionError("too few spots after filtering in " + sec)
    vals = c2.to_numpy(dtype=np.float64)
    lognorm = np.log1p(vals / totals2[:, None] * float(cfg["preprocessing"]["library_size_target"]))
    if not np.isfinite(lognorm).all():
        raise AssertionError("non-finite log-normalised values in " + sec)
    parts = c2.index.astype(str).str.extract(r"^(\d+)x(\d+)$")
    if parts.isna().any().any():
        raise AssertionError("count index is not x-y grid in " + sec)
    gx = parts[0].astype(float).to_numpy(dtype=float)
    gy = parts[1].astype(float).to_numpy(dtype=int)
    coords = np.column_stack([gx, gy]) * float(cfg["spacing_um"])
    genes = c2.columns.astype(str).to_numpy()
    g2i = {g: i for i, g in enumerate(genes)}
    panel_all = cfg["marker_panel"]["tumor"] + cfg["marker_panel"]["stromal"]
    present = [g for g in panel_all if g in g2i]
    missing = [g for g in panel_all if g not in g2i]
    var = np.var(lognorm, axis=0, ddof=0)
    top = np.argsort(-var, kind="stable")[: int(cfg["preprocessing"]["hvg_top_n"])]
    keep = np.zeros(len(genes), dtype=bool)
    keep[top] = True
    keep[[g2i[g] for g in present]] = True
    X = lognorm[:, keep]
    used_genes = genes[keep]
    t_idx = np.array([int(np.where(used_genes == g)[0][0])
                      for g in cfg["marker_panel"]["tumor"] if g in g2i], dtype=int)
    s_idx = np.array([int(np.where(used_genes == g)[0][0])
                      for g in cfg["marker_panel"]["stromal"] if g in g2i], dtype=int)
    score = marker_score(X, t_idx, s_idx)
    if not np.isfinite(score).all():
        raise AssertionError("non-finite marker score in " + sec)
    return {"X": X, "coords": coords, "score": score, "gx": gx, "gy": gy,
            "used_idx": used_idx, "n_spots": len(c2),
            "n_genes_used": int(keep.sum()),
            "panel_genes_found": int(len(present)),
            "panel_genes_missing": ",".join(missing), "sel": sel}


def _annotate_section(sec, prepared, cfg):
    # Read frozen source data or metrics from the project root.
    m_all = pd.read_csv(DATA / "meta" / (sec + "_labeled_coordinates.tsv"), sep="\t")
    sel = prepared["sel"]
    valid = m_all["x"].notna() & m_all["y"].notna()
    m = m_all.loc[valid].copy()
    mk = m["x"].round(3).astype(str) + "|" + m["y"].round(3).astype(str)
    sk = sel["new_x"].round(3).astype(str) + "|" + sel["new_y"].round(3).astype(str)
    if mk.duplicated().any() or sk.duplicated().any():
        raise AssertionError("duplicate metadata/selection rounded keys in " + sec)
    sm = sel.rename(columns={"x": "grid_x", "y": "grid_y"}).assign(key=sk)
    mm = m.assign(key=mk).merge(sm[["key", "grid_x", "grid_y"]], on="key", how="left")
    mm["idx"] = mm["grid_x"].astype("Int64").astype(str) + "x" + mm["grid_y"].astype("Int64").astype(str)
    mm = mm[mm["idx"].isin(set(prepared["used_idx"]))]
    lmap = dict(zip(mm["idx"], mm["label"]))
    labels = np.array([lmap[i] for i in prepared["used_idx"]])
    primary = labels == "invasive cancer"
    sensitivity = np.isin(labels, ["invasive cancer", "cancer in situ"])
    bp = boundary_true_from_grid(prepared["gx"], prepared["gy"], primary)
    bs = boundary_true_from_grid(prepared["gx"], prepared["gy"], sensitivity)
    return {"labels": labels, "primary": primary, "sensitivity": sensitivity,
            "boundary_primary": bp, "boundary_sensitivity": bs,
            "n_eval_spots": len(labels),
            "primary_positive_n": int(primary.sum()),
            "primary_boundary_true_n": int(bp.sum()),
            "sensitivity_positive_n": int(sensitivity.sum()),
            "sensitivity_boundary_true_n": int(bs.sum())}


def _auc_status(y, score):
    y = np.asarray(y, dtype=bool)
    score = np.asarray(score, dtype=float)
    if len(y) == 0:
        return float("nan"), "no_eval_spots"
    if not np.isfinite(score).all():
        return float("nan"), "nonfinite_score"
    if (not y.any()) or y.all():
        return float("nan"), "single_class_absent"
    # Primary estimand: edge-level ROC-AUC against annotation truth.
    return float(roc_auc_score(y, score)), "ok"


def _evaluate(out, ann):
    b_pri, sb_pri = _auc_status(ann["boundary_primary"], out["boundary_prob"])
    t_pri, st_pri = _auc_status(ann["primary"], out["m_field"])
    b_sen, sb_sen = _auc_status(ann["boundary_sensitivity"], out["boundary_prob"])
    t_sen, st_sen = _auc_status(ann["sensitivity"], out["m_field"])
    status_pri = "ok" if sb_pri == "ok" and st_pri == "ok" else f"boundary={sb_pri};tumor={st_pri}"
    status_sen = "ok" if sb_sen == "ok" and st_sen == "ok" else f"boundary={sb_sen};tumor={st_sen}"
    return {
        "boundary_auc_primary": b_pri, "tumor_auc_primary": t_pri,
        "boundary_auc_sensitivity": b_sen, "tumor_auc_sensitivity": t_sen,
        "eval_status_primary": status_pri, "eval_status_sensitivity": status_sen,
    }


def _empty_row(sec, cfg, model_name, prepared, ann, fit_status):
    row = {c: None for c in METRIC_COLUMNS}
    row.update({
        "section_id": sec, "patient_id": sec[0],
        "annotated": sec in cfg["annotated_section_ids"],
        "n_spots": prepared["n_spots"], "spacing_um": float(cfg["spacing_um"]),
        "model": model_name, "profile_status": "not_run_fit_failed",
        "fit_status": fit_status, "tau_status": None,
        "n_genes_used": prepared.get("n_genes_used"),
        "panel_genes_found": prepared.get("panel_genes_found"),
        "panel_genes_missing": prepared.get("panel_genes_missing"),
        "s_est_status": None,
    })
    if ann is not None:
        row.update({"n_eval_spots": ann["n_eval_spots"],
                    "primary_positive_n": ann["primary_positive_n"],
                    "primary_boundary_true_n": ann["primary_boundary_true_n"],
                    "sensitivity_positive_n": ann["sensitivity_positive_n"],
                    "sensitivity_boundary_true_n": ann["sensitivity_boundary_true_n"]})
    return row


def run_fits(cfg):
    mp = cfg["model_params"]
    rows = []
    examples = {}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for sec in cfg["section_ids"]:
            prepared = _prepare_section(sec, cfg)
            ann = _annotate_section(sec, prepared, cfg) if sec in cfg["annotated_section_ids"] else None
            for model_name in ("anisotropic", "isotropic"):
                try:
                    out = MarginMRF(
                        n_domains=int(mp["n_domains"]),
                        beta0=float(mp["beta0"]),
                        kappa=float(mp["kappa"]),
                        lambda_couple=float(mp["lambda_couple"]),
                        anisotropic=(model_name == "anisotropic"),
                        n_iter=int(mp["n_iter"]), seed=int(mp["seed"])
                    ).fit_predict(prepared["X"], prepared["coords"], prepared["score"])
                    if not np.isfinite(out["boundary_prob"]).all():
                        raise AssertionError("non-finite boundary_prob")
                    if not np.isfinite(out["m_field"]).all():
                        raise AssertionError("non-finite m_field")
                    s_est, s_status = estimate_signed_distance(
                        prepared["coords"], out["m_field"], float(cfg["spacing_um"]))
                    prof = fit_tau_profile(s_est, out["m_field"],
                                           float(cfg["tau_profile"]["s_max_um"]))
                    row = {
                        "section_id": sec, "patient_id": sec[0],
                        "annotated": sec in cfg["annotated_section_ids"],
                        "n_spots": prepared["n_spots"],
                        "spacing_um": float(cfg["spacing_um"]), "model": model_name,
                        "tau_profile_um": float(prof["tau"]),
                        "tau_v0_um": float(out["tau_est_um"]),
                        "n_band": int(out["n_band"]),
                        "profile_status": prof["status"],
                        "fit_status": "ok",
                        "tau_status": out["tau_status"],
                        "n_genes_used": prepared["n_genes_used"],
                        "panel_genes_found": prepared["panel_genes_found"],
                        "panel_genes_missing": prepared["panel_genes_missing"],
                        "s_est_status": s_status,
                        **{k: None for k in (
                            "boundary_auc_primary", "tumor_auc_primary",
                            "boundary_auc_sensitivity", "tumor_auc_sensitivity",
                            "eval_status_primary", "eval_status_sensitivity",
                            "n_eval_spots", "primary_positive_n",
                            "primary_boundary_true_n", "sensitivity_positive_n",
                            "sensitivity_boundary_true_n")},
                    }
                    if ann is not None:
                        row.update(_evaluate(out, ann))
                        row.update({"n_eval_spots": ann["n_eval_spots"],
                                    "primary_positive_n": ann["primary_positive_n"],
                                    "primary_boundary_true_n": ann["primary_boundary_true_n"],
                                    "sensitivity_positive_n": ann["sensitivity_positive_n"],
                                    "sensitivity_boundary_true_n": ann["sensitivity_boundary_true_n"]})
                    rows.append(row)
                    if sec in cfg["annotated_section_ids"]:
                        examples[(sec, model_name)] = {
                            "m_field": out["m_field"], "boundary_prob": out["boundary_prob"]}
                except Exception as exc:
                    print("FIT_FAILURE", sec, model_name, type(exc).__name__, str(exc)[:200])
                    rows.append(_empty_row(sec, cfg, model_name, prepared, ann,
                                           "fit_failed:" + type(exc).__name__))
    counts = Counter((w.category.__name__, str(w.message)) for w in caught)
    print(f"warnings captured: {sum(counts.values())} total")
    cats = Counter()
    for (category, _), n in counts.items():
        cats[category] += n
    print("warnings by category:", dict(sorted(cats.items())))
    print("warnings by category and message:")
    for (category, message), n in sorted(counts.items()):
        print(f"  {n:5d}  {category} | {message}")
    out = pd.DataFrame(rows)
    missing = sorted(set(METRIC_COLUMNS) - set(out.columns))
    extra = sorted(set(out.columns) - set(METRIC_COLUMNS))
    if missing or extra:
        raise AssertionError(f"metric column set mismatch missing={missing} extra={extra}")
    return out[METRIC_COLUMNS], counts, examples


def make_summaries(metrics, cfg):
    annotated = metrics[metrics["annotated"]].copy()
    w = annotated.pivot(index=["section_id"], columns="model", values=EVAL_METRICS)
    rows = []
    for metric in EVAL_METRICS:
        a = annotated[annotated["model"] == "anisotropic"].set_index("section_id")[metric]
        b = annotated[annotated["model"] == "isotropic"].set_index("section_id")[metric]
        both = a.notna() & b.notna()
        nd = (a[both] - b[both]).to_numpy(dtype=float)
        rows.append({
            "metric": metric, "n_sections_total": int(len(a)),
            "n_sections_anisotropic_finite": int(a.notna().sum()),
            "n_sections_isotropic_finite": int(b.notna().sum()),
            "n_sections_paired_finite": int(both.sum()),
            "mean_anisotropic": float(a[both].mean()) if both.any() else float("nan"),
            "mean_isotropic": float(b[both].mean()) if both.any() else float("nan"),
            "mean_difference": float(nd.mean()) if len(nd) else float("nan"),
            "median_difference": float(np.median(nd)) if len(nd) else float("nan"),
            "fraction_positive": float(np.mean(nd > 0)) if len(nd) else float("nan"),
            # Patient-level percentile bootstrap with frozen seed and resample count.
            "inferential_status": "descriptive_only_n8_no_p_no_bootstrap",
        })
    eval_summary = pd.DataFrame(rows)
    taus = []
    for model_name in ("anisotropic", "isotropic"):
        v = metrics.loc[metrics["model"] == model_name, "tau_profile_um"]
        f = v[np.isfinite(v)].to_numpy(dtype=float)
        taus.append({"model": model_name, "n_sections": int(len(v)),
                     "n_finite": int(len(f)),
                     "median_tau_profile_um": float(np.median(f)) if len(f) else float("nan"),
                     "min_tau_profile_um": float(f.min()) if len(f) else float("nan"),
                     "max_tau_profile_um": float(f.max()) if len(f) else float("nan"),
                     "q25_tau_profile_um": float(np.percentile(f, 25)) if len(f) else float("nan"),
                     "q75_tau_profile_um": float(np.percentile(f, 75)) if len(f) else float("nan"),
                     "median_tau_v0_um": float(np.nanmedian(metrics.loc[metrics["model"] == model_name, "tau_v0_um"]))})
    return eval_summary, pd.DataFrame(taus)


def choose_example(metrics, cfg):
    a = metrics[(metrics["annotated"]) & (metrics["model"] == "anisotropic")].copy()
    a = a[np.isfinite(a["boundary_auc_primary"].to_numpy(dtype=float))]
    if len(a) == 0:
        return None
    a = a.sort_values(["boundary_auc_primary", "section_id"]).reset_index(drop=True)
    return str(a.loc[(len(a) - 1) // 2, "section_id"])


def _add_scale_bar(ax, length_um):
    x0 = ax.get_xlim()[0] + 0.58 * (ax.get_xlim()[1] - ax.get_xlim()[0])
    y0 = ax.get_ylim()[0] + 0.88 * (ax.get_ylim()[1] - ax.get_ylim()[0])
    ax.plot([x0, x0 + length_um], [y0, y0], color="black", linewidth=2.6,
            solid_capstyle="butt", path_effects=[pe.withStroke(linewidth=4.5, foreground="white")], zorder=6)
    ax.text(x0 + length_um / 2, y0 + 0.02 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            f"{int(length_um)} um", ha="center", va="bottom", fontsize=7, zorder=7,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.2))


def make_example_figure(metrics, examples, cfg, targets):
    sec = choose_example(metrics, cfg)
    if sec is None:
        raise AssertionError("no annotated section with valid anisotropic boundary AUC")
    prepared = _prepare_section(sec, cfg)
    ann = _annotate_section(sec, prepared, cfg)
    out = examples[(sec, "anisotropic")]
    coords = prepared["coords"]
    xlim = (coords[:, 0].min(), coords[:, 0].max())
    ylim = (coords[:, 1].min(), coords[:, 1].max())
    cats = sorted(set(ann["labels"].tolist()))
    # Okabe-Ito based qualitative colours; add grayscale fallback if >8 categories.
    base = ["#D55E00", "#E69F00", "#0072B2", "#56B4E9", "#009E73", "#CC79A7", "#F0E442", "#999999"]
    cdict = {lab: base[i] for i, lab in enumerate(cats)}
    cvals = np.array([cats.index(l) for l in ann["labels"]])
    cmap = ListedColormap([cdict[c] for c in cats])
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.1), constrained_layout=True)
    for ax, vals, title, cm in [
        (axes[0], cvals, "Pathologist label", cmap),
        (axes[1], out["m_field"], "MarginMRF m_field", "PuOr_r"),
        (axes[2], out["boundary_prob"], "Boundary probability", "magma")]:
        if ax is axes[0]:
            sc = ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=18, cmap=cm,
                            vmin=-0.5, vmax=len(cats) - 0.5, linewidths=0)
            handles = [Line2D([0], [0], marker="o", color="w",
                              markerfacecolor=cdict[c], markersize=8, label=c) for c in cats]
            ax.legend(handles=handles, fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        else:
            sc = ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=18, cmap=cm, linewidths=0)
            fig.colorbar(sc, ax=ax, shrink=0.8)
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.set_xlabel("x (um)")
        ax.set_ylabel("y (um)")
        ax.tick_params(labelsize=7)
        _add_scale_bar(ax, 1000.0)
    aniso = metrics[(metrics["model"] == "anisotropic") & (metrics["section_id"] == sec)].iloc[0]
    fig.suptitle(f"EXP006 HER2ST example (rule-derived median aniso boundary AUC section): {sec}\n"
                 f"anisotropic, marker score; boundary AUC primary={aniso['boundary_auc_primary']:.4f}",
                 fontsize=11)
    fig.savefig(str(targets["example_pdf"]), bbox_inches="tight")
    fig.savefig(str(targets["example_png"]), dpi=300, bbox_inches="tight")
    plt.close(fig)
    src = pd.DataFrame({
        "section_id": sec, "x_um": coords[:, 0], "y_um": coords[:, 1],
        "pathologist_label": ann["labels"],
        "primary_positive": ann["primary"].astype(int),
        "sensitivity_positive": ann["sensitivity"].astype(int),
        "boundary_true_primary": ann["boundary_primary"].astype(int),
        "boundary_true_sensitivity": ann["boundary_sensitivity"].astype(int),
        "m_field": out["m_field"], "boundary_prob": out["boundary_prob"],
    })
    # Write deterministic output table for provenance tracking.
    src.to_csv(targets["example_source"], index=False, float_format="%.12g")
    print("example section:", sec)
    return sec


def make_paired_figure(metrics, cfg, targets):
    a = metrics[(metrics["annotated"]) & (metrics["model"] == "anisotropic")].set_index("section_id")
    b = metrics[(metrics["annotated"]) & (metrics["model"] == "isotropic")].set_index("section_id")
    secs = sorted(a.index.tolist())
    titles = {"boundary_auc_primary": "Boundary AUC: primary label",
              "tumor_auc_primary": "Tumor AUC: primary label",
              "boundary_auc_sensitivity": "Boundary AUC: sensitivity label",
              "tumor_auc_sensitivity": "Tumor AUC: sensitivity label"}
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), constrained_layout=True)
    for ax, metric in zip(axes.ravel(), EVAL_METRICS):
        x = np.arange(len(secs))
        av = a.loc[secs, metric].to_numpy(dtype=float)
        bv = b.loc[secs, metric].to_numpy(dtype=float)
        for i in range(len(secs)):
            ax.plot([x[i], x[i]], [bv[i], av[i]], color="#888888", linewidth=0.9, zorder=1)
        ax.scatter(x, av, color="#0072B2", s=24, zorder=3, label="anisotropic")
        ax.scatter(x, bv, color="#D55E00", s=24, marker="s", zorder=3, label="isotropic")
        ax.set_xticks(x); ax.set_xticklabels(secs, fontsize=8)
        ax.set_title(titles[metric], fontsize=9)
        ax.set_ylabel("AUC")
        ax.grid(alpha=0.25, linewidth=0.5)
    axes[0, 0].legend(fontsize=7)
    fig.suptitle("EXP006 HER2ST annotated sections: paired AUC by model (n=8; descriptive only)",
                 fontsize=11)
    fig.savefig(str(targets["paired_pdf"]), bbox_inches="tight")
    fig.savefig(str(targets["paired_png"]), dpi=300, bbox_inches="tight")
    plt.close(fig)
    src = []
    for sec in secs:
        for metric in EVAL_METRICS:
            src.append({"section_id": sec, "metric": metric,
                        "anisotropic_auc": float(a.loc[sec, metric]),
                        "isotropic_auc": float(b.loc[sec, metric]),
                        "difference_aniso_minus_iso": float(a.loc[sec, metric] - b.loc[sec, metric])})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(src).to_csv(targets["paired_source"], index=False, float_format="%.12g")


def validate_metrics(metrics, cfg):
    if list(metrics.columns) != METRIC_COLUMNS:
        raise AssertionError("metric columns mismatch")
    if len(metrics) != int(cfg["n_fits"]):
        raise AssertionError("metrics row count mismatch")
    keys = ["section_id", "model"]
    if metrics.duplicated(keys).any():
        raise AssertionError("duplicate section x model rows")
    if sorted(metrics["section_id"].unique().tolist()) != sorted(cfg["section_ids"]):
        raise AssertionError("section list mismatch")
    if not metrics["annotated"].isin([True, False]).all():
        raise AssertionError("annotated not boolean")
    an = metrics["annotated"]
    for m in EVAL_METRICS:
        if metrics.loc[~an, m].notna().any():
            raise AssertionError("non-missing evaluation column for unannotated")
    print("validated metrics rows:", len(metrics))
    print("fit_status:", metrics["fit_status"].value_counts(dropna=False).to_dict())
    print("profile_status:", metrics["profile_status"].value_counts(dropna=False).to_dict())
    print("tau_status:", metrics["tau_status"].value_counts(dropna=False).to_dict())
    print("eval status primary:", metrics.loc[an, "eval_status_primary"].value_counts(dropna=False).to_dict())
    print("eval status sensitivity:", metrics.loc[an, "eval_status_sensitivity"].value_counts(dropna=False).to_dict())
    print("n_genes_used range:", int(metrics["n_genes_used"].min()), int(metrics["n_genes_used"].max()))
    print("panel_genes_found unique:", sorted(metrics["panel_genes_found"].dropna().unique().tolist()))
    print("panel_genes_missing:", sorted(metrics["panel_genes_missing"].dropna().unique().tolist()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    if int(cfg["n_fits"]) != len(cfg["section_ids"]) * 2:
        raise AssertionError("n_fits does not match 36 x 2 design")
    targets = _targets(cfg)
    _guard_targets(targets)
    for p in (METRICS_PATH.parent, EXPERIMENT_DIR, FIG_MAIN, FIG_SOURCE):
        p.mkdir(parents=True, exist_ok=True)
    metrics, warning_counts, examples = run_fits(cfg)
    eval_summary, tau_summary = make_summaries(metrics, cfg)
    validate_metrics(metrics, cfg)
    print("eval summary rows", len(eval_summary), "tau summary rows", len(tau_summary))
    print("example candidate:", choose_example(metrics, cfg))
    if args.dry_run:
        print("DRY-RUN complete; no output files written; rows", len(metrics))
        return
    # Write deterministic output table for provenance tracking.
    metrics.to_csv(targets["metrics"], index=False, float_format="%.12g")
    eval_summary.to_csv(targets["eval_summary"], index=False, float_format="%.12g")
    tau_summary.to_csv(targets["tau_summary"], index=False, float_format="%.12g")
    warn_rows = [{"category": c, "message": m, "count": int(n)}
                 for (c, m), n in warning_counts.most_common()]
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(warn_rows, columns=["category", "message", "count"]).to_csv(targets["warnings"], index=False)
    sec = make_example_figure(metrics, examples, cfg, targets)
    make_paired_figure(metrics, cfg, targets)
    print("example section:", sec)
    print("wrote:", ", ".join(str(p.relative_to(ROOT)) for p in targets.values()))
    print(f"elapsed_seconds: {time.time() - t0:.3f}")
    print("EXP006 complete")


if __name__ == "__main__":
    main()
