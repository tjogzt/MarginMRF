#!/usr/bin/env python3
# Purpose: Run external cohort evaluation (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP011 / TASK012: external evaluation outcomes (Stage B), with frozen Stage A inputs.

Reuses EXP008 _edge_scores / aggregate / _q_and_mf / _safe_auc / _safe_ap semantics by
importing scripts/19_run_boundary_score_factorial.py; does not re-derive D/A/P/C.
No winner selection and no outcome-dependent changes."""
from __future__ import annotations

import argparse
import copy
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import normalized_mutual_info_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import MarginMRF
from marginmrf import marker_score

CONFIG_PATH = ROOT / "configs" / "EXP011_config_v01.json"
CFG = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP011_external_evaluation"
CACHE = EXP / "fit_cache"
CANON = ROOT / "data" / "interim" / "external_v01"
COHORTS = CFG["cohorts"]
LABEL_SETS = ["primary", "S1", "S2", "S3"]
Q_SOURCES = CFG["evaluation"]["q_sources"]
EDGE_SCORES = CFG["evaluation"]["edge_scores"]
NODE_AGGS = CFG["evaluation"]["node_aggregations"]
CONTRASTS = [("A-C", "A_affinity_expected", "C_current_product"),
             ("D-C", "D_disagreement", "C_current_product"),
             ("P-D", "P_tumour_state", "D_disagreement"),
             ("A-D", "A_affinity_expected", "D_disagreement")]
HEX_OFFSETS = CFG["coordinates"]["hex_offsets"]


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EXP008 = _load_module("exp008_reference", ROOT / "scripts" / "19_run_boundary_score_factorial.py")
EXP006 = EXP008.exp006


# ---------------------------------------------------------------------------
# Stage A inputs and helpers
# ---------------------------------------------------------------------------
def load_stage_a():
    # Read frozen source data or metrics from the project root.
    cw = pd.read_csv(OUT / "EXP011_label_crosswalk_v02.csv", dtype=str, keep_default_na=False)
    el = pd.read_csv(OUT / "EXP011_eligibility_v01.csv", dtype=str, keep_default_na=False)
    pm = pd.read_csv(OUT / "EXP011_patient_section_map_v02.csv", dtype=str, keep_default_na=False)
    if len(cw) != 73:
        raise AssertionError("crosswalk is not 73 rows")
    for col in ["primary_status", "S1_status", "S2_status", "S3_status"]:
        if cw[col].str.contains("unmapped", case=False, na=False).any():
            raise AssertionError("UNMAPPED remains in " + col)
    maps = {}
    for ls in LABEL_SETS:
        col = "primary_label" if ls == "primary" else ls + "_label"
        m = {}
        for _, r in cw.iterrows():
            v = r[col]
            m[(r["cohort_id"], r["annotation_raw"])] = None if v == "" else int(v)
        maps[ls] = m
    elig_set = {}
    for (cid, sid), grp in el.groupby(["cohort_id", "section_id"]):
        elig_set[(cid, sid)] = set(grp.loc[grp["eligible"] == "yes", "label_set"].tolist())
    return cw, el, pm, maps, elig_set


def stage_a_expected_checks(el, pm):
    b = el[el.cohort_id == "BREAST_Wu2021"]
    c = el[el.cohort_id == "CRC_CMS_Valdeolivas2024"]
    o = el[el.cohort_id == "OSCC_Arora2023"]
    chk = {
        "breast_primary_eligible": int(((b.label_set == "primary") & (b.eligible == "yes")).sum()),
        "breast_primary_ids": sorted(b[(b.label_set == "primary") & (b.eligible == "yes")].section_id.tolist()),
        "breast_S2_eligible": int(((b.label_set == "S2") & (b.eligible == "yes")).sum()),
        "crc_primary_eligible_sections": int(((c.label_set == "primary") & (c.eligible == "yes")).sum()),
        "crc_primary_eligible_patients": int(c[(c.label_set == "primary") & (c.eligible == "yes")].patient_id.nunique()),
        "oscc_primary_eligible": int(((o.label_set == "primary") & (o.eligible == "yes")).sum()),
        "oscc_patients": int(o.patient_id.nunique()),
    }
    ok = (chk["breast_primary_eligible"] == 1 and chk["breast_primary_ids"] == ["CID4535"]
          and chk["breast_S2_eligible"] == 6 and chk["crc_primary_eligible_sections"] == 12
          and chk["crc_primary_eligible_patients"] == 6 and chk["oscc_primary_eligible"] == 12
          and chk["oscc_patients"] == 10)
    if not ok:
        raise AssertionError("Stage A expected checks fail: " + json.dumps(chk))
    return chk


# ---------------------------------------------------------------------------
# External section loading / preprocessing
# ---------------------------------------------------------------------------
def load_spots(cid, sid):
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(CANON / cid / sid / "spots.csv", dtype={"annotation_raw": "str"}, keep_default_na=False)


def load_counts_and_genes(cid, sid):
    z = np.load(CANON / cid / sid / "counts.npz", allow_pickle=False)
    fmt = z["format"].item()
    if isinstance(fmt, bytes):
        fmt = fmt.decode()
    if fmt != "csr":
        raise AssertionError("counts matrix is not csr: " + str(fmt))
    counts = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]),
                               shape=tuple(int(x) for x in z["shape"]))
    # Read frozen source data or metrics from the project root.
    genes = pd.read_csv(CANON / cid / sid / "genes.csv", dtype=str, keep_default_na=False)
    genes["gene_index"] = genes["gene_index"].astype(int)
    genes = genes.sort_values("gene_index").reset_index(drop=True)
    if not np.array_equal(genes["gene_index"].to_numpy(), np.arange(len(genes))):
        raise AssertionError("gene_index is not 0..G-1 for " + cid + " " + sid)
    if genes["gene_symbol"].duplicated().any():
        raise AssertionError("duplicate gene symbols after TASK011 canonicalisation: " + cid + " " + sid)
    return counts, genes


def load_external_prep(cid, sid):
    sp = load_spots(cid, sid)
    counts, genes = load_counts_and_genes(cid, sid)
    if counts.shape[0] != len(sp) or counts.shape[1] != len(genes):
        raise AssertionError("counts shape does not match spots/genes: " + cid + " " + sid)
    fit = sp["fit_included"].astype(int).to_numpy() == 1
    spf = sp.loc[fit].reset_index(drop=True)
    cf = counts[fit]
    lib = np.asarray(cf.sum(axis=1)).ravel().astype(float)
    if len(lib) != len(spf) or not np.isfinite(lib).all() or (lib <= 0).any():
        raise AssertionError("invalid fit library sizes: " + cid + " " + sid)
    if not np.allclose(lib, spf["library_size"].astype(float).to_numpy(), atol=1e-6):
        raise AssertionError("library sizes do not match spots.csv: " + cid + " " + sid)
    n, p = cf.shape
    var = np.empty(p, dtype=float)
    block = 1500
    for st in range(0, p, block):
        en = min(p, st + block)
        b = cf[:, st:en].toarray().astype(np.float64)
        b = np.log1p(b / lib[:, None] * float(CFG["preprocessing"]["library_size_target"]))
        var[st:en] = np.var(b, axis=0, ddof=0)
    if not np.isfinite(var).all():
        raise AssertionError("nonfinite gene variance: " + cid + " " + sid)
    return {"cohort_id": cid, "section_id": sid, "sp": sp, "spf": spf, "counts": cf,
            "genes": genes, "lib": lib, "var": var}


def build_panel_matrix(prep, panel_name):
    panel = CFG["panels"][panel_name]
    tumor_genes = list(panel["tumor"])
    stromal_genes = list(panel["stromal"])
    genes = prep["genes"]["gene_symbol"].astype(str).to_numpy()
    g2i = {g: i for i, g in enumerate(genes)}
    missing = [g for g in tumor_genes + stromal_genes if g not in g2i]
    if missing:
        raise AssertionError("panel genes missing in " + prep["cohort_id"] + " " + prep["section_id"] +
                             " panel " + panel_name + ": " + ",".join(missing))
    topn = int(CFG["preprocessing"]["hvg_top_n"])
    top = np.argsort(-prep["var"], kind="stable")[:topn]
    keep = np.zeros(len(genes), dtype=bool)
    keep[top] = True
    keep[[g2i[g] for g in tumor_genes + stromal_genes]] = True
    cols = np.flatnonzero(keep)
    X = prep["counts"][:, cols].toarray().astype(np.float64)
    X = np.log1p(X / prep["lib"][:, None] * float(CFG["preprocessing"]["library_size_target"]))
    if not np.isfinite(X).all():
        raise AssertionError("nonfinite log-normalised X")
    used_genes = genes[cols]
    u2i = {g: i for i, g in enumerate(used_genes)}
    t_idx = np.array([u2i[g] for g in tumor_genes], dtype=int)
    s_idx = np.array([u2i[g] for g in stromal_genes], dtype=int)
    score = marker_score(X, t_idx, s_idx)
    if not np.isfinite(score).all():
        raise AssertionError("nonfinite marker score")
    coords = np.column_stack([prep["spf"]["x_um"].astype(float).to_numpy(),
                              prep["spf"]["y_um"].astype(float).to_numpy()])
    return {"X": X, "coords": coords, "score": score, "used_genes": used_genes,
            "n_genes_used": int(len(cols)), "panel_genes_found": int(len(tumor_genes + stromal_genes)),
            "panel_genes_missing": ""}


# ---------------------------------------------------------------------------
# Fit cache and fits
# ---------------------------------------------------------------------------
def cache_path(cid, sid, panel_name):
    return CACHE / cid / (sid + "__" + panel_name + ".npz")


def _margin_model(anisotropic):
    p = CFG["model_params"]
    return MarginMRF(n_domains=int(p["n_domains"]), beta0=float(p["beta0"]),
                     kappa=float(p["kappa"]), lambda_couple=float(p["lambda_couple"]),
                     anisotropic=anisotropic, n_iter=int(p["n_iter"]), seed=int(p["seed"]))


def ensure_external_fit(cid, sid, panel_name, prep=None, force=False):
    path = cache_path(cid, sid, panel_name)
    if path.exists() and not force:
        z = np.load(path, allow_pickle=False)
        return {k: z[k] for k in z.files}
    if prep is None:
        prep = load_external_prep(cid, sid)
    built = build_panel_matrix(prep, panel_name)
    t0 = time.time()
    out_a = _margin_model(True).fit_predict(built["X"], built["coords"], built["score"])
    out_i = _margin_model(False).fit_predict(built["X"], built["coords"], built["score"])
    # validate semantics via the reused EXP008 function
    EXP008._q_and_mf(out_a, out_i)
    elapsed = time.time() - t0
    aff = np.asarray(out_a["affinity"], dtype=float)
    ar = float(aff.max() - aff.min())
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + ".tmp.npz")
    np.savez_compressed(tmp,
        q_aniso=np.asarray(out_a["q"], dtype=float), q_iso=np.asarray(out_i["q"], dtype=float),
        q_init=np.asarray(out_a["q_init"], dtype=float), m0=np.asarray(out_a["m0"], dtype=float),
        affinity=aff, m_field_aniso=np.asarray(out_a["m_field"], dtype=float),
        m_field_iso=np.asarray(out_i["m_field"], dtype=float),
        score=np.asarray(built["score"], dtype=float),
        spot_ids=np.asarray(prep["spf"]["spot_id"].astype(str).to_numpy(), dtype=str),
        n_fit_spots=np.array(len(prep["spf"]), dtype=np.int64),
        n_genes_used=np.array(built["n_genes_used"], dtype=np.int64),
        panel_genes_found=np.array(built["panel_genes_found"], dtype=np.int64),
        panel_genes_missing=np.array(built["panel_genes_missing"]),
        affinity_range=np.array(ar, dtype=float),
        affinity_range_zero=np.array(ar <= 0.0, dtype=bool),
        elapsed_sec=np.array(elapsed, dtype=float),
        panel=np.array(panel_name), cohort_id=np.array(cid), section_id=np.array(sid))
    tmp.replace(path)
    print("FIT", cid, sid, panel_name, "n=", len(prep["spf"]), "genes=", built["n_genes_used"],
          "elapsed=", round(elapsed, 1), "s", "aff_range=", round(ar, 6), flush=True)
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}


def all_sections_sorted(el):
    return el[["cohort_id", "section_id"]].drop_duplicates().sort_values(["cohort_id", "section_id"]).itertuples(index=False, name=None)


def external_job_list(el, elig_set):
    jobs = []
    any_sec = {(cid, sid) for (cid, sid), s in elig_set.items() if s}
    for cid, sid in all_sections_sorted(el):
        if (cid, sid) in any_sec:
            jobs.append((cid, sid, "epithelial_primary"))
    for _, r in el[el.cohort_id == "BREAST_Wu2021"].drop_duplicates("section_id").iterrows():
        jobs.append(("BREAST_Wu2021", r.section_id, "breast_erbb2_sensitivity"))
    return jobs


def run_external_fits(el, elig_set):
    jobs = external_job_list(el, elig_set)
    ordered = []
    for cid in COHORTS:
        for sid in sorted(set(j[1] for j in jobs if j[0] == cid)):
            pns = [j[2] for j in jobs if j[0] == cid and j[1] == sid]
            if not pns:
                continue
            prep = load_external_prep(cid, sid)
            for pn in pns:
                ensure_external_fit(cid, sid, pn, prep=prep)
                ordered.append((cid, sid, pn))
    return ordered


def write_fit_manifest(el, pm, elig_set):
    rows = []
    any_sec = {(cid, sid) for (cid, sid), s in elig_set.items() if s}
    primary = pm.set_index(["cohort_id", "section_id"]).to_dict("index")
    for cid, sid in all_sections_sorted(el):
        req = (cid, sid) in any_sec
        rec = {"cohort_id": cid, "section_id": sid, "patient_id": primary[(cid, sid)]["patient_id"],
               "sample_status": primary[(cid, sid)].get("sample_status", ""),
               "panel": "epithelial_primary", "fit_required": "yes" if req else "no",
               "fit_performed": "no", "fit_status": "not_fitted", "n_fit_spots": "",
               "n_genes_used": "", "panel_genes_found": "", "panel_genes_missing": "",
               "affinity_range": "", "affinity_range_zero": "", "elapsed_sec": "",
               "label_sets_eligible": ";".join(sorted(elig_set[(cid, sid)])) if req else "",
               "reason": ""}
        if req:
            z = np.load(cache_path(cid, sid, "epithelial_primary"), allow_pickle=False)
            rec.update(fit_performed="yes", fit_status="fitted",
                       n_fit_spots=int(z["n_fit_spots"]), n_genes_used=int(z["n_genes_used"]),
                       panel_genes_found=int(z["panel_genes_found"]), panel_genes_missing=str(z["panel_genes_missing"].item()),
                       affinity_range=float(z["affinity_range"]), affinity_range_zero=bool(z["affinity_range_zero"]),
                       elapsed_sec=float(z["elapsed_sec"]))
        else:
            rec["reason"] = "no eligible label set; n_pos=0 under all label sets; A798015 NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION"
            rec["label_sets_eligible"] = ""
        rows.append(rec)
    for i in range(6):
        cid, sid = "BREAST_Wu2021", sorted(el[el.cohort_id == "BREAST_Wu2021"].section_id.unique())[i]
        z = np.load(cache_path(cid, sid, "breast_erbb2_sensitivity"), allow_pickle=False)
        rec = {"cohort_id": cid, "section_id": sid, "patient_id": primary[(cid, sid)]["patient_id"],
               "sample_status": primary[(cid, sid)].get("sample_status", ""),
               "panel": "breast_erbb2_sensitivity", "fit_required": "yes", "fit_performed": "yes",
               "fit_status": "fitted", "n_fit_spots": int(z["n_fit_spots"]), "n_genes_used": int(z["n_genes_used"]),
               "panel_genes_found": int(z["panel_genes_found"]), "panel_genes_missing": str(z["panel_genes_missing"].item()),
               "affinity_range": float(z["affinity_range"]), "affinity_range_zero": bool(z["affinity_range_zero"]),
               "elapsed_sec": float(z["elapsed_sec"]),
               "label_sets_eligible": ";".join(sorted(elig_set[(cid, sid)])), "reason": "ERBB2 sensitivity panel fit (all 6 breast sections)"}
        rows.append(rec)
    fm = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    fm.to_csv(OUT / "EXP011_fit_manifest_v01.csv", index=False)
    return fm


# ---------------------------------------------------------------------------
# Hex graph and external metrics
# ---------------------------------------------------------------------------
def build_hex_graph(spf):
    n = len(spf)
    row = spf["array_row"].astype(int).to_numpy()
    col = spf["array_col"].astype(int).to_numpy()
    lut = {}
    for i, (r, c) in enumerate(zip(row.tolist(), col.tolist())):
        if (r, c) in lut:
            raise AssertionError("duplicate array coordinate in fit graph")
        lut[(r, c)] = i
    ui, uj, di, dj = [], [], [], []
    for i, (r, c) in enumerate(zip(row.tolist(), col.tolist())):
        for dr, dc in HEX_OFFSETS:
            j = lut.get((r + dr, c + dc))
            if j is None:
                continue
            di.append(i); dj.append(j)
            if i < j:
                ui.append(i); uj.append(j)
    return (np.asarray(ui, dtype=np.int64), np.asarray(uj, dtype=np.int64),
            np.asarray(di, dtype=np.int64), np.asarray(dj, dtype=np.int64))


def _int_lab(cid, raw_arr, maps, ls):
    m = maps[ls]
    out = np.full(len(raw_arr), -1, dtype=np.int64)
    for i, raw in enumerate(raw_arr):
        v = m.get((cid, str(raw)), None)
        if v is not None:
            out[i] = int(v)
    return out


def _add_metric_row(rows, cid, sid, pid, panel, ls, level, qsrc, escore, agg, y, s,
                    is_baseline="no", affinity_range_zero=False, n_zero_neighbour=np.nan):
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    rows.append({"cohort_id": cid, "section_id": sid, "patient_id": pid, "panel": panel,
                 "label_set": ls, "level": level, "q_source": qsrc, "edge_score": escore,
                 "aggregation": agg, "is_baseline": is_baseline,
                 "n_units": int(len(y)), "positive_n": int(y.sum()),
                 "prevalence": float(y.mean()) if len(y) else np.nan,
                 "auc": float(EXP008._safe_auc(y, s)), "auprc": float(EXP008._safe_ap(y, s)),
                 "affinity_range_zero": bool(affinity_range_zero),
                 "n_zero_neighbour": n_zero_neighbour})


def compute_external_metrics(cw, el, maps, elig_set):
    sm_rows, cal_rows = [], []
    el_lookup = el.set_index(["cohort_id", "section_id", "label_set"]).to_dict("index")
    for cid in COHORTS:
        for sid in sorted(el.loc[el.cohort_id == cid, "section_id"].unique()):
            if not elig_set.get((cid, sid)):
                continue
            sp = load_spots(cid, sid)
            fitmask = sp["fit_included"].astype(int).to_numpy() == 1
            spf = sp.loc[fitmask].reset_index(drop=True)
            n = len(spf)
            ui, uj, di, dj = build_hex_graph(spf)
            for panel_name in ["epithelial_primary"] + (["breast_erbb2_sensitivity"] if cid == "BREAST_Wu2021" else []):
                z = np.load(cache_path(cid, sid, panel_name), allow_pickle=False)
                if list(z["spot_ids"].astype(str)) != list(spf["spot_id"].astype(str)):
                    raise AssertionError("cache spot order mismatch " + cid + " " + sid + " " + panel_name)
                out_a = {"q": z["q_aniso"], "q_init": z["q_init"], "m0": z["m0"],
                         "affinity": z["affinity"], "m_field": z["m_field_aniso"]}
                out_i = {"q": z["q_iso"], "q_init": z["q_init"], "m0": z["m0"],
                         "affinity": z["affinity"], "m_field": z["m_field_iso"]}
                qs, mfs = EXP008._q_and_mf(out_a, out_i)
                aff = np.asarray(z["affinity"]); score = np.asarray(z["score"])
                ar_zero = bool(z["affinity_range_zero"])
                for ls in LABEL_SETS:
                    if ls not in elig_set[(cid, sid)]:
                        continue
                    erow = el_lookup[(cid, sid, ls)]
                    lab = _int_lab(cid, spf["annotation_raw"].astype(str).to_numpy(), maps, ls)
                    valid = lab >= 0
                    if int(valid.sum()) != int(erow["n_labelled"]):
                        raise AssertionError("label alignment mismatch: " + cid + " " + sid + " " + ls)
                    # edge subset: both endpoints labelled
                    em = valid[ui] & valid[uj]
                    ei = ui[em]; ej = uj[em]
                    yedge = lab[ei] != lab[ej]
                    if int(yedge.sum()) != int(erow["n_boundary_edges"]):
                        raise AssertionError("boundary edge count mismatch: " + cid + " " + sid + " " + ls)
                    for qsrc in Q_SOURCES:
                        sc, _ = EXP008._edge_scores(qs[qsrc], aff, mfs[qsrc], ei, ej)
                        for esc in EDGE_SCORES:
                            _add_metric_row(sm_rows, cid, sid, erow["patient_id"], panel_name, ls,
                                            "edge", qsrc, esc, "edge", yedge, sc[esc],
                                            "no", ar_zero)
                    # two pre-specified baselines (edge-level, q_aniso for m_field gradient)
                    _add_metric_row(sm_rows, cid, sid, erow["patient_id"], panel_name, ls, "edge",
                                    "marker_score", "marker_score_gradient", "edge", yedge,
                                    np.abs(score[ei] - score[ej]), "yes", ar_zero)
                    _add_metric_row(sm_rows, cid, sid, erow["patient_id"], panel_name, ls, "edge",
                                    "q_aniso", "m_field_q_aniso_gradient", "edge", yedge,
                                    np.abs(mfs["q_aniso"][ei] - mfs["q_aniso"][ej]), "yes", ar_zero)
                    # node adjacency truth/score restricted to labelled subset
                    mdir = valid[di] & valid[dj]
                    dii = di[mdir]; djj = dj[mdir]
                    nb_count = np.bincount(dii, minlength=n)
                    node_valid = valid & (nb_count > 0)
                    nd_truth = np.zeros(n, dtype=bool)
                    np.logical_or.at(nd_truth, dii, lab[dii] != lab[djj])
                    n_zero = int((valid & (nb_count == 0)).sum())
                    for esc in EDGE_SCORES:
                        sdir, _ = EXP008._edge_scores(qs["q_aniso"], aff, mfs["q_aniso"], dii, djj)
                        for agg in NODE_AGGS:
                            sNode = EXP008.aggregate(agg, dii, n, sdir[esc])
                            _add_metric_row(sm_rows, cid, sid, erow["patient_id"], panel_name, ls,
                                            "node", "q_aniso", esc, agg,
                                            nd_truth[node_valid], sNode[node_valid], "no", ar_zero, n_zero)
                    # calibration / diagnostics
                    n_edge_units = int(len(ei)); n_boundary = int(yedge.sum())
                    nbc = nb_count[valid]
                    nhist = np.bincount(nbc, minlength=int(nbc.max()) + 1) if len(nbc) else np.array([0])
                    cal_rows.append({
                        "cohort_id": cid, "section_id": sid, "patient_id": erow["patient_id"],
                        "panel": panel_name, "label_set": ls,
                        "n_fit_spots": n, "n_labelled": int(valid.sum()),
                        "n_pos": int((lab == 1).sum()), "n_neg": int((lab == 0).sum()),
                        "label_prevalence": float((lab == 1).sum()) / float(valid.sum()),
                        "n_edge_units": n_edge_units, "n_boundary_edges": n_boundary,
                        "boundary_edge_prevalence": float(n_boundary) / float(n_edge_units) if n_edge_units else np.nan,
                        "marker_score_tumour_auc": float(EXP008._safe_auc(lab[valid] == 1, score[valid])),
                        "m_field_q_aniso_tumour_auc": float(EXP008._safe_auc(lab[valid] == 1, mfs["q_aniso"][valid])),
                        "affinity_range": float(aff.max() - aff.min()),
                        "affinity_vector": json.dumps([float(x) for x in aff.tolist()]),
                        "argmax_q_aniso_vs_label_nmi": float(normalized_mutual_info_score(lab[valid], qs["q_aniso"].argmax(1)[valid])),
                        "node_neighbour_count_min": int(nbc.min()) if len(nbc) else np.nan,
                        "node_neighbour_count_median": float(np.median(nbc)) if len(nbc) else np.nan,
                        "node_neighbour_count_max": int(nbc.max()) if len(nbc) else np.nan,
                        "node_neighbour_count_hist": json.dumps({str(k): int(v) for k, v in enumerate(nhist)}),
                        "n_zero_neighbour": n_zero, "n_node_eval_units": int(node_valid.sum()),
                        "affinity_range_zero": ar_zero,
                    })
    sm = pd.DataFrame(sm_rows); cal = pd.DataFrame(cal_rows)
    # Write deterministic output table for provenance tracking.
    sm.to_csv(OUT / "EXP011_section_metrics_v01.csv", index=False)
    cal.to_csv(OUT / "EXP011_calibration_v01.csv", index=False)
    print("SECTION METRICS", len(sm), "rows; calibration", len(cal), "rows", flush=True)
    return sm, cal


# ---------------------------------------------------------------------------
# Patient aggregation / contrasts / cross-cohort ranges
# ---------------------------------------------------------------------------
def build_patient_metrics(sm):
    keys = ["cohort_id", "patient_id", "panel", "label_set", "level", "q_source", "edge_score", "aggregation"]
    rows = []
    for k, g in sm.groupby(keys, sort=True, dropna=False):
        gh = g.sort_values("section_id")
        rows.append({
            "cohort_id": k[0], "patient_id": k[1], "n_sections": int(gh.section_id.nunique()),
            "section_ids": ";".join(gh.section_id.tolist()), "panel": k[2], "label_set": k[3],
            "level": k[4], "q_source": k[5], "edge_score": k[6], "aggregation": k[7],
            "is_baseline": gh.is_baseline.iloc[0],
            "n_units_sum": int(gh.n_units.sum()), "n_units_mean": float(gh.n_units.mean()),
            "positive_n_sum": int(gh.positive_n.sum()), "prevalence_mean": float(gh.prevalence.mean()),
            "auc": float(gh.auc.mean()), "auprc": float(gh.auprc.mean()),
        })
    pm = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    pm.to_csv(OUT / "EXP011_patient_metrics_v01.csv", index=False)
    print("PATIENT METRICS", len(pm), "rows", flush=True)
    return pm


def build_contrasts(pm, el):
    rows = []
    sel = pm[(pm.level == "edge") & (pm.q_source == "q_aniso") & (pm.aggregation == "edge") &
             (pm.edge_score.isin(["D_disagreement", "A_affinity_expected", "P_tumour_state", "C_current_product"]))].copy()
    for (cid, ls, panel), g in sel.groupby(["cohort_id", "label_set", "panel"], sort=True):
        # eligible sections for this cohort/label set/panel
        ne = int(el[(el.cohort_id == cid) & (el.label_set == ls) & (el.eligible == "yes")].shape[0])
        for metric in ["auc", "auprc"]:
            pv = g.pivot(index="patient_id", columns="edge_score", values=metric)
            for cname, a, b in CONTRASTS:
                if a not in pv.columns or b not in pv.columns:
                    continue
                vals = (pv[a] - pv[b]).dropna()
                n = int(len(vals))
                if n == 0:
                    continue
                arr = vals.to_numpy(dtype=float)
                # Fixed random seed for deterministic reproduction.
                rng = np.random.default_rng(int(CFG["evaluation"]["bootstrap"]["seed"]))
                # Patient-level percentile bootstrap with frozen seed and resample count.
                B = int(CFG["evaluation"]["bootstrap"]["resamples"])
                boot = rng.choice(arr, size=(B, n), replace=True).mean(axis=1)
                lo, hi = np.percentile(boot, [2.5, 97.5])
                pvstr = ";".join(pid + ":" + format(float(arr[i]), ".10g") for i, pid in enumerate(vals.index))
                rows.append({
                    "cohort_id": cid, "label_set": ls, "panel": panel, "contrast": cname,
                    "contrast_formula": a + " - " + b, "metric": metric,
                    "n_patients": n, "n_sections": ne,
                    "patient_mean": float(arr.mean()), "patient_median": float(np.median(arr)),
                    "n_positive": int((arr > 0).sum()), "n_negative": int((arr < 0).sum()),
                    "n_zero": int((arr == 0).sum()), "fraction_positive": float((arr > 0).mean()),
                    # Patient-level percentile bootstrap with frozen seed and resample count.
                    "bootstrap_ci_low": float(lo), "bootstrap_ci_high": float(hi),
                    "bootstrap_resamples": B, "bootstrap_seed": 0,
                    "inference_status": ("descriptive_single_patient" if n == 1 else
                                         # Patient-level percentile bootstrap with frozen seed and resample count.
                                         ("descriptive_n_lt_8" if n < 8 else "descriptive_patient_bootstrap")),
                    "patient_values": pvstr,
                })
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP011_contrasts_v01.csv", index=False)
    print("CONTRASTS", len(out), "rows", flush=True)
    return out


def build_cross_cohort_ranges(con):
    rows = []
    c = con[(con.panel == "epithelial_primary") & (con.metric.isin(["auc", "auprc"]))].copy()
    for ls in LABEL_SETS:
        for cname, _, _ in CONTRASTS:
            for metric in ["auc", "auprc"]:
                d = c[(c.label_set == ls) & (c.contrast == cname) & (c.metric == metric)]
                # Explicit pre-specified exclusions: breast primary n=1 never in any range;
                # any single-patient cohort cell is excluded from a range.
                use = []
                for _, r in d.iterrows():
                    if r.cohort_id == "BREAST_Wu2021" and ls == "primary":
                        continue
                    if int(r.n_patients) < 2:
                        continue
                    use.append(r)
                if not use:
                    continue
                vals = [float(r.patient_mean) for r in use]
                incl = ";".join(str(r.cohort_id) + ":" + str(int(r.n_patients)) for r in use)
                rows.append({"label_set": ls, "contrast": cname, "metric": metric,
                             "n_cohorts": len(vals), "cohorts_included": incl,
                             "min_cohort_patient_mean": min(vals), "max_cohort_patient_mean": max(vals),
                             "range": max(vals) - min(vals),
                             "notes": "descriptive range across cohorts; no pooling; breast primary excluded; single-patient cohort cells excluded (n<2)"})
    out = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    out.to_csv(OUT / "EXP011_cross_cohort_ranges_v01.csv", index=False)
    print("CROSS COHORT RANGES", len(out), "rows", flush=True)
    return out


# ---------------------------------------------------------------------------
# HER2ST reference + regression gate
# ---------------------------------------------------------------------------
def her2st_reference():
    cfg8 = json.loads((ROOT / "configs" / "EXP008_config_v01.json").read_text(encoding="utf-8"))
    # assert HER2ST raw files contain all panel genes before fitting
    req = set()
    for pn in ["her2st_original_panel", "epithelial_primary", "breast_erbb2_sensitivity"]:
        req |= set(CFG["panels"][pn]["tumor"] + CFG["panels"][pn]["stromal"])
    for sec in cfg8["annotated_section_ids"]:
        # Read frozen source data or metrics from the project root.
        cols = set(pd.read_csv(ROOT / "data" / "raw" / "HER2ST" / "count-matrices" / (sec + ".tsv.gz"),
                               sep="\t", nrows=0).columns.astype(str))
        miss = sorted(g for g in req if g not in cols)
        if miss:
            raise AssertionError("HER2ST panel gene missing in " + sec + ": " + ",".join(miss))
    panels = {
        "her2st_original_panel": None,
        "epithelial_primary": CFG["panels"]["epithelial_primary"],
        "breast_erbb2_sensitivity": CFG["panels"]["breast_erbb2_sensitivity"],
    }
    frames = []
    for pn, pc in panels.items():
        cfg = copy.deepcopy(cfg8)
        if pc is not None:
            cfg["marker_panel"]["tumor"] = list(pc["tumor"])
            cfg["marker_panel"]["stromal"] = list(pc["stromal"])
        print("HER2ST REFERENCE PANEL", pn, flush=True)
        h = EXP008.build_her2st(cfg)
        h["panel"] = pn
        frames.append(h)
    ref = pd.concat(frames, ignore_index=True)
    ref = ref[["panel"] + [c for c in ref.columns if c != "panel"]]
    # Write deterministic output table for provenance tracking.
    ref.to_csv(OUT / "EXP011_her2st_reference_v01.csv", index=False)
    print("HER2ST REFERENCE ROWS", len(ref), flush=True)
    return ref


def her2st_gate(ref):
    # Read frozen source data or metrics from the project root.
    exp8 = pd.read_csv(ROOT / "results" / "metrics" / "EXP008_her2st_metrics.csv")
    keys = ["section_id", "label_set", "level", "q_source", "edge_score", "aggregation"]
    re = exp8[exp8["level"] == "edge"][keys + ["auc", "auprc", "n_units"]].copy()
    mi = ref[(ref["panel"] == "her2st_original_panel") & (ref["level"] == "edge")][keys + ["auc", "auprc", "n_units"]].copy()
    mm = re.merge(mi, on=keys, how="outer", suffixes=("_ref", "_mine"), indicator=True)
    if len(mm) != len(re) or (mm["_merge"] != "both").any():
        raise AssertionError("HER2ST reference gate key mismatch")
    diff_auc = float(np.max(np.abs(mm["auc_ref"].to_numpy() - mm["auc_mine"].to_numpy())))
    diff_ap = float(np.max(np.abs(mm["auprc_ref"].to_numpy() - mm["auprc_mine"].to_numpy())))
    y = mm[mm["label_set"] == "primary"]
    diff_auc_primary = float(np.max(np.abs(y["auc_ref"].to_numpy() - y["auc_mine"].to_numpy())))
    tol = float(CFG["her2st_reference"]["gate_tolerance"])
    gate = {"passed": bool(diff_auc <= tol and diff_ap <= tol),
            "tolerance": tol,
            "n_compared_edge_rows": int(len(mm)),
            "n_compared_edge_auc_primary_label": int(len(y)),
            "max_abs_diff_auc_all_edge": diff_auc,
            "max_abs_diff_auc_primary_label": diff_auc_primary,
            "max_abs_diff_auprc_all_edge": diff_ap,
            "reference_panel": "her2st_original_panel (EXP008 original 12-gene marker panel: EPCAM,KRT8,KRT18,KRT19,CDH1,ERBB2 + COL1A1,COL3A1,DCN,LUM,ACTA2,PDGFRA)",
            "definition_note": "The external primary panel excludes ERBB2 and adds COL1A2; only EXP008 original-panel rescoring can reproduce EXP008. We therefore gate the original-panel rescoring and separately report external epithelial_primary and breast_erbb2_sensitivity HER2ST reference rescores."}
    (EXP / "EXP011_her2st_gate_v01.json").write_text(json.dumps(gate, indent=2) + "\n")
    print("HER2ST GATE", json.dumps(gate), flush=True)
    if not gate["passed"]:
        raise AssertionError("HER2ST regression gate failed")
    return gate


# ---------------------------------------------------------------------------
# Fallback partition counts (implemented for test; mapping found, so not used)
# ---------------------------------------------------------------------------
def enumerate_unknown_clustering_partitions(n=12):
    from itertools import combinations
    pairings = []
    for q in combinations(range(n), 4):
        a, b, c, d = q
        for p1, p2 in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
            pairings.append(tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2))))))
    triples = list(combinations(range(n), 3))
    return pairings, triples


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage-b", action="store_true", help="run outcome stage (default)")
    ap.add_argument("--her2st-only", action="store_true")
    ap.add_argument("--skip-her2st", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    cw, el, pmap, maps, elig_set = load_stage_a()
    chk = stage_a_expected_checks(el, pmap)
    print("STAGE A CHECKS", json.dumps(chk), flush=True)
    if not args.skip_her2st:
        ref = her2st_reference()
        gate = her2st_gate(ref)
        if args.her2st_only:
            print("HER2ST ONLY DONE", time.time() - t0, flush=True)
            return
    run_external_fits(el, elig_set)
    fm = write_fit_manifest(el, pmap, elig_set)
    sm, cal = compute_external_metrics(cw, el, maps, elig_set)
    pm = build_patient_metrics(sm)
    con = build_contrasts(pm, el)
    rngs = build_cross_cohort_ranges(con)
    # validation summary
    if not np.isfinite(sm["auc"].dropna()).all():
        raise AssertionError("nonfinite AUC in section metrics")
    if not ((sm.loc[sm.edge_score.isin(EDGE_SCORES), "auc"].dropna().between(0, 1)).all()):
        raise AssertionError("AUC outside [0,1]")
    print("DONE", round(time.time() - t0, 1), "s", flush=True)


if __name__ == "__main__":
    main()
