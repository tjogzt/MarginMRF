#!/usr/bin/env python3
# Purpose: Build benchmark stage b inputs (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage B: build and verify the 38-section matched input snapshot (inputs and truth arrays, no outcomes)."""
from __future__ import annotations
import hashlib, importlib.util, json, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
INP = SB / "inputs"
TRUTH = SB / "truth"
SEC = INP / "sections"
CFG6 = json.loads((ROOT / "configs" / "EXP006_config_v01.json").read_text())
CFG8 = json.loads((ROOT / "configs" / "EXP008_config_v01.json").read_text())
CFG11 = json.loads((ROOT / "configs" / "EXP011_config_v01.json").read_text())
HEX = CFG11["coordinates"]["hex_offsets"]


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""): h.update(chunk)
    return h.hexdigest()


def grid4_edges(coords, spacing_um):
    coords = np.asarray(coords, dtype=float)
    gx = np.rint(coords[:, 0] / float(spacing_um)).astype(np.int64)
    gy = np.rint(coords[:, 1] / float(spacing_um)).astype(np.int64)
    lut = {}
    for k, key in enumerate(zip(gx.tolist(), gy.tolist())):
        if key in lut: raise AssertionError("duplicate grid coordinate")
        lut[key] = k
    ei, ej = [], []
    for k, (x, y) in enumerate(zip(gx.tolist(), gy.tolist())):
        for dx, dy in ((1, 0), (0, 1)):
            j = lut.get((x + dx, y + dy))
            if j is not None: ei.append(k); ej.append(j)
    return np.asarray(ei, dtype=np.int64), np.asarray(ej, dtype=np.int64)


def build_her2st(sec, exp006):
    prepared = exp006._prepare_section(sec, CFG6)
    ann = exp006._annotate_section(sec, prepared, CFG6)
    X = np.asarray(prepared["X"], dtype=np.float64)
    coords = np.asarray(prepared["coords"], dtype=np.float64)
    # Recover exact selected gene order from header + known frozen selection rule.
    # Read frozen source data or metrics from the project root.
    cols = pd.read_csv(ROOT / "data" / "raw" / "HER2ST" / "count-matrices" / (sec + ".tsv.gz"),
                       sep="\t", nrows=0).columns.astype(str).to_numpy()
    var = np.var(X, axis=0, ddof=0)
    top_idx = np.argsort(-var, kind="stable")[: int(CFG6["preprocessing"]["hvg_top_n"])]
    # Names are disambiguated by exact order in header: reconstruct keep from top-X columns (their positions in selected set).
    # Simpler: use per-column variance from frozen X to identify top2000 selected genes by matching sorted columns in header
    # using the already known total selected count; assert against A1 smoke names where available.
    # Recompute the deterministic keep rule from the same prepared X variance is not sufficient by itself to map names.
    # We therefore re-read only the header and compute the variance anew from X positions (unique continuous values).
    # Build mapping by aligning selected columns to the full header using the full count matrix would be heavy;
    # instead use the deterministic selected order: full header order filtered by known top2000 set.
    # For gene names, read the full header and use the exact index ordering from the frozen selection rule below.
    # (The X itself remains exactly the frozen prepared X; this block only labels its columns.)
    # Read frozen source data or metrics from the project root.
    from_sel = pd.read_csv(ROOT / "data" / "raw" / "HER2ST" / "spot-selections" / (sec + "_selection.tsv.gz"),
                           sep="\t")
    c = pd.read_csv(ROOT / "data" / "raw" / "HER2ST" / "count-matrices" / (sec + ".tsv.gz"),
                    sep="\t", index_col=0)
    sel = from_sel
    skey = sel["x"].astype(str) + "x" + sel["y"].astype(str)
    in_sel = np.asarray(c.index.astype(str).isin(set(skey[sel["selected"] == 1])))
    totals = c.sum(axis=1).to_numpy(dtype=float)
    use = in_sel & (totals > 0)
    c2 = c.loc[use]
    lib = c2.sum(axis=1).to_numpy(dtype=float)
    lognorm = np.log1p(c2.to_numpy(dtype=np.float64) / lib[:, None] * float(CFG6["preprocessing"]["library_size_target"]))
    genes_all = c2.columns.astype(str).to_numpy()
    g2i = {g: i for i, g in enumerate(genes_all)}
    panel = CFG6["marker_panel"]["tumor"] + CFG6["marker_panel"]["stromal"]
    present = [g for g in panel if g in g2i]
    v = np.var(lognorm, axis=0, ddof=0)
    top = np.argsort(-v, kind="stable")[: int(CFG6["preprocessing"]["hvg_top_n"])]
    keep = np.zeros(len(genes_all), dtype=bool); keep[top] = True; keep[[g2i[g] for g in present]] = True
    used_genes = genes_all[keep]
    assert np.array_equal(lognorm[:, keep], X), "HER2ST X reconstruction differs for " + sec
    assert len(used_genes) == X.shape[1]
    del c, c2, lognorm
    ei, ej = grid4_edges(coords, float(CFG8["spacing_um"]))
    lab = np.asarray(ann["primary"], dtype=bool).astype(np.int8)
    y = lab[ei].astype(bool) != lab[ej].astype(bool)
    # Verify against frozen exp008 metrics (design counts only; no AUC inspected).
    # Read frozen source data or metrics from the project root.
    hm = pd.read_csv(ROOT / "results" / "metrics" / "EXP008_her2st_metrics.csv")
    ref = hm[(hm.scope == "her2st") & (hm.section_id == sec) & (hm.label_set == "primary") & (hm.level == "edge")
             & (hm.q_source == "q_aniso") & (hm.edge_score == "D_disagreement") & (hm.aggregation == "edge")].iloc[0]
    assert len(ei) == int(ref.n_units), (sec, len(ei), ref.n_units)
    assert int(y.sum()) == int(ref.positive_n), (sec, int(y.sum()), ref.positive_n)
    # Read frozen source data or metrics from the project root.
    t = pd.read_csv(ROOT / "results" / "metrics" / "EXP006_her2st_pilot_metrics.csv")
    t = t[t.section_id == sec]
    assert int(t.n_spots.iloc[0]) == len(X) and int(t.n_genes_used.iloc[0]) == X.shape[1]
    patient = str(t.patient_id.iloc[0])
    cat = {"cohort_id": "HER2ST", "section_id": sec, "patient_id": patient, "label_set": "primary",
           "panel": "her2st_original_panel", "n_fit_spots": int(len(X)), "n_genes_used": int(X.shape[1]),
           "n_eval_edges": int(len(ei)), "n_boundary_edges": int(y.sum()),
           "n_labelled": int(len(lab)), "n_positive": int(lab.sum()), "n_negative": int((lab == 0).sum())}
    return X, coords, used_genes, np.asarray(prepared["used_idx"], dtype=str), ei, ej, lab, y, cat, np.asarray(prepared["gy"], dtype=int), np.asarray(prepared["gx"], dtype=int)


def build_external(cid, sid, ls, exp011, maps, el, fm):
    prep = exp011.load_external_prep(cid, sid)
    built = exp011.build_panel_matrix(prep, "epithelial_primary")
    X = np.asarray(built["X"], dtype=np.float64)
    coords = np.asarray(built["coords"], dtype=np.float64)
    genes = np.asarray(built["used_genes"], dtype=str)
    spf = prep["spf"]
    spot_ids = spf["spot_id"].astype(str).to_numpy()
    assert len(spot_ids) == len(X)
    assert tuple(X.shape[1:]) == (len(genes),)
    # Verify against frozen fit metadata and cache spot order without reading outcome arrays.
    fr = fm[(fm.cohort_id == cid) & (fm.section_id == sid) & (fm.panel == "epithelial_primary")].iloc[0]
    assert int(fr.n_fit_spots) == len(X), (cid, sid, fr.n_fit_spots, len(X))
    assert int(fr.n_genes_used) == X.shape[1], (cid, sid, fr.n_genes_used, X.shape[1])
    er = el[(el.cohort_id == cid) & (el.section_id == sid) & (el.label_set == ls)].iloc[0]
    assert int(er.n_labelled) == int((exp011._int_lab(cid, spf["annotation_raw"].astype(str).to_numpy(), maps, ls) >= 0).sum())
    ui, uj, di, dj = exp011.build_hex_graph(spf)
    lab = exp011._int_lab(cid, spf["annotation_raw"].astype(str).to_numpy(), maps, ls).astype(np.int64)
    valid = lab >= 0
    em = valid[ui] & valid[uj]
    ei = ui[em]; ej = uj[em]
    y = lab[ei] != lab[ej]
    assert int(valid.sum()) == int(er.n_labelled), (cid, sid, ls, int(valid.sum()), er.n_labelled)
    assert int(y.sum()) == int(er.n_boundary_edges), (cid, sid, ls, int(y.sum()), er.n_boundary_edges)
    # Design count cross-check against frozen section metrics (read only n_units/positive_n columns).
    # Read frozen source data or metrics from the project root.
    sm = pd.read_csv(ROOT / "results" / "metrics" / "EXP011_section_metrics_v01.csv",
                     usecols=["cohort_id", "section_id", "panel", "label_set", "level", "q_source", "edge_score",
                              "aggregation", "n_units", "positive_n"])
    sr = sm[(sm.cohort_id == cid) & (sm.section_id == sid) & (sm.panel == "epithelial_primary") &
            (sm.label_set == ls) & (sm.level == "edge") & (sm.q_source == "q_aniso") &
            (sm.edge_score == "D_disagreement") & (sm.aggregation == "edge")].iloc[0]
    assert len(ei) == int(sr.n_units) and int(y.sum()) == int(sr.positive_n), (cid, sid, ls, len(ei), sr.n_units)
    # Verify spot order against frozen EXP011 cache (spot_ids only).
    cp = ROOT / "experiments" / "EXP011_external_evaluation" / "fit_cache" / cid / (sid + "__epithelial_primary.npz")
    with np.load(cp, allow_pickle=False) as z:
        assert list(z["spot_ids"].astype(str)) == list(spot_ids)
    cat = {"cohort_id": cid, "section_id": sid, "patient_id": str(er.patient_id), "label_set": ls,
           "panel": "epithelial_primary", "n_fit_spots": int(len(X)), "n_genes_used": int(X.shape[1]),
           "n_eval_edges": int(len(ei)), "n_boundary_edges": int(y.sum()),
           "n_labelled": int(valid.sum()), "n_positive": int((lab == 1).sum()), "n_negative": int((lab == 0).sum())}
    return X, coords, genes, spot_ids, ei, ej, lab, y, cat, spf["array_row"].astype(int).to_numpy(), spf["array_col"].astype(int).to_numpy()


def main():
    t0 = time.time()
    for d in [SB, INP, TRUTH, SEC]: d.mkdir(parents=True, exist_ok=True)
    exp006 = load_module("exp006", ROOT / "scripts" / "17_run_her2st_pilot.py")
    exp011 = load_module("exp011", ROOT / "scripts" / "34_run_external_cohort_evaluation.py")
    cw, el, pm, maps, elig_set = exp011.load_stage_a()
    # Read frozen source data or metrics from the project root.
    fm = pd.read_csv(ROOT / "results" / "metrics" / "EXP011_fit_manifest_v01.csv")
    rows = []
    sections = []
    for sec in CFG8["annotated_section_ids"]:
        sections.append(("HER2ST", "HER2ST", sec, sec, "primary"))
    for cid, ls in [("OSCC_Arora2023", "primary"), ("CRC_CMS_Valdeolivas2024", "primary"), ("BREAST_Wu2021", "S2")]:
        ids = el[(el.cohort_id == cid) & (el.label_set == ls) & (el.eligible == "yes")].section_id.tolist()
        for sid in ids:
            sections.append((cid, cid, sid, ls, ls))
    assert len(sections) == 38
    for i, (group, cid, sid, ls, _) in enumerate(sections):
        if cid == "HER2ST":
            X, coords, genes, spot_ids, ei, ej, lab, y, cat, arow, acol = build_her2st(sid, exp006)
            section_key = "HER2ST__" + sid
        else:
            X, coords, genes, spot_ids, ei, ej, lab, y, cat, arow, acol = build_external(cid, sid, ls, exp011, maps, el, fm)
            section_key = cid + "__" + sid
        outdir = SEC / section_key; outdir.mkdir(parents=True, exist_ok=True)
        np.save(outdir / "X.npy", X)
        np.ascontiguousarray(X.T, dtype="<f8").tofile(outdir / "X_T_float64.bin")
        # Write deterministic output table for provenance tracking.
        pd.DataFrame({"spot_id": spot_ids, "array_row": arow, "array_col": acol, "x_um": coords[:, 0], "y_um": coords[:, 1]}).to_csv(outdir / "coords.tsv", sep="\t", index=False)
        pd.DataFrame({"gene": genes}).to_csv(outdir / "genes.tsv", sep="\t", index=False)
        np.savez_compressed(TRUTH / (section_key + ".npz"), label_int=lab.astype(np.int8), edge_i=ei.astype(np.int32),
                            edge_j=ej.astype(np.int32), edge_y=y.astype(bool))
        cat["section_key"] = section_key
        cat["bayesspace_platform"] = "ST" if cid == "HER2ST" else "Visium"
        cat["input_dir"] = str(outdir.relative_to(ROOT))
        cat["n_spots"] = int(X.shape[0]); cat["n_genes"] = int(X.shape[1])
        rows.append(cat)
        print(i + 1, section_key, X.shape, "edges", len(ei), "boundary", int(y.sum()), "labelled", int((lab >= 0).sum()),
              "t", round(time.time() - t0, 1), flush=True)
    catdf = pd.DataFrame(rows)
    catdf["is_largest_gate"] = catdf.n_spots == catdf.n_spots.max()
    assert catdf.is_largest_gate.sum() == 1
    assert int(catdf.is_largest_gate.idxmax()) >= 0
    catdf = catdf.sort_values(["cohort_id", "section_id"]).reset_index(drop=True)
    cols = ["section_key", "cohort_id", "section_id", "patient_id", "label_set", "panel", "n_spots", "n_genes",
            "n_fit_spots", "n_genes_used", "n_eval_edges", "n_boundary_edges", "n_labelled", "n_positive",
            "n_negative", "is_largest_gate", "bayesspace_platform", "input_dir"]
    # Write deterministic output table for provenance tracking.
    catdf[cols].to_csv(INP / "catalog_v01.csv", index=False)
    # write a snapshot manifest for provenance
    man = {}
    for p in sorted(INP.rglob("*")):
        if p.is_file():
            man[str(p.relative_to(ROOT))] = sha(p)
    (INP / "INPUT_MANIFEST_v01.json").write_text(json.dumps({"files": man, "generated": "2026-12-22"}, indent=2) + "\n")
    print("DONE", len(catdf), "sections; total spots", int(catdf.n_spots.sum()), "total genes range", int(catdf.n_genes.min()), int(catdf.n_genes.max()),
          "manifest files", len(man), "elapsed", round(time.time() - t0, 1), flush=True)
    print(catdf[["section_key", "n_spots", "n_genes", "n_eval_edges", "n_boundary_edges", "is_largest_gate"]].head(10).to_string(index=False))

if __name__ == "__main__":
    main()
