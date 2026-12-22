#!/usr/bin/env python3
# Purpose: Ingest external cohorts (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 / EXP010: approved external download ingestion and pre-outcome QC.

Canonical inputs are read from downloaded raw files, with selective extraction
under data/interim/external_v01. No model is fitted, no marker score is
computed and no edge outcome/AUC/AUPRC is computed here.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import zipfile
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / "configs" / "EXP010_config_v01.json"
MANIFEST_PATH = ROOT / "results" / "metrics" / "TASK010_download_manifest.csv"
OUT_DIR = ROOT / "results" / "metrics"
EXP_DIR = ROOT / "experiments" / "EXP010_external_ingestion_qc"
RAW_ROOT = ROOT / "data" / "raw"
INTERIM_ROOT = ROOT / "data" / "interim" / "external_v01"

COHORTS = ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"]
HEX_OFFSETS = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]
VISIUM_X_FACTOR = 50.0
VISIUM_Y_FACTOR = 50.0 * math.sqrt(3.0)
ELIG = {"min_primary_labelled_spots": 100, "min_tumour_spots": 20, "min_non_tumour_spots": 20, "min_primary_boundary_edges": 10}
DOWNLOAD_LOG_COLS = ["cohort_id", "manifest_file_name", "downloaded_file_name", "source_url", "expected_bytes", "actual_bytes", "size_match", "sha256", "source_md5", "md5_match", "download_started", "download_finished", "local_path", "status", "notes"]
INVENTORY_COLS = ["cohort_id", "archive_file", "member_path", "member_bytes", "member_type", "extracted", "extracted_path", "member_sha256", "extraction_reason"]
PATIENT_COLS = ["cohort_id", "patient_id", "section_id", "source_sample_name", "mapping_source", "mapping_status", "notes"]
VOCAB_COLS = ["cohort_id", "annotation_raw", "annotation_norm", "n_spots", "n_sections", "primary_label", "mapping_status", "protocol_basis"]
QC_COLS = ["cohort_id", "patient_id", "section_id", "mapping_status", "n_count_spots", "n_coordinate_spots", "n_annotation_spots", "n_fit_spots", "n_zero_library", "n_primary_labelled", "n_tumour", "n_non_tumour", "n_excluded_category", "n_unmapped_category", "n_unannotated", "n_boundary_edges_primary", "mean_hex_degree_fit", "n_genes", "n_duplicate_gene_symbols_collapsed", "panel_genes_present", "panel_genes_missing", "library_size_median", "library_size_iqr", "eligible_primary", "ineligibility_reason"]
SPOT_COLS = ["cohort_id", "patient_id", "section_id", "spot_id", "barcode", "array_row", "array_col", "x_um", "y_um", "in_tissue", "library_size", "annotation_raw", "annotation_norm", "primary_label", "mapping_status", "fit_included", "exclusion_reason"]
GENE_COLS = ["gene_index", "gene_symbol", "source_feature_id"]


def load_cfg():
    return json.loads(CONFIG_PATH.read_text())


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_manifest_rows(rows, expected_rows=20, expected_total=4486789716):
    """Raise ValueError unless rows are all approved and match count/byte total."""
    if len(rows) != expected_rows:
        raise ValueError(f"manifest must have {expected_rows} rows, got {len(rows)}")
    for r in rows:
        if r.get("approval_status") != "APPROVED":
            raise ValueError("manifest contains non-approved row: " + str(r.get("file_name")))
    total = sum(int(r["file_size"]) for r in rows)
    if total != expected_total:
        raise ValueError(f"manifest byte total {total} != {expected_total}")
    return total


def load_manifest():
    rows = list(csv.DictReader(open(MANIFEST_PATH, newline="")))
    validate_manifest_rows(rows)
    if sum(int(r["file_size"]) for r in rows if r["cohort_id"] == "OSCC_Arora2023") != 2826312726:
        raise ValueError("OSCC approved total mismatch")
    return rows


def safe_extract_path(dest_root, member_name):
    """Return a path inside dest_root or raise on absolute/traversal names."""
    if not isinstance(member_name, str) or "\\x00" in member_name:
        raise ValueError("invalid archive member name")
    norm = member_name.replace("\\", "/")
    p = PurePosixPath(norm)
    if p.is_absolute() or (p.parts and ":" in p.parts[0]):
        raise ValueError(f"absolute archive member path rejected: {member_name}")
    if any(part == ".." for part in p.parts):
        raise ValueError(f"path traversal rejected: {member_name}")
    dest = (Path(dest_root) / Path(*p.parts)).resolve()
    root = Path(dest_root).resolve()
    if dest != root and root not in dest.parents:
        raise ValueError(f"archive member escapes destination: {member_name}")
    return dest


def visium_xy(array_row, array_col):
    """Frozen amendment01 Visium coordinate transform (microns)."""
    return (float(array_col) * VISIUM_X_FACTOR, float(array_row) * VISIUM_Y_FACTOR)


def hex_neighbors(array_row, array_col):
    return [(int(array_row) + dr, int(array_col) + dc) for dr, dc in HEX_OFFSETS]


def normalize_annotation(raw):
    if raw is None:
        return ""
    return str(raw).strip().lower()


def classify_annotation(cohort, raw):
    """Apply the v01 crosswalk before outcomes. Return (primary_label, mapping_status, basis)."""
    n = normalize_annotation(raw)
    if n == "":
        return (None, "EXCLUDED_UNANNOTATED", "annotation is empty/missing; excluded by v01 primary definition")
    if cohort == "OSCC_Arora2023":
        if n == "scc":
            return (1, "MAPPED", "v01 OSCC crosswalk: SCC is positive")
        if n in {"lymphocyte positive stroma", "lymphocyte negative stroma", "normal mucosa", "non-cancerous mucosa", "glandular stroma", "muscle", "lymphocyte positive muscles", "keratin", "artery/vein"}:
            return (0, "MAPPED", "v01 OSCC crosswalk: unambiguous non-tumour category")
        if n == "artifact":
            return (None, "EXCLUDED_ARTIFACT", "v01 OSCC crosswalk: artifact excluded from primary")
        return (None, "UNMAPPED_REQUIRES_AMENDMENT", "not covered by v01 OSCC crosswalk; blank primary label per amendment01 section 5; lead amendment required")
    if cohort == "CRC_CMS_Valdeolivas2024":
        if n == "tumor":
            return (1, "MAPPED", "v01 CRC crosswalk: tumor is positive")
        if n == "exclude":
            return (None, "EXCLUDED_ANNOTATOR", "pathologist annotation 'exclude'; excluded from primary")
        if "tumor" in n:
            return (None, "EXCLUDED_MIXED", "v01 CRC crosswalk: mixed tumour-containing category excluded from primary")
        if "stroma" in n:
            return (0, "MAPPED", "v01 CRC crosswalk: stromal category is non-tumour")
        if n == "non neo epithelium":
            return (0, "MAPPED", "v01 CRC crosswalk: non-neoplastic epithelium/mucosa is non-tumour")
        return (None, "UNMAPPED_REQUIRES_AMENDMENT", "CRC category beyond tumor/stroma/non-neoplastic mucosa; verbatim listing needed for lead amendment; left blank")
    if cohort == "BREAST_Wu2021":
        if n == "invasive cancer":
            return (1, "MAPPED", "v01 breast crosswalk: invasive cancer is positive")
        if n in {"stroma", "adipose tissue", "lymphocytes", "tls", "normal glands + lymphocytes", "normal + stroma + lymphocytes", "normal duct", "stroma + adipose tissue"}:
            return (0, "MAPPED", "v01 breast crosswalk: unambiguous non-tumour category")
        if n == "dcis":
            return (None, "EXCLUDED_DCIS_PRIMARY", "v01 breast crosswalk: DCIS excluded from primary (sensitivity 3 positive only)")
        if n == "artefact":
            return (None, "EXCLUDED_ARTIFACT", "v01 excluded: artefact")
        if n == "uncertain":
            return (None, "EXCLUDED_UNDETERMINED", "v01 excluded: undetermined")
        if "invasive cancer" in n or n == "cancer trapped in lymphocyte aggregation":
            return (None, "EXCLUDED_MIXED", "v01 breast crosswalk: mixed tumour-containing category excluded from primary")
        return (None, "UNMAPPED_REQUIRES_AMENDMENT", "not covered by v01 breast crosswalk; blank primary label per amendment01 section 5; lead amendment required")
    raise ValueError(cohort)


def _decode(x):
    return x.decode() if isinstance(x, (bytes, np.bytes_)) else str(x)



def _open_maybe_gzip(path, mode):
    """Open text/binary file as gzip only when its gzip magic is present (breast .gz files are ASCII)."""
    with open(path, "rb") as fh: magic = fh.read(2)
    return gzip.open(path, mode) if magic == b"\x1f\x8b" else open(path, mode)


def _open_maybe_gzip_bin(path):
    with open(path, "rb") as fh: magic = fh.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else open(path, "rb")

def read_10x_h5_counts(path):
    """Return (CSR spots x genes, genes dataframe, barcodes) with duplicate-symbol summing."""
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        shape = tuple(int(x) for x in g["shape"][:])
        bc = [_decode(x) for x in g["barcodes"][:]]
        fn = g["features"]
        symbols = [_decode(x) for x in fn["name"][:]]
        fids = [_decode(x) for x in fn["id"][:]]
        ftype = [_decode(x) for x in fn["feature_type"][:]] if "feature_type" in fn else ["Gene Expression"] * len(symbols)
        data_arr = g["data"][:]
        indices_arr = g["indices"][:]
        indptr_arr = g["indptr"][:]
    if shape[1] != len(bc):
        raise ValueError("h5 barcode length mismatch")
    keep = np.array([t == "Gene Expression" for t in ftype], dtype=bool)
    X = sp.csc_matrix((data_arr, indices_arr, indptr_arr), shape=shape)
    X = X[keep, :].T.tocsr()
    symbols = [s for i, s in enumerate(symbols) if keep[i]]
    fids = [s for i, s in enumerate(fids) if keep[i]]
    if X.data.size and (np.any(X.data < 0) or not np.all(np.equal(X.data, np.floor(X.data)))):
        raise ValueError("count matrix is not non-negative integer-valued: " + str(path))
    # duplicate-symbol summing: first-occurrence order; count extra rows collapsed
    first, ordered, ids_by = {}, [], defaultdict(list)
    for s, fid in zip(symbols, fids):
        if s not in first:
            first[s] = len(ordered); ordered.append(s)
        ids_by[s].append(fid)
    codes = np.array([first[s] for s in symbols], dtype=np.int64)
    n0, n1 = len(symbols), len(ordered)
    P = sp.csr_matrix((np.ones(n0, dtype=np.int64), (np.arange(n0), codes)), shape=(n0, n1))
    X = (X @ P).tocsr()
    X.sort_indices()
    genes = pd.DataFrame({"gene_index": np.arange(n1), "gene_symbol": ordered,
                          "source_feature_id": ["|".join(ids_by[s]) for s in ordered]})
    return X, genes, bc


def read_positions_file(path):
    """Read Space Ranger tissue positions list/header variants. Return DataFrame indexed by barcode."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        return pd.DataFrame(columns=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode")
    first = [c.strip().lower() for c in rows[0]]
    if "barcode" in first:
        hdr = first
        data = rows[1:]
    else:
        hdr = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
        data = rows
    recs = []
    for r in data:
        if not r:
            continue
        d = dict(zip(hdr, r))
        rec = {"barcode": d.get("barcode", "").strip()}
        if "in_tissue" in d and str(d["in_tissue"]).strip() != "":
            rec["in_tissue"] = int(float(d["in_tissue"]))
        else:
            rec["in_tissue"] = None
        rec["array_row"] = int(float(d["array_row"])) if d.get("array_row", "") not in ("", None) else None
        rec["array_col"] = int(float(d["array_col"])) if d.get("array_col", "") not in ("", None) else None
        # accepted pixel aliases
        rec["pxl_row"] = d.get("pxl_row_in_fullres", d.get("pxl_row", ""))
        rec["pxl_col"] = d.get("pxl_col_in_fullres", d.get("pxl_col", ""))
        recs.append(rec)
    return pd.DataFrame(recs).set_index("barcode", drop=False) if recs else pd.DataFrame(columns=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode")


def _resolve_section_sources(cfg):
    """Discover per-section sources after extraction. Returns list of dicts."""
    out = []
    # OSCC GEO tar extracted under .../extracted/GSE208253_RAW.tar/ (flat members)
    d = INTERIM_ROOT / "OSCC_Arora2023" / "extracted" / "GSE208253_RAW.tar"
    for h5 in sorted(d.glob("*_filtered_feature_bc_matrix.h5")):
        m = re.search(r"_s(\d+)_", h5.name)
        if not m: continue
        sid = f"sample_{int(m.group(1))}"
        pos = d / h5.name.replace("filtered_feature_bc_matrix.h5", "tissue_positions_list.csv.gz")
        out.append({"cohort_id": "OSCC_Arora2023", "section_id": sid, "count_path": h5, "positions_path": pos,
                    "source_sample_name": sid, "cohort_order": 0})
    # CRC: extracted/<archive_file>/<section>/... structure
    d = INTERIM_ROOT / "CRC_CMS_Valdeolivas2024" / "extracted"
    for h5 in sorted(d.glob("*/*/filtered_feature_bc_matrix.h5")):
        sid = h5.parent.name
        pos = h5.parent / "spatial" / "tissue_positions_list.csv"
        out.append({"cohort_id": "CRC_CMS_Valdeolivas2024", "section_id": sid, "count_path": h5, "positions_path": pos,
                    "source_sample_name": sid, "cohort_order": 1})
    out.sort(key=lambda x: (x["cohort_order"], x["section_id"]))
    return out


def discover_sections(cfg):
    """Discover sections and return one source dict per section. Breast added after archive layout is known."""
    secs = _resolve_section_sources(cfg)
    # Breast: discover count directories and spatial files from extracted evidence
    bd = INTERIM_ROOT / "BREAST_Wu2021" / "extracted"
    if bd.exists():
        # metadata gives authoritative 6 specimen IDs and patient IDs
        import tarfile as _tf
        meta_dir = bd / "metadata.tar.gz"
        ids = []
        for f in meta_dir.glob("metadata/*_metadata.csv") if meta_dir.exists() else []:
            ids.append(f.name[:-len("_metadata.csv")])
        ids = sorted(set(ids))
        count_root = bd / "filtered_count_matrices.tar.gz"
        spatial_root = bd / "spatial.tar.gz"
        for sid in ids:
            # count matrix: locate directory containing barcodes+features+matrix for this sid, or h5.
            hs = list(count_root.rglob(f"*{sid}*.h5")) if count_root.exists() else []
            bc = list(count_root.rglob(f"*{sid}*/barcodes.tsv.gz")) if count_root.exists() else []
            if bc:
                cd = bc[0].parent
                cps = {"count_root": count_root, "count_format": "mtx_dir", "mtx": cd / "matrix.mtx.gz", "barcodes": bc[0], "features": cd / "features.tsv.gz"}
            elif hs:
                cps = {"count_root": count_root, "count_format": "h5", "h5": hs[0]}
            else:
                raise FileNotFoundError(f"breast count matrix not found for {sid}")
            # positions: search any path under spatial extraction containing sid or generic position file
            plist = list(spatial_root.rglob("tissue_positions_list.csv")) if spatial_root.exists() else []
            plist += list(spatial_root.rglob("tissue_positions.csv")) if spatial_root.exists() else []
            chosen = [p for p in plist if sid in str(p)]
            if not chosen and len(plist) == len(ids):
                chosen = [plist[ids.index(sid)]]
            if not chosen:
                hits = [p for p in plist if sid in p.read_text(errors="ignore")[:200]]
                chosen = hits[:1]
            if not chosen:
                raise FileNotFoundError(f"breast positions not found for {sid}")
            secs.append({"cohort_id": "BREAST_Wu2021", "section_id": sid, "count_path": cps.get("mtx") or cps.get("h5"),
                        "positions_path": chosen[0], "count_format": cps.get("count_format"), "count_meta": cps,
                        "source_sample_name": sid, "cohort_order": 2})
    return sorted(secs, key=lambda x: (x["cohort_order"], x["section_id"]))


# ---------------------------------------------------------------------------
# Resource extraction and archive inventory
# ---------------------------------------------------------------------------

def _is_archive(path):
    s = path.name.lower()
    return s.endswith(".zip") or s.endswith(".tar") or s.endswith(".tar.gz") or s.endswith(".tgz")


def _member_type(cohort_id, member_path):
    n = member_path.lower()
    base = PurePosixPath(member_path).name.lower()
    if n.endswith(".loom"): return "loom"
    if base.startswith("sample_") and n.endswith(".robj"): return "seurat_r_object"
    if n.endswith(".robj"): return "scpred_model"
    if n.endswith(".h5"): return "count_matrix_h5"
    if "tissue_positions" in base: return "tissue_positions_csv"
    if "scalefactors" in base: return "scalefactors_json"
    if n.endswith((".png", ".jpg", ".jpeg")): return "image"
    if n.endswith(".html"): return "web_summary_html"
    if n.endswith(".rds"): return "pathology_annotation_rds"
    if n.endswith(".csv") and "patholog" in base: return "pathology_annotation_csv"
    if n.endswith(".csv"): return "csv"
    if n.endswith((".mtx", ".mtx.gz")): return "count_matrix_mtx"
    if n.endswith((".tsv", ".tsv.gz")): return "features_barcodes_tsv"
    if n.endswith((".json", ".json.gz")): return "json"
    if n.endswith((".txt", ".txt.gz")): return "txt"
    return "other"


def _should_extract(cohort_id, archive_file, member_path):
    """Selective extraction predicate: only payload needed for canonical ingestion."""
    n = member_path.lower()
    a = archive_file.lower()
    if cohort_id == "OSCC_Arora2023":
        if archive_file == "GSE208253_RAW.tar":
            return (n.endswith("filtered_feature_bc_matrix.h5") or n.endswith("tissue_positions_list.csv.gz")
                    or n.endswith("scalefactors_json.json.gz"))
        return False
    if cohort_id == "CRC_CMS_Valdeolivas2024":
        if "pathology_spotannotations" in a:
            return n.endswith(".csv")
        return (n.endswith("filtered_feature_bc_matrix.h5")
                or n.endswith("tissue_positions_list.csv") or n.endswith("tissue_positions.csv")
                or n.endswith("scalefactors_json.json"))
    if cohort_id == "BREAST_Wu2021":
        if "metadata.tar.gz" in a:
            return n.endswith(".csv")
        if "filtered_count_matrices" in a:
            return (n.endswith((".h5", ".h5ad", ".mtx", ".mtx.gz", ".tsv", ".tsv.gz", ".csv")))
        if "spatial.tar.gz" in a:
            return ("tissue_positions" in n or "scalefactors" in n)
        return False
    return False


def _zip_is_symlink(info):
    return stat.S_ISLNK((info.external_attr >> 16) & 0xFFFF)


def _iter_archive_members(archive_path):
    if archive_path.name.lower().endswith(".zip"):
        with zipfile.ZipFile(archive_path) as z:
            for i in z.infolist():
                yield {"name": i.filename, "size": i.file_size, "is_dir": i.is_dir(),
                       "is_link": _zip_is_symlink(i)}
    else:
        with tarfile.open(archive_path) as t:
            for m in t.getmembers():
                yield {"name": m.name, "size": m.size, "is_dir": m.isdir(),
                       "is_link": (m.issym() or m.islnk())}


def _read_archive_member(archive_path, name):
    if archive_path.name.lower().endswith(".zip"):
        with zipfile.ZipFile(archive_path) as z:
            return z.read(name)
    with tarfile.open(archive_path) as t:
        return t.extractfile(name).read()


def extract_and_inventory(cfg):
    """Create EXP010_archive_inventory_v01.csv and perform selective extraction."""
    inv = []
    # archives: all archive files in raw dirs
    for cid in COHORTS:
        rdir = RAW_ROOT / cid
        for fp in sorted(rdir.iterdir()):
            if not fp.is_file() or fp.name.endswith(".part"):
                continue
            if _is_archive(fp):
                items = [m for m in _iter_archive_members(fp) if not m["is_dir"]]
                for m in items:
                    ext = _should_extract(cid, fp.name, m["name"])
                    epath = ""
                    msha = ""
                    reason = ""
                    if ext:
                        if m["is_link"]:
                            raise ValueError(f"symlink/hardlink member rejected: {fp.name}::{m['name']}")
                        dest_root = INTERIM_ROOT / cid / "extracted" / fp.name
                        dest = safe_extract_path(dest_root, m["name"])
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        data = _read_archive_member(fp, m["name"])
                        dest.write_bytes(data)
                        msha = hashlib.sha256(data).hexdigest()
                        epath = str(dest.relative_to(ROOT))
                        reason = "extracted: needed for canonical counts/coordinates/annotations/metadata"
                        del data
                    else:
                        if m["name"].lower().endswith((".png", ".jpg", ".jpeg")):
                            reason = "not extracted: image payload not needed for canonical ingestion"
                        elif m["name"].lower().endswith(".loom"):
                            reason = "not extracted: loom payload not needed for canonical ingestion"
                        elif m["name"].lower().endswith(".rds"):
                            reason = "not extracted: duplicate RDS annotation structure not needed (CSV used)"
                        elif m["name"].lower().endswith(".html"):
                            reason = "not extracted: web summary HTML not needed"
                        elif "raw_feature_bc_matrix" in m["name"]:
                            reason = "not extracted: raw (background-inclusive) matrix not used; filtered matrix used"
                        elif "metrics_summary" in m["name"]:
                            reason = "not extracted: metrics summary not needed for canonical ingestion"
                        else:
                            reason = "not extracted: payload not needed for canonical ingestion"
                    inv.append({"cohort_id": cid, "archive_file": fp.name, "member_path": m["name"],
                                "member_bytes": m["size"], "member_type": _member_type(cid, m["name"]),
                                "extracted": "yes" if ext else "no", "extracted_path": epath,
                                "member_sha256": msha, "extraction_reason": reason})
            else:
                # Direct downloaded files (Figshare OSCC payloads; also any direct non-archive files).
                if cid == "OSCC_Arora2023" and fp.name.startswith("sample_") and fp.name.endswith(".Robj"):
                    dest_root = INTERIM_ROOT / cid / "extracted" / "figshare_20304456_v1_full_dataset_bundle"
                    dest = dest_root / fp.name
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(fp, dest)
                    inv.append({"cohort_id": cid, "archive_file": fp.name, "member_path": fp.name,
                                "member_bytes": fp.stat().st_size,
                                "member_type": "seurat_r_object", "extracted": "yes",
                                "extracted_path": str(dest.relative_to(ROOT)),
                                "member_sha256": sha256_file(dest),
                                "extraction_reason": "extracted: Seurat Object carries spot-level pathologist annotation; read with R load()"})
                else:
                    if fp.name.endswith(".Robj"):
                        mt = "scpred_model" if fp.name == "model.Robj" else "seurat_r_object"
                        reason = "not extracted: scPred model not needed for canonical ingestion" if fp.name == "model.Robj" else "not extracted"
                    elif fp.name.endswith(".loom"):
                        mt = "loom"; reason = "not extracted: loom payload not needed for canonical ingestion"
                    else:
                        mt = _member_type(cid, fp.name); reason = "not extracted: direct payload not needed"
                    inv.append({"cohort_id": cid, "archive_file": fp.name, "member_path": fp.name,
                                "member_bytes": fp.stat().st_size, "member_type": mt,
                                "extracted": "no", "extracted_path": "", "member_sha256": "",
                                "extraction_reason": reason})
    df = pd.DataFrame(inv, columns=INVENTORY_COLS)
    # Write deterministic output table for provenance tracking.
    df.to_csv(OUT_DIR / "EXP010_archive_inventory_v01.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# Annotation table loaders
# ---------------------------------------------------------------------------

def load_oscc_annotations():
    p = INTERIM_ROOT / "OSCC_Arora2023" / "oscc_seurat_metadata_v01.csv"
    # Read frozen source data or metrics from the project root.
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df["section_id"] = df["section_file"].str.replace(".Robj", "", regex=False)
    return {sid: g[["barcode", "pathologist_anno"]] for sid, g in df.groupby("section_id")}


def load_crc_annotations():
    root = INTERIM_ROOT / "CRC_CMS_Valdeolivas2024" / "extracted" / "Pathology_SpotAnnotations.zip"
    files = sorted(root.rglob("Pathologist_Annotations_*.csv"))
    out = {}
    for f in files:
        sid = f.name[len("Pathologist_Annotations_"):-len(".csv")]
        with open(f, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh))
        if not rows: continue
        hdr = rows[0]
        # Always have Barcode as col0; annotation header wording varies across files.
        recs = [{"barcode": r[0], "pathologist_anno": r[1] if len(r) > 1 else ""} for r in rows[1:] if r]
        out[sid] = pd.DataFrame(recs).drop_duplicates("barcode")
    return out


def load_breast_metadata():
    root = INTERIM_ROOT / "BREAST_Wu2021" / "extracted" / "metadata.tar.gz" / "metadata"
    out = {}
    for f in sorted(root.glob("*_metadata.csv")):
        sid = f.name[:-len("_metadata.csv")]
        # Read frozen source data or metrics from the project root.
        df = pd.read_csv(f, dtype=str, keep_default_na=False)
        df = df.rename(columns={df.columns[0]: "barcode"})
        out[sid] = df
    return out


def build_patient_map(secs, crc_ann, breast_meta):
    rows = []
    for s in secs:
        cid, sid = s["cohort_id"], s["section_id"]
        if cid == "OSCC_Arora2023":
            rows.append({"cohort_id": cid, "patient_id": "", "section_id": sid,
                         "source_sample_name": s.get("source_sample_name", sid),
                         "mapping_source": "approved Seurat metadata: pathologist_anno.x, sample_id.x, cluster_annotations; GEO titles sample_1..12",
                         "mapping_status": "BLOCKED_PATIENT_MAPPING",
                         "notes": "12 samples, 10 patients claimed in article only; no patient field exists in approved file metadata; do not treat 12 samples as 12 patients; OSCC cannot enter patient-level TASK012 until resolved."})
        elif cid == "CRC_CMS_Valdeolivas2024":
            m = re.search(r"_(A\d+)(?:_|$)", sid)
            if m:
                pid = m.group(1)
                rows.append({"cohort_id": cid, "patient_id": pid, "section_id": sid,
                             "source_sample_name": sid,
                             "mapping_source": "filename structure: A-number token only; no patient column in approved annotation CSVs",
                             "mapping_status": "INFERRED_FROM_FILENAME",
                             "notes": "Lead acceptance required before patient-level TASK012; inferred A-number grouping has 7 unique IDs for 14 sections."})
            else:
                rows.append({"cohort_id": cid, "patient_id": "", "section_id": sid,
                             "source_sample_name": sid, "mapping_source": "filename structure",
                             "mapping_status": "BLOCKED_PATIENT_MAPPING",
                             "notes": "no A-number token in section filename"})
        elif cid == "BREAST_Wu2021":
            md = breast_meta.get(sid)
            pids = sorted(set(md["patientid"].astype(str))) if md is not None and "patientid" in md.columns else []
            if len(pids) == 1 and pids[0] != "":
                rows.append({"cohort_id": cid, "patient_id": pids[0], "section_id": sid,
                             "source_sample_name": sid,
                             "mapping_source": "metadata.tar.gz per-spot metadata column patientid",
                             "mapping_status": "VERIFIED_FROM_FILE_METADATA",
                             "notes": "one Visium section per patient; patientid equals metadata filename stem; no multi-region specimen structure observed."})
            else:
                rows.append({"cohort_id": cid, "patient_id": "", "section_id": sid,
                             "source_sample_name": sid,
                             "mapping_source": "metadata.tar.gz per-spot metadata column patientid",
                             "mapping_status": "BLOCKED_PATIENT_MAPPING",
                             "notes": "patientid not unique or missing: " + ";".join(pids)})
    df = pd.DataFrame(rows, columns=PATIENT_COLS)
    # Write deterministic output table for provenance tracking.
    df.to_csv(OUT_DIR / "EXP010_patient_section_map_v01.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# Canonical counts (HDF5 or 10x mtx directory) and section processing
# ---------------------------------------------------------------------------

def _collapse_symbols(X, symbols, fids):
    """Sum duplicate gene symbols in a spots x features CSR matrix; preserve first order."""
    first, ordered, ids_by = {}, [], defaultdict(list)
    for s, fid in zip(symbols, fids):
        if s not in first:
            first[s] = len(ordered); ordered.append(s)
        ids_by[s].append(fid)
    codes = np.array([first[s] for s in symbols], dtype=np.int64)
    P = sp.csr_matrix((np.ones(len(symbols), dtype=np.int64), (np.arange(len(symbols)), codes)),
                      shape=(len(symbols), len(ordered)))
    X2 = (X @ P).tocsr(); X2.sort_indices()
    genes = pd.DataFrame({"gene_index": np.arange(len(ordered)), "gene_symbol": ordered,
                          "source_feature_id": ["|".join(ids_by[s]) for s in ordered]})
    return X2, genes


def read_10x_mtx_dir(sec):
    cp = sec["count_meta"]
    import scipy.io
    with _open_maybe_gzip_bin(cp["mtx"]) as fh:
        M = scipy.io.mmread(fh)
    X = sp.csr_matrix(M).T.tocsr()  # features x spots -> spots x features
    with _open_maybe_gzip(cp["barcodes"], "rt") as fh:
        barcodes = [line.rstrip("\n").split("\t")[0] for line in fh if line.strip()]
    with _open_maybe_gzip(cp["features"], "rt") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if X.shape[0] != len(barcodes) or X.shape[1] != len(rows):
        raise ValueError(f"mtx shape mismatch in {sec['section_id']}: {X.shape} vs {len(barcodes)}/{len(rows)}")
    fids = [r[0] for r in rows]
    symbols = [r[1] if len(r) > 1 else r[0] for r in rows]
    if X.data.size and (np.any(X.data < 0) or not np.all(np.equal(X.data, np.floor(X.data)))):
        raise ValueError("non-integer or negative values in mtx: " + str(cp["mtx"]))
    X, genes = _collapse_symbols(X, symbols, fids)
    return X, genes, barcodes


def read_section_counts(sec):
    if sec.get("count_format") == "mtx_dir":
        return read_10x_mtx_dir(sec)
    return read_10x_h5_counts(sec["count_path"])


def _panel_report(cid, genes, cfg):
    gs = set(str(x) for x in genes["gene_symbol"])
    panels = ["epithelial_primary"]
    if cid == "BREAST_Wu2021":
        panels.append("breast_erbb2_sensitivity")
    present_parts, missing_parts = [], []
    for pn in panels:
        p = cfg["panels"][pn]
        allg = list(dict.fromkeys(p["tumour"] + p["stromal"]))
        pres = [g for g in allg if g in gs]
        miss = [g for g in allg if g not in gs]
        present_parts.append(pn + ":" + ",".join(pres))
        missing_parts.append(pn + ":" + ",".join(miss))
    return "; ".join(present_parts), "; ".join(missing_parts)



def harmonize_annotations(ann, barcodes):
    """Return annotation raw map keyed by count-matrix barcode plus exact/suffix join counts."""
    a = ann.drop_duplicates("barcode").copy()
    ann_by = dict(zip(a["barcode"].astype(str), a["pathologist_anno"].astype(str)))
    cset = set(barcodes); matched = {}; exact = 0; stripped = 0; ambiguous = 0
    bases = {}
    for bc in barcodes:
        if "-" in bc:
            base = bc.rsplit("-", 1)[0]
            if base in bases and bases[base] != bc: bases[base] = None
            else: bases[base] = bc
    for b, v in ann_by.items():
        if b in cset:
            matched[b] = v; exact += 1
        elif "-" in b:
            base = b.rsplit("-", 1)[0]
            target = bases.get(base)
            if target is not None:
                if target in matched: ambiguous += 1
                else: matched[target] = v; stripped += 1
    stats = {"n_annotation_matched_exact": exact, "n_annotation_matched_suffix_stripped": stripped,
             "n_annotation_unmatched": len(ann_by) - len(matched), "n_annotation_ambiguous": ambiguous,
             "n_count_with_annotation": len(matched)}
    return matched, stats

def process_section(sec, ann, patient_row, cfg):
    cid = sec["cohort_id"]; sid = sec["section_id"]
    X, genes, barcodes = read_section_counts(sec)
    pos = read_positions_file(sec["positions_path"])
    if pos["barcode"].duplicated().any():
        raise ValueError(f"duplicate position barcodes in {cid}/{sid}")
    posmap = pos.set_index("barcode", drop=False).to_dict("index")
    ann = ann.drop_duplicates("barcode").copy()
    ann_raw, bstats = harmonize_annotations(ann, barcodes)
    if len(barcodes) != len(set(barcodes)):
        raise ValueError("duplicate count barcodes: " + sid)
    libs = np.asarray(X.sum(axis=1)).ravel()
    n_count = len(barcodes); n_coord = len(pos); n_ann = len(ann)
    cset = set(barcodes); pset = set(posmap)
    join = {"cohort_id": cid, "section_id": sid, "n_count_spots": n_count,
            "n_count_with_coord": len(cset & pset), "n_count_with_annotation": bstats["n_count_with_annotation"],
            "n_coordinate_rows": n_coord, "n_coordinate_in_counts": len(pset & cset),
            "n_annotation_rows": n_ann, "n_annotation_in_counts": bstats["n_count_with_annotation"],
            "n_annotation_matched_exact": bstats["n_annotation_matched_exact"],
            "n_annotation_matched_suffix_stripped": bstats["n_annotation_matched_suffix_stripped"],
            "n_annotation_unmatched": bstats["n_annotation_unmatched"], "n_annotation_ambiguous": bstats["n_annotation_ambiguous"]}
    recs = []
    for i, bc in enumerate(barcodes):
        pr = posmap.get(bc)
        if pr is not None:
            ar = None if pd.isna(pr.get("array_row")) else int(pr["array_row"])
            ac = None if pd.isna(pr.get("array_col")) else int(pr["array_col"])
            it = pr.get("in_tissue")
            in_tissue = None if (it is None or pd.isna(it)) else int(it)
        else:
            ar = ac = None; in_tissue = None
        has_coord = pr is not None
        if ar is not None and ac is not None:
            xum, yum = visium_xy(ar, ac)
        else:
            xum = yum = None
        lib = int(libs[i])
        if has_coord and (in_tissue is None or in_tissue == 1) and lib > 0:
            fit = 1
        else:
            fit = 0
        raw = ann_raw.get(bc, "")
        norm = normalize_annotation(raw)
        pl, mst, _ = classify_annotation(cid, raw)
        if not fit:
            if not has_coord: ereason = "NO_COORDINATES"
            elif in_tissue == 0: ereason = "NOT_IN_TISSUE"
            elif lib == 0: ereason = "ZERO_LIBRARY"
            else: ereason = "NOT_FIT"
        elif pl is None:
            ereason = mst
        else:
            ereason = ""
        recs.append({"cohort_id": cid, "patient_id": patient_row.get("patient_id", "") or "", "section_id": sid,
                     "spot_id": f"{cid}:{sid}:{bc}", "barcode": bc,
                     "array_row": ar, "array_col": ac, "x_um": xum, "y_um": yum,
                     "in_tissue": in_tissue, "library_size": lib,
                     "annotation_raw": raw, "annotation_norm": norm,
                     "primary_label": pl, "mapping_status": mst,
                     "fit_included": fit, "exclusion_reason": ereason})
    spots = pd.DataFrame(recs, columns=SPOT_COLS)
    # QC counts over fit spots, except source counts and zero library
    fitmask = spots["fit_included"].eq(1)
    nfit = int(fitmask.sum())
    plabel = pd.to_numeric(spots.loc[fitmask, "primary_label"], errors="coerce")
    nprim = int(plabel.notna().sum()); ntum = int((plabel == 1).sum()); nnon = int((plabel == 0).sum())
    mst = spots.loc[fitmask, "mapping_status"]
    n_excl = int(mst.isin(["EXCLUDED_ARTIFACT", "EXCLUDED_MIXED", "EXCLUDED_DCIS_PRIMARY",
                           "EXCLUDED_UNDETERMINED", "EXCLUDED_ANNOTATOR"]).sum())
    n_unm = int((mst == "UNMAPPED_REQUIRES_AMENDMENT").sum())
    n_una = int((mst == "EXCLUDED_UNANNOTATED").sum())
    if nprim + n_excl + n_unm + n_una != nfit:
        raise AssertionError(f"fit classification partition mismatch {cid}/{sid}: {nprim}+{n_excl}+{n_unm}+{n_una}!={nfit}")
    # graph over fit spots (including excluded/unmapped fit spots for degree)
    fitdf = spots.loc[fitmask]
    keys = set(zip(fitdf["array_row"].astype(int), fitdf["array_col"].astype(int)))
    degs = []
    for r, c in keys:
        degs.append(sum(((r + dr, c + dc) in keys) for dr, dc in HEX_OFFSETS))
    mean_deg = float(np.mean(degs)) if degs else 0.0
    labkeys = {(int(r), int(c)): int(v) for r, c, v in zip(fitdf["array_row"], fitdf["array_col"], fitdf["primary_label"]) if pd.notna(v)}
    bedges = set()
    for (r, c), lv in labkeys.items():
        for dr, dc in HEX_OFFSETS:
            nb = (r + dr, c + dc)
            if nb in labkeys and labkeys[nb] != lv:
                bedges.add(tuple(sorted([(r, c), nb])))
    n_edge = len(bedges)
    pres, miss = _panel_report(cid, genes, cfg)
    n_dups = int(sum(str(x).count("|") for x in genes["source_feature_id"]))
    libfit = spots.loc[fitmask, "library_size"].astype(float).to_numpy()
    med = float(np.median(libfit)) if len(libfit) else float("nan")
    iqr = float(np.percentile(libfit, 75) - np.percentile(libfit, 25)) if len(libfit) else float("nan")
    reasons = []
    if nprim < ELIG["min_primary_labelled_spots"]: reasons.append("n_primary_labelled<100")
    if ntum < ELIG["min_tumour_spots"]: reasons.append("n_tumour<20")
    if nnon < ELIG["min_non_tumour_spots"]: reasons.append("n_non_tumour<20")
    if n_edge < ELIG["min_primary_boundary_edges"]: reasons.append("n_boundary_edges_primary<10")
    if join["n_count_with_coord"] != n_count: reasons.append("coordinate_join_incomplete")
    eligible = "yes" if not reasons else "no"
    qc = {"cohort_id": cid, "patient_id": patient_row.get("patient_id", "") or "", "section_id": sid,
          "mapping_status": patient_row.get("mapping_status", ""),
          "n_count_spots": n_count, "n_coordinate_spots": n_coord, "n_annotation_spots": n_ann,
          "n_fit_spots": nfit, "n_zero_library": int((spots["library_size"] == 0).sum()),
          "n_primary_labelled": nprim, "n_tumour": ntum, "n_non_tumour": nnon,
          "n_excluded_category": n_excl, "n_unmapped_category": n_unm, "n_unannotated": n_una,
          "n_boundary_edges_primary": n_edge, "mean_hex_degree_fit": round(mean_deg, 6),
          "n_genes": int(len(genes)), "n_duplicate_gene_symbols_collapsed": n_dups,
          "panel_genes_present": pres, "panel_genes_missing": miss,
          "library_size_median": med, "library_size_iqr": iqr,
          "eligible_primary": eligible, "ineligibility_reason": ";".join(reasons)}
    spots["primary_label"] = pd.array(spots["primary_label"], dtype="Int64")
    return spots, genes, qc, join, X


def build_all(cfg, secs, patient_df):
    oscc_ann = load_oscc_annotations()
    crc_ann = load_crc_annotations()
    br_meta = load_breast_metadata()
    pm = {(r.cohort_id, r.section_id): r._asdict() for r in patient_df.itertuples(index=False)}
    all_spots = []; all_qc = []; joins = []
    for s in secs:
        cid, sid = s["cohort_id"], s["section_id"]
        if cid == "OSCC_Arora2023":
            ann = oscc_ann.get(sid)
        elif cid == "CRC_CMS_Valdeolivas2024":
            ann = crc_ann.get(sid)
        else:
            md = br_meta.get(sid)
            ann = md.rename(columns={"Classification": "pathologist_anno"})[["barcode", "pathologist_anno"]] if md is not None else None
        if ann is None:
            raise FileNotFoundError(f"annotation table missing for {cid}/{sid}")
        pro = pm[(cid, sid)]
        spots, genes, qc, join, X = process_section(s, ann, pro, cfg)
        outdir = INTERIM_ROOT / cid / sid
        outdir.mkdir(parents=True, exist_ok=True)
        # sparse CSR with integer raw counts
        sp.save_npz(outdir / "counts.npz", sp.csr_matrix(X))
        # Write deterministic output table for provenance tracking.
        genes.to_csv(outdir / "genes.csv", index=False)
        spots.to_csv(outdir / "spots.csv", index=False)
        all_spots.append(spots); all_qc.append(qc); joins.append(join)
        print("PROCESSED", cid, sid, "fit", qc["n_fit_spots"], "primary", qc["n_primary_labelled"],
              "eligible", qc["eligible_primary"], flush=True)
    spots_all = pd.concat(all_spots, ignore_index=True)
    qc_df = pd.DataFrame(all_qc, columns=QC_COLS)
    # Write deterministic output table for provenance tracking.
    qc_df.to_csv(OUT_DIR / "EXP010_section_qc_v01.csv", index=False)
    pd.DataFrame(joins).to_csv(OUT_DIR / "EXP010_join_qc_v01.csv", index=False)
    # Vocabulary: every raw annotation string exactly, including missing as empty row
    vocab_rows = []
    for cid in COHORTS:
        ss = spots_all[spots_all["cohort_id"] == cid]
        groups = ss.groupby(["annotation_raw", "annotation_norm"], dropna=False).agg(n_spots=("barcode", "size"), n_sections=("section_id", "nunique")).reset_index()
        for _, g in groups.sort_values(["n_spots", "annotation_raw"], ascending=[False, True]).iterrows():
            pl, mst, basis = classify_annotation(cid, g["annotation_raw"])
            vocab_rows.append({"cohort_id": cid, "annotation_raw": g["annotation_raw"], "annotation_norm": g["annotation_norm"],
                               "n_spots": int(g["n_spots"]), "n_sections": int(g["n_sections"]),
                               "primary_label": pl, "mapping_status": mst, "protocol_basis": basis})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(vocab_rows, columns=VOCAB_COLS).to_csv(OUT_DIR / "EXP010_label_vocabulary_v01.csv", index=False)
    return spots_all, qc_df


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description="TASK011 approved external ingestion and pre-outcome QC")
    ap.add_argument("--dry-run", action="store_true", help="validate config/manifest and print plan only")
    args = ap.parse_args(argv)
    cfg = load_cfg()
    manifest = load_manifest()
    # paths/panels come from the frozen config; verify the approved manifest/protocol hashes before doing work
    assert sha256_file(MANIFEST_PATH) == cfg["approved_manifest_sha256"], "approved manifest hash mismatch vs config"
    assert sha256_file(ROOT / cfg["protocol"]) == cfg["protocol_sha256"], "protocol hash mismatch"
    assert sha256_file(ROOT / cfg["amendment"]) == cfg["amendment_sha256"], "amendment hash mismatch"
    assert cfg["outcomes_computed"] is False
    assert all(ROOT / cfg["raw_dirs"][c] == RAW_ROOT / c for c in COHORTS)
    assert ROOT / cfg["interim_root"] == INTERIM_ROOT
    print("TASK011 ingestion: 20 approved items / 4,486,789,716 bytes; config/manifest/protocol/amendment hashes verified")
    if args.dry_run:
        print("DRY RUN: would selectively extract approved archives, build canonical counts/spots/genes and pre-outcome QC; no writes performed")
        for c in COHORTS:
            d = RAW_ROOT / c
            print("  ", c, "files", len([x for x in d.iterdir() if x.is_file()]) if d.exists() else 0)
        return 0
    extract_and_inventory(cfg)
    secs = discover_sections(cfg)
    print("discovered sections", len(secs), Counter(x["cohort_id"] for x in secs), flush=True)
    oscc_ann = load_oscc_annotations(); crc_ann = load_crc_annotations(); br_meta = load_breast_metadata()
    patient_df = build_patient_map(secs, crc_ann, br_meta)
    spots_all, qc_df = build_all(cfg, secs, patient_df)
    print("QC rows", len(qc_df), "spots", len(spots_all), "eligible", int(qc_df["eligible_primary"].eq("yes").sum()))
    print("WROTE canonical outputs, archive inventory, patient map, label vocabulary, section QC and join QC")


if __name__ == "__main__":
    main()
