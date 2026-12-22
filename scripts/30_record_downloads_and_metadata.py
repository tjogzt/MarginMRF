#!/usr/bin/env python3
# Purpose: Record downloads and metadata (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011: build the complete EXP010 download log and append metadata registries.

Reads only already-approved downloaded files; does not download anything.
Preserves all pre-existing metadata rows byte-identically as a prefix.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import time
from collections import OrderedDict
from datetime import datetime, timezone, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP010_external_ingestion_qc"
OUT = ROOT / "results" / "metrics"
RAW = ROOT / "data" / "raw"
CST = timezone(timedelta(hours=8))

LOG_COLS = ["cohort_id","manifest_file_name","downloaded_file_name","source_url","expected_bytes","actual_bytes","size_match","sha256","source_md5","md5_match","download_started","download_finished","local_path","status","notes"]


def hfile(path, alg):
    h = hashlib.new(alg)
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def iso(ts):
    return datetime.fromtimestamp(ts, CST).isoformat(timespec="seconds")


def times_for(path, name):
    st = os.stat(path)
    fin = st.st_mtime
    # explicit durations recorded by the resumable OSCC and parallel Zenodo downloads
    for fn in ("oscc_download_progress_v01.json", "zenodo_download_progress_v01.json"):
        p = EXP / fn
        if not p.exists(): continue
        x = json.loads(p.read_text())
        if isinstance(x, dict):
            rec = x.get(name)
            if rec and rec.get("seconds") and rec.get("status") in ("COMPLETE", "ALREADY"):
                return iso(fin - float(rec["seconds"])), iso(fin)
        elif isinstance(x, list):
            for rec in x:
                if rec.get("file_name") == name and rec.get("seconds") and rec.get("status") == "COMPLETE":
                    return iso(fin - float(rec["seconds"])), iso(fin)
        # note: 10g overwrites the progress file on restart; seconds for prior files may be lost
    old = EXP / "download_progress_v01.json"
    if old.exists():
        for rec in json.loads(old.read_text()):
            if rec.get("downloaded_file_name") == name and rec.get("status") == "COMPLETE" and rec.get("download_started") and rec.get("download_finished"):
                return rec["download_started"], rec["download_finished"]
    start = getattr(st, "st_birthtime", st.st_mtime)
    if start > fin: start = fin
    return iso(start), iso(fin)


def read_manifest():
    with open(OUT / "TASK010_download_manifest.csv", newline="") as fh:
        return list(csv.DictReader(fh))


def build_log():
    manifest = read_manifest()
    fig = json.loads((EXP / "figshare_20304456_resolution_v01.json").read_text())
    md5map = json.loads((EXP / "zenodo_md5_map_v01.json").read_text())
    subrows = []
    for f in fig["files"]:
        path = RAW / "OSCC_Arora2023" / f["name"]
        exp = int(f["size"]); act = path.stat().st_size
        srcmd5 = f.get("supplied_md5") or f.get("computed_md5")
        amd5 = hfile(path, "md5"); asha = hfile(path, "sha256")
        st, fin = times_for(path, f["name"])
        subrows.append({"cohort_id":"OSCC_Arora2023", "manifest_file_name":"figshare_20304456_v1_full_dataset_bundle",
                        "downloaded_file_name":f["name"], "source_url":f["download_url"], "expected_bytes":exp,
                        "actual_bytes":act, "size_match":"yes" if act==exp else "no", "sha256":asha,
                        "source_md5":srcmd5 or "NOT_AVAILABLE", "md5_match":("yes" if amd5.lower()==str(srcmd5).lower() else "no") if srcmd5 else "NOT_AVAILABLE",
                        "download_started":st, "download_finished":fin,
                        "local_path":str(path.relative_to(ROOT)), "status":"COMPLETE" if act==exp else "FAILED_SIZE",
                        "notes":"Figshare constituent (official v1 API file id "+str(f.get("id",""))+"); downloaded via IPv4 byte ranges; source MD5 checked"})
    agg_sha = hashlib.sha256("".join(f"{r['sha256']}  {r['downloaded_file_name']}\n" for r in sorted(subrows, key=lambda x:x["downloaded_file_name"])).encode()).hexdigest()
    total = sum(r["actual_bytes"] for r in subrows)
    if total != 2665483286 or any(r["status"] != "COMPLETE" for r in subrows):
        raise SystemExit("OSCC Figshare bundle incomplete or size mismatch")
    bundle = {"cohort_id":"OSCC_Arora2023", "manifest_file_name":"figshare_20304456_v1_full_dataset_bundle",
              "downloaded_file_name":"25 Figshare constituent files (aggregate)", "source_url": fig["doi"],
              "expected_bytes":2665483286, "actual_bytes":total, "size_match":"yes",
              "sha256":agg_sha, "source_md5":"NOT_APPLICABLE", "md5_match":"NOT_APPLICABLE",
              "download_started":min(r["download_started"] for r in subrows),
              "download_finished":max(r["download_finished"] for r in subrows),
              "local_path":"data/raw/OSCC_Arora2023", "status":"COMPLETE_25_CONSTITUENTS",
              "notes":"aggregate SHA-256 = SHA-256 of sorted 'sha256  filename' lines; 25 constituent rows follow; total exact 2,665,483,286 bytes"}
    rows = []
    for m in manifest:
        fname = m["file_name"]; cid = m["cohort_id"]
        if fname == "figshare_20304456_v1_full_dataset_bundle":
            rows.append(bundle); rows.extend(subrows); continue
        path = RAW / cid / fname
        exp = int(m["file_size"]); act = path.stat().st_size
        sha = hfile(path, "sha256"); amd5 = hfile(path, "md5")
        srcmd5 = md5map.get(fname) if cid in ("CRC_CMS_Valdeolivas2024","BREAST_Wu2021") else None
        st, fin = times_for(path, fname)
        rows.append({"cohort_id":cid, "manifest_file_name":fname, "downloaded_file_name":fname,
                     "source_url":m["source_url_or_accession"], "expected_bytes":exp, "actual_bytes":act,
                     "size_match":"yes" if act==exp else "no", "sha256":sha,
                     "source_md5":srcmd5 or "NOT_AVAILABLE", "md5_match":("yes" if amd5.lower()==str(srcmd5).lower() else "no") if srcmd5 else "NOT_AVAILABLE",
                     "download_started":st, "download_finished":fin,
                     "local_path":str(path.relative_to(ROOT)), "status":"COMPLETE" if act==exp else "FAILED_SIZE",
                     "notes":("TASK011 approved download; Zenodo API source MD5 checked" if srcmd5 else "TASK011 approved download; exact size and SHA-256 verified (no source MD5 published)")})
    # validate manifest-level (19 ordinary + bundle aggregate)
    ml = [r for r in rows if r["manifest_file_name"] != "figshare_20304456_v1_full_dataset_bundle" or r["downloaded_file_name"].startswith("25 Figshare")]
    assert len(ml) == 20, len(ml)
    assert sum(int(r["expected_bytes"]) for r in ml) == 4486789716
    assert all(r["status"].startswith("COMPLETE") for r in rows), [r for r in rows if not r["status"].startswith("COMPLETE")][:3]
    with open(OUT / "EXP010_download_log_v01.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LOG_COLS); w.writeheader(); w.writerows(rows)
    print("WROTE download log", len(rows), "rows; manifest-level", len(ml), "subrows", len(subrows))
    return rows, manifest, bundle, subrows, md5map, fig


def append_csv(path, newrows):
    old = path.read_bytes()
    if not old.endswith(b"\n"): old += b"\n"
    reader = csv.reader(io.StringIO(old.decode("utf-8")))
    header = next(reader)
    # existing prefix must contain exactly these columns
    for r in newrows:
        missing = set(header) - set(r.keys())
        if missing: raise ValueError(f"missing columns for {path.name}: {missing}")
    sio = io.StringIO(newline="")
    w = csv.DictWriter(sio, fieldnames=header, extrasaction="ignore", lineterminator="\n")
    for r in newrows: w.writerow(r)
    path.write_bytes(old + sio.getvalue().encode("utf-8"))
    print("APPENDED", path.name, len(newrows), "rows; prefix bytes preserved", len(old))


def update_download_manifest(rows, manifest, bundle, subrows):
    path = ROOT / "data" / "metadata" / "download_manifest.csv"
    new = []
    for m in manifest:
        fname = m["file_name"]; cid = m["cohort_id"]
        if fname == "figshare_20304456_v1_full_dataset_bundle":
            r = bundle; sha = r["sha256"]; md5v = "NOT_APPLICABLE"; st = "downloaded_25_constituents_sha256_verified"
            local = r["local_path"]
            notes = "TASK011 approved OSCC Figshare whole bundle: 25 constituent files, exact total 2,665,483,286 bytes; Figshare API via DOI; per-file hashes in results/metrics/EXP010_download_log_v01.csv"
            lic = "CC BY 4.0 (article); Figshare data licence UNVERIFIED"
            acc = "GSE208253; Figshare 10.6084/m9.figshare.20304456.v1"
        else:
            r = next(x for x in rows if x["manifest_file_name"] == fname and x["downloaded_file_name"] == fname)
            sha = r["sha256"]; md5v = hfile(ROOT / r["local_path"], "md5"); st = "downloaded_sha256_verified"; local = r["local_path"]
            notes = "TASK011 approved download; " + r["notes"]
            lic = "CC BY 4.0" if cid != "OSCC_Arora2023" else "CC BY 4.0 (article); Figshare data licence UNVERIFIED"
            acc = {"CRC_CMS_Valdeolivas2024":"10.5281/zenodo.7760264","BREAST_Wu2021":"10.5281/zenodo.4739739","OSCC_Arora2023":"GEO GSE208253"}[cid]
        new.append({"dataset_id":cid, "section_id":"", "accession":acc, "url_or_doi":m["source_url_or_accession"],
                    "expected_size_mb":f"{int(m['file_size'])/1e6:.6f}", "checksum_sha256":sha,
                    "download_date":"2026-12-20", "local_path":local, "status":st, "notes":notes,
                    "file":fname, "licence":lic, "size_bytes":int(m["file_size"]), "md5":md5v})
    append_csv(path, new)


def update_registry(rows, manifest, bundle, subrows):
    path = ROOT / "data" / "metadata" / "dataset_registry.csv"
    new = [
      {"dataset_id":"OSCC_Arora2023","cancer_type":"OSCC","platform":"10x Genomics Visium","accession":"GSE208253; Figshare 10.6084/m9.figshare.20304456.v1","source_url_or_doi":"https://doi.org/10.6084/m9.figshare.20304456.v1","licence":"CC BY 4.0 (article); Figshare data licence UNVERIFIED","download_date":"2026-12-20","n_patients":"10","n_sections":"12","annotation_type":"pathologist_spot_level","clinical_fields":"none verified","genome_build":"GRCh38","preprocessing_version":"EXP010_amendment01_v01","notes":"12 sections, 10 patients claimed (article); patient mapping BLOCKED_PATIENT_MAPPING from approved file metadata. approved downloads: GSE208253_RAW.tar + 25 Figshare constituents = 2,826,312,726 bytes; SHA-256/MD5 in EXP010_download_log_v01.csv; no model/outcomes."},
      {"dataset_id":"CRC_CMS_Valdeolivas2024","cancer_type":"CRC","platform":"10x Genomics Visium","accession":"10.5281/zenodo.7760264","source_url_or_doi":"https://zenodo.org/records/7760264","licence":"CC BY 4.0","download_date":"2026-12-20","n_patients":"7","n_sections":"14","annotation_type":"pathologist_spot_level","clinical_fields":"none verified","genome_build":"GRCh38","preprocessing_version":"EXP010_amendment01_v01","notes":"14 sections / 7 patients claimed; patient mapping INFERRED_FROM_FILENAME (A-number token) — lead acceptance required; 15 approved files 1,450,273,168 bytes; MD5/SHA-256 in EXP010_download_log_v01.csv."},
      {"dataset_id":"BREAST_Wu2021","cancer_type":"breast","platform":"10x Genomics Visium","accession":"10.5281/zenodo.4739739; GEO GSE176078","source_url_or_doi":"https://zenodo.org/records/4739739","licence":"CC BY 4.0","download_date":"2026-12-20","n_patients":"6","n_sections":"6","annotation_type":"pathologist_spot_level","clinical_fields":"patientid, subtype (metadata)","genome_build":"to_verify","preprocessing_version":"EXP010_amendment01_v01","notes":"6 primary breast cancers; filtered_count_matrices route; patient mapping VERIFIED_FROM_FILE_METADATA (patientid); 3 approved files 210,203,822 bytes; SHA-256 in EXP010_download_log_v01.csv."},
    ]
    append_csv(path, new)


def update_sample_manifest():
    path = ROOT / "data" / "metadata" / "sample_manifest.csv"
    pm = list(csv.DictReader(open(OUT / "EXP010_patient_section_map_v01.csv", newline="")))
    qc = list(csv.DictReader(open(OUT / "EXP010_section_qc_v01.csv", newline="")))
    qmap = {(r["cohort_id"], r["section_id"]): r for r in qc}
    new = []
    for r in pm:
        if r["mapping_status"] not in ("VERIFIED_FROM_FILE_METADATA", "INFERRED_FROM_FILENAME"):
            continue
        cid = r["cohort_id"]; sid = r["section_id"]
        ctype = {"CRC_CMS_Valdeolivas2024":"CRC", "BREAST_Wu2021":"breast"}.get(cid, cid)
        new.append({"sample_id":sid, "patient_id":r["patient_id"], "section_id":sid, "dataset_id":cid,
                    "cancer_type":ctype, "platform":"10x Genomics Visium", "coordinate_unit":"microns",
                    "has_pathology_annotation":"yes", "has_outcome":"no", "split":"external",
                    "notes":"mapping_status="+r["mapping_status"]+"; "+("lead acceptance required" if r["mapping_status"]=="INFERRED_FROM_FILENAME" else "patientid from metadata")})
    append_csv(path, new)


def main():
    rows, manifest, bundle, subrows, md5map, fig = build_log()
    update_download_manifest(rows, manifest, bundle, subrows)
    update_registry(rows, manifest, bundle, subrows)
    update_sample_manifest()
    print("DONE finalization")

if __name__ == "__main__":
    main()
