#!/usr/bin/env python3
# Purpose: Download external cohorts (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 approved-file downloader and integrity recorder (20 manifest items).

Uses curl with explicit resume, exact byte checks, SHA-256 and source MD5 checks.
Figshare OSCC constituent files are official API-listed files of version 1;
IPv4 is forced because the default route returned 403. No other URLs are used.
"""
from __future__ import annotations

import json
import subprocess
import sys
import hashlib
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from threading import Lock

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "configs" / "EXP010_config_v01.json"
MANIFEST = ROOT / "results" / "metrics" / "TASK010_download_manifest.csv"
LOGPATH = ROOT / "results" / "metrics" / "EXP010_download_log_v01.csv"
FIGRES = ROOT / "experiments" / "EXP010_external_ingestion_qc" / "figshare_20304456_resolution_v01.json"
PROGRESS = ROOT / "experiments" / "EXP010_external_ingestion_qc" / "download_progress_v01.json"
LOG_COLS = ["cohort_id","manifest_file_name","downloaded_file_name","source_url","expected_bytes","actual_bytes","size_match","sha256","source_md5","md5_match","download_started","download_finished","local_path","status","notes"]
_lock = Lock()


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def hash_file(path, alg):
    h = hashlib.new(alg)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_config():
    return json.loads(CONFIG.read_text())


def validate_manifest(cfg):
    import csv
    with open(MANIFEST, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 20, len(rows)
    assert all(r["approval_status"] == "APPROVED" for r in rows)
    total = sum(int(r["file_size"]) for r in rows)
    assert total == 4486789716 == cfg["approved_total_bytes"], total
    assert cfg["outcomes_computed"] is False
    return rows


def get_zenodo_md5():
    import requests
    out = {}
    for rid in (7760264, 4739739):
        j = requests.get(f"https://zenodo.org/api/records/{rid}", timeout=60).json()
        for f in j["files"]:
            c = f.get("checksum", "")
            if c.startswith("md5:"):
                out[f["key"]] = c.split(":", 1)[1]
    return out


def curl(cmd, timeout_s=3600):
    cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout_s)
    return cp.returncode, cp.stdout.strip(), cp.stderr.strip()


def download_one(task, state):
    target = Path(task["local_path"])
    target.parent.mkdir(parents=True, exist_ok=True)
    expected = int(task["expected_bytes"])
    part = target.with_name(target.name + ".part")
    started = now()
    actual = target.stat().st_size if target.exists() else (part.stat().st_size if part.exists() else 0)
    # Idempotence: if a completed file is already exact-size and hash-checkable, skip curl.
    skip = False
    if target.exists() and target.stat().st_size == expected:
        if not task.get("source_md5"):
            skip = True
        else:
            md5 = hash_file(target, "md5")
            skip = (md5.lower() == task["source_md5"].lower())
        if skip:
            sha = hash_file(target, "sha256")
            md5v = hash_file(target, "md5") if task.get("source_md5") else ""
            row = {"cohort_id": task["cohort_id"], "manifest_file_name": task["manifest_file_name"],
                   "downloaded_file_name": task["downloaded_file_name"], "source_url": task["source_url"],
                   "expected_bytes": expected, "actual_bytes": expected, "size_match": "yes",
                   "sha256": sha, "source_md5": task.get("source_md5") or "NOT_AVAILABLE",
                   "md5_match": ("yes" if md5v.lower() == task["source_md5"].lower() else "no") if task.get("source_md5") else "NOT_AVAILABLE",
                   "download_started": started, "download_finished": now(), "local_path": str(target.relative_to(ROOT)),
                   "status": "COMPLETE", "notes": "pre-existing verified file; skipped download"}
            return row
    # Download to .part. Use IPv4 for Figshare (default route 403), otherwise normal curl.
    curlcmd = ["curl", "-sS", "-L", "--fail", "--retry", "5", "--retry-delay", "2",
               "--continue-at", "-", "--max-time", "3600", "--connect-timeout", "30",
               "--output", str(part)]
    if task.get("figshare"):
        curlcmd.append("-4")
    curlcmd.append(task["source_url"])
    rc, out, err = curl(curlcmd)
    finished = now()
    if rc != 0:
        return {"cohort_id": task["cohort_id"], "manifest_file_name": task["manifest_file_name"],
                "downloaded_file_name": task["downloaded_file_name"], "source_url": task["source_url"],
                "expected_bytes": expected, "actual_bytes": part.stat().st_size if part.exists() else 0,
                "size_match": "no", "sha256": "", "source_md5": task.get("source_md5") or "NOT_AVAILABLE",
                "md5_match": "NOT_AVAILABLE", "download_started": started, "download_finished": finished,
                "local_path": str(target.relative_to(ROOT)), "status": "FAILED",
                "notes": f"curl rc={rc}; stderr={err[:500]}"}
    actual = part.stat().st_size if part.exists() else -1
    if actual != expected:
        return {"cohort_id": task["cohort_id"], "manifest_file_name": task["manifest_file_name"],
                "downloaded_file_name": task["downloaded_file_name"], "source_url": task["source_url"],
                "expected_bytes": expected, "actual_bytes": actual, "size_match": "no", "sha256": "",
                "source_md5": task.get("source_md5") or "NOT_AVAILABLE", "md5_match": "NOT_AVAILABLE",
                "download_started": started, "download_finished": finished,
                "local_path": str(target.relative_to(ROOT)), "status": "FAILED_SIZE",
                "notes": f"part size {actual} != {expected}; left as .part, not extracted"}
    sha = hash_file(part, "sha256")
    md5v = hash_file(part, "md5")
    md5_match = "not_available"
    if task.get("source_md5"):
        md5_match = "yes" if md5v.lower() == task["source_md5"].lower() else "no"
        if md5_match == "no":
            return {"cohort_id": task["cohort_id"], "manifest_file_name": task["manifest_file_name"],
                    "downloaded_file_name": task["downloaded_file_name"], "source_url": task["source_url"],
                    "expected_bytes": expected, "actual_bytes": actual, "size_match": "yes", "sha256": sha,
                    "source_md5": task["source_md5"], "md5_match": "no", "download_started": started,
                    "download_finished": finished, "local_path": str(target.relative_to(ROOT)),
                    "status": "FAILED_MD5", "notes": "source MD5 mismatch; left as .part"}
    part.replace(target)
    return {"cohort_id": task["cohort_id"], "manifest_file_name": task["manifest_file_name"],
            "downloaded_file_name": task["downloaded_file_name"], "source_url": task["source_url"],
            "expected_bytes": expected, "actual_bytes": actual, "size_match": "yes", "sha256": sha,
            "source_md5": task.get("source_md5") or "NOT_AVAILABLE", "md5_match": md5_match,
            "download_started": started, "download_finished": finished,
            "local_path": str(target.relative_to(ROOT)), "status": "COMPLETE", "notes": task.get("notes", "")}


def main():
    cfg = load_config()
    manifest = validate_manifest(cfg)
    figres = json.loads(FIGRES.read_text())
    assert len(figres["files"]) == 25 and sum(f["size"] for f in figres["files"]) == 2665483286
    zmd5 = get_zenodo_md5()
    tasks = []
    # Standard approved manifest rows (everything except the OSCC Figshare bundle row).
    for r in manifest:
        cid = r["cohort_id"]; name = r["file_name"]
        if cid == "OSCC_Arora2023" and name == "figshare_20304456_v1_full_dataset_bundle":
            continue
        local = ROOT / cfg["raw_dirs"][cid] / name
        md5 = zmd5.get(name)
        if cid == "OSCC_Arora2023":
            md5 = None  # GEO tar has no machine-checkable MD5 in the filelist
        tasks.append({"cohort_id": cid, "manifest_file_name": name, "downloaded_file_name": name,
                      "source_url": r["source_url_or_accession"], "expected_bytes": int(r["file_size"]),
                      "source_md5": md5, "local_path": str(local), "figshare": False,
                      "notes": "approved manifest row"})
    # OSCC Figshare constituents (bundle row -> 25 subrows)
    for fr in figres["files"]:
        name = fr["name"]
        local = ROOT / cfg["raw_dirs"]["OSCC_Arora2023"] / name
        md5 = fr.get("supplied_md5") or fr.get("computed_md5")
        tasks.append({"cohort_id": "OSCC_Arora2023", "manifest_file_name": "figshare_20304456_v1_full_dataset_bundle",
                      "downloaded_file_name": name, "source_url": fr["download_url"],
                      "expected_bytes": int(fr["size"]), "source_md5": md5,
                      "local_path": str(local), "figshare": True,
                      "notes": "Figshare constituent of approved bundle; official API file id " + str(fr["id"])})
    print("tasks", len(tasks), "total expected", sum(t["expected_bytes"] for t in tasks), flush=True)
    results = []
    # Run with moderate concurrency; hashes computed per completed file.
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(download_one, t, None): (i, t) for i, t in enumerate(tasks)}
        for fut in as_completed(futs):
            i, t = futs[fut]
            try:
                row = fut.result()
            except Exception as exc:
                row = {"cohort_id": t["cohort_id"], "manifest_file_name": t["manifest_file_name"],
                       "downloaded_file_name": t["downloaded_file_name"], "source_url": t["source_url"],
                       "expected_bytes": t["expected_bytes"], "actual_bytes": 0, "size_match": "no",
                       "sha256": "", "source_md5": t.get("source_md5") or "NOT_AVAILABLE",
                       "md5_match": "NOT_AVAILABLE", "download_started": "", "download_finished": now(),
                       "local_path": "", "status": "FAILED_EXCEPTION", "notes": repr(exc)}
            results.append(row)
            print(f"[{len(results)}/{len(tasks)}] {row['status']} {row['cohort_id']} {row['downloaded_file_name']} {row['actual_bytes']}", flush=True)
            PROGRESS.write_text(json.dumps(results, indent=2) + "\n")
    # Build ordered final rows: non-fig rows in manifest order, bundle aggregate, fig subrows.
    bykey = {(r["manifest_file_name"], r["downloaded_file_name"]): r for r in results}
    final = []
    for r in manifest:
        if r["file_name"] == "figshare_20304456_v1_full_dataset_bundle":
            continue
        final.append(bykey[(r["file_name"], r["file_name"])])
    sub = [bykey[("figshare_20304456_v1_full_dataset_bundle", f["name"])] for f in figres["files"]]
    ok_sub = [x for x in sub if x["status"] == "COMPLETE"]
    total = sum(int(x["actual_bytes"]) for x in sub)
    aggregate_sha = hashlib.sha256("".join(f"{x['sha256']}  {x['downloaded_file_name']}\n" for x in sorted(sub, key=lambda z: z["downloaded_file_name"])).encode()).hexdigest()
    bundle_row = {"cohort_id": "OSCC_Arora2023", "manifest_file_name": "figshare_20304456_v1_full_dataset_bundle",
                  "downloaded_file_name": "25 Figshare constituent files (aggregate)", "source_url": figres["doi"],
                  "expected_bytes": 2665483286, "actual_bytes": total,
                  "size_match": "yes" if total == 2665483286 else "no", "sha256": aggregate_sha,
                  "source_md5": "NOT_APPLICABLE", "md5_match": "NOT_APPLICABLE",
                  "download_started": min([x["download_started"] for x in sub if x["download_started"]] or [now()]),
                  "download_finished": max([x["download_finished"] for x in sub if x["download_finished"]] or [now()]),
                  "local_path": "data/raw/OSCC_Arora2023", "status": "COMPLETE_25_CONSTITUENTS" if len(ok_sub) == 25 else "INCOMPLETE",
                  "notes": "aggregate SHA256 = SHA256 of sorted 'sha256  filename' lines for the 25 constituents; constituent rows follow"}
    final.append(bundle_row); final.extend(sub)
    import csv
    with open(LOGPATH, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LOG_COLS); w.writeheader(); w.writerows(final)
    ncomplete = sum(1 for x in final if x["status"].startswith("COMPLETE"))
    failed = [x for x in final if not x["status"].startswith("COMPLETE")]
    print("WROTE", len(final), "rows; complete", ncomplete, "failed", len(failed))
    if failed or len(ok_sub) != 25:
        sys.exit(1)
    print("DONE")


if __name__ == "__main__":
    main()
