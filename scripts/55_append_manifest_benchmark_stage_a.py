#!/usr/bin/env python3
# Purpose: Append manifest benchmark stage a (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Append TASK018 Stage A files to results/OUTPUT_MANIFEST.csv without rewriting any existing row."""
from __future__ import annotations
import csv, hashlib, io
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "results" / "OUTPUT_MANIFEST.csv"
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
EXPERIMENT = "TASK018_published_method_benchmark_stage_a"
CONFIG = "docs/tasks/TASK018_published_method_benchmark.md"
DATE = "2026-12-22"


def main():
    raw0 = MANIFEST.read_bytes()
    lines0 = raw0.splitlines(keepends=True)
    had = len(lines0) - 1
    assert raw0.endswith(b"\n")
    assert lines0[0].decode().strip() == "file,sha256,experiment,producing_script,config,recorded_date,status"
    old_prefix_sha = hashlib.sha256(raw0).hexdigest()
    print("old manifest rows", had, "sha256", old_prefix_sha)
    # Assert the old prefix is the accepted TASK017 state: 228 rows, as recorded before Stage A.
    assert had == 228

    files = [ROOT / "configs" / "EXP016_config_v01.json"]
    files += sorted(p for p in EXP.rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    for name in ["49_prepare_benchmark_stage_a.py", "50_run_bayesspace_stage_a_smoke.R",
                 "51_run_python_stage_a_smoke.py", "52_orchestrate_benchmark_stage_a.py",
                 "53_apply_benchmark_protocol_amendment.py", "54_collate_benchmark_stage_a.py",
                 "55_append_manifest_benchmark_stage_a.py"]:
        files.append(ROOT / "scripts" / name)
    files.append(ROOT / "tests" / "87_test_benchmark_stage_a_protocol.py")
    rel = [str(p.relative_to(ROOT)) for p in files]
    assert len(rel) == len(set(rel))

    old_rows = {}
    for ln in lines0[1:]:
        row = next(csv.reader([ln.decode()]))
        old_rows[row[0]] = row[1]
    add = []
    for f in rel:
        p = ROOT / f
        assert p.exists(), f
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if f in old_rows:
            assert old_rows[f] == h, ("old path differs (do not rewrite)", f)
            continue
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow([f, h, EXPERIMENT, "TASK018_stage_a", CONFIG, DATE, "original"])
        add.append(buf.getvalue())
    if add:
        with MANIFEST.open("ab") as fh:
            fh.write("".join(add).encode())
    raw1 = MANIFEST.read_bytes()
    lines1 = raw1.splitlines(keepends=True)
    assert raw1[:len(raw0)] == raw0, "existing manifest prefix changed"
    assert len(lines1) - 1 == had + len(add)
    print("appended", len(add), "rows; manifest rows now", len(lines1) - 1)
    print("new manifest sha256", hashlib.sha256(raw1).hexdigest())
    print("old prefix sha256 verified unchanged", old_prefix_sha)


if __name__ == "__main__":
    main()
