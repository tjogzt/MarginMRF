#!/usr/bin/env python3
# Purpose: Append manifest benchmark stage b (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Build Stage B artifact manifest, refresh the one changed Stage A test row, and append Stage B deliverables to OUTPUT_MANIFEST."""
from __future__ import annotations
import csv, hashlib, io, json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
MANIFEST = ROOT / "results" / "OUTPUT_MANIFEST.csv"
META = ROOT / "results" / "metrics"
FIGS = ROOT / "results" / "figures" / "source_data"
UPDATE_LOG = EXP / "EXP016_manifest_update_log_v01.csv"
ARTIFACT = SB / "STAGE_B_ARTIFACT_MANIFEST_v01.csv"
EXPECTED_OLD_ROWS = 319
EXPECTED_OLD_SHA = "6fc571014575aaabe3217012e36c1548b4cfd71888f54c7888ed30069e8dea83"
DATE = "2026-12-22"
EXPERIMENT = "TASK018_published_method_benchmark_stage_b"
CONFIG = "docs/tasks/TASK018_STAGE_B_APPROVAL.md"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""): h.update(chunk)
    return h.hexdigest()


def main():
    raw0 = MANIFEST.read_bytes()
    lines0 = raw0.splitlines(keepends=True)
    assert len(lines0) - 1 == EXPECTED_OLD_ROWS
    old_sha = hashlib.sha256(raw0).hexdigest()
    assert old_sha == EXPECTED_OLD_SHA
    header = lines0[0].decode().strip()
    assert header == "file,sha256,experiment,producing_script,config,recorded_date,status"

    # 1) Full Stage B intermediate artifact manifest (each file under stage_b, excluding this manifest itself).
    art_rows = []
    for p in sorted(SB.rglob("*")):
        if not p.is_file() or p == ARTIFACT or "__pycache__" in p.parts: continue
        art_rows.append({"file": str(p.relative_to(ROOT)), "sha256": sha(p), "bytes": p.stat().st_size,
                         "experiment": EXPERIMENT, "recorded_date": DATE})
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(art_rows).to_csv(ARTIFACT, index=False)
    print("wrote artifact manifest", ARTIFACT, "files", len(art_rows))
    assert len(art_rows) >= 1400

    # 2) Refresh the single pre-existing Stage A acceptance-test row and record the old/new hash openly.
    old = {}
    for ln in lines0[1:]:
        r = next(csv.reader([ln.decode()])); old[r[0]] = r
    changed = "tests/87_test_benchmark_stage_a_protocol.py"
    new_t = sha(ROOT / changed)
    old_t = old[changed][1]
    assert old_t != new_t
    upd = pd.DataFrame([{"file": changed, "old_sha256": old_t, "new_sha256": new_t,
                         "reason": "Stage A acceptance test updated to expect the approved Stage B RUN_REPORT",
                         "stage_a_manifest_rows": EXPECTED_OLD_ROWS, "stage_a_manifest_sha256": EXPECTED_OLD_SHA,
                         "recorded_date": DATE}])
    # Write deterministic output table for provenance tracking.
    upd.to_csv(UPDATE_LOG, index=False)

    # 3) New Stage B deliverable rows (per-fit artifacts are covered by the Stage B artifact manifest).
    files = [
        "experiments/EXP016_published_benchmark/RUN_REPORT.md",
        "experiments/EXP016_published_benchmark/EXP016_stage_b_validation_v01.json",
        "experiments/EXP016_published_benchmark/EXP016_stage_b_pytest_stdout_v01.txt",
        "experiments/EXP016_published_benchmark/EXP016_stage_b_pytest_stderr_v01.txt",
        "experiments/EXP016_published_benchmark/EXP016_manifest_update_log_v01.csv",
        "manuscript/main/claim_evidence_ledger_addendum_v01.csv",
        "experiments/EXP016_published_benchmark/stage_b/tasks_v01.csv",
        "experiments/EXP016_published_benchmark/stage_b/run_progress_v01.json",
        "experiments/EXP016_published_benchmark/stage_b/concurrency_log_v01.csv",
        "experiments/EXP016_published_benchmark/stage_b/inputs/catalog_v01.csv",
        "experiments/EXP016_published_benchmark/stage_b/inputs/INPUT_MANIFEST_v01.json",
        "experiments/EXP016_published_benchmark/stage_b/STAGE_B_ARTIFACT_MANIFEST_v01.csv",
        "experiments/EXP016_published_benchmark/stage_b/run_logs/gate_stdout_v01.txt",
        "experiments/EXP016_published_benchmark/stage_b/run_logs/gate_stderr_v01.txt",
        "experiments/EXP016_published_benchmark/stage_b/run_logs/main_stdout_v01.txt",
        "experiments/EXP016_published_benchmark/stage_b/run_logs/main_stderr_v01.txt",
        "scripts/56_build_benchmark_stage_b_inputs.py", "scripts/57_run_bayesspace_stage_b.R",
        "scripts/58_run_python_stage_b_worker.py", "scripts/59_orchestrate_benchmark_stage_b.py",
        "scripts/60_compute_benchmark_stage_b_outcomes.py", "scripts/61_package_benchmark_stage_b.py",
        "scripts/62_append_manifest_benchmark_stage_b.py", "scripts/63_build_benchmark_claim_addendum.py",
        "tests/88_test_benchmark_stage_b.py",
    ]
    files += [str(p.relative_to(ROOT)) for p in sorted(META.glob("EXP016*.csv"))]
    files += [str(p.relative_to(ROOT)) for p in sorted(FIGS.glob("EXP016*.csv"))]
    # de-duplicate, preserve order
    files = list(dict.fromkeys(files))
    for f in files:
        assert (ROOT / f).exists(), f
        assert f not in old, "new Stage B file already in old manifest: " + f

    # 4) Update the one old test row in place (recorded via update log, then append all new rows).
    new_lines = []
    for ln in lines0[1:]:
        r = next(csv.reader([ln.decode()]))
        if r[0] == changed:
            r[1] = new_t
            buf = io.StringIO(); csv.writer(buf, lineterminator="\n").writerow(r); new_lines.append(buf.getvalue())
        else:
            new_lines.append(ln.decode())
    new_rows = []
    for f in files:
        buf = io.StringIO(); csv.writer(buf, lineterminator="\n").writerow([f, sha(ROOT / f), EXPERIMENT, "TASK018_stage_b", CONFIG, DATE, "original"]); new_rows.append(buf.getvalue())
    out = lines0[0].decode() + "".join(new_lines) + "".join(new_rows)
    MANIFEST.write_text(out)
    # Read frozen source data or metrics from the project root.
    m = pd.read_csv(MANIFEST)
    assert len(m) == EXPECTED_OLD_ROWS + len(files)
    assert m.file.is_unique
    bad = [f for f, h in zip(m.file, m.sha256) if sha(ROOT / f) != h]
    assert not bad, bad[:10]
    print("manifest rows now", len(m), "appended", len(files), "updated-old", 1)
    print("new manifest sha256", sha(MANIFEST))
    print("old manifest sha256", old_sha)
    # Read frozen source data or metrics from the project root.
    print("new artifact manifest rows", len(pd.read_csv(ARTIFACT)))
    print("all hashes verified")


if __name__ == "__main__":
    main()
