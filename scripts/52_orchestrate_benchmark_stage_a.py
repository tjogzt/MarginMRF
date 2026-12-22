#!/usr/bin/env python3
# Purpose: Orchestrate benchmark stage a (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage A: run one-section A1 smoke attempts and capture runtime, memory, output shape and seed repeatability."""
from __future__ import annotations
import argparse, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
INP = EXP / "smoke_inputs"
OUT = EXP / "smoke_outputs"
LOG = EXP / "smoke_logs"
PY_WORKER = ROOT / "scripts" / "51_run_python_stage_a_smoke.py"
BS_WORKER = ROOT / "scripts" / "50_run_bayesspace_stage_a_smoke.R"
META = {"BayesSpace": "1.18.4", "SpaGCN": "1.2.2", "GraphST": "1.1.1"}
ATTEMPTS = {"K4": (4, "K4"), "K2": (2, "K2"), "K4_repeat": (4, "K4_repeat")}

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def label_hash(df):
    z = df[["spot_id", "domain"]].copy()
    z["spot_id"] = z["spot_id"].astype(str)
    z["domain"] = z["domain"].astype(str).str.strip()
    z = z.sort_values("spot_id").reset_index(drop=True)
    s = "\n".join(z.spot_id + "\t" + z.domain)
    return hashlib.sha256(s.encode()).hexdigest()

def parse_time(stderr, wall):
    peak = None
    m = re.search(r"(\d+)\s+maximum resident set size", stderr or "")
    if m: peak = int(m.group(1)) / (1024.0 * 1024.0)
    m = re.search(r"([0-9.]+)\s+real", stderr or "")
    treal = float(m.group(1)) if m else wall
    return float(treal), peak

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=list(META))
    ap.add_argument("--attempts", default="K4,K2,K4_repeat")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True); LOG.mkdir(parents=True, exist_ok=True)
    # Read frozen source data or metrics from the project root.
    coords = pd.read_csv(INP / "A1_coords.tsv", sep="\t")
    spot_ids = coords["spot_id"].astype(str).to_numpy()
    input_manifest = json.loads((INP / "INPUT_MANIFEST_v01.json").read_text())
    env = dict(os.environ)
    env.update({"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "PYTHONHASHSEED": "0", "KMP_DUPLICATE_LIB_OK": "TRUE", "PYTHONUNBUFFERED": "1"})

    for tag in [x.strip() for x in a.attempts.split(",") if x.strip()]:
        k, _ = ATTEMPTS[tag]
        attempt_id = f"{a.method}_{tag}"
        outfile = OUT / f"A1_{a.method}_{tag}_labels.csv"
        log_stdout = LOG / f"{attempt_id}.stdout.txt"
        log_stderr = LOG / f"{attempt_id}.stderr.txt"
        if a.method == "BayesSpace":
            cmd = ["/usr/bin/time", "-l", "Rscript", str(BS_WORKER), "--k", str(k), "--out", str(outfile)]
        else:
            cmd = ["/usr/bin/time", "-l", sys.executable, str(PY_WORKER), "--method", a.method.lower(), "--k", str(k), "--out", str(outfile)]
            if a.method == "SpaGCN":
                probfile = OUT / f"A1_{a.method}_{tag}_prob.npy"
                cmd += ["--prob-out", str(probfile)]
        rec = {"attempt_id": attempt_id, "method": a.method, "method_version": META[a.method],
               "K": int(k), "tag": tag, "seed": 0, "status": "failed", "stage": "launch",
               "input_manifest_sha256": sha(INP / "INPUT_MANIFEST_v01.json"),
               "protocol_sha256": sha(EXP / "PROTOCOL_v01.md"), "config_sha256": sha(ROOT / "configs" / "EXP016_config_v01.json"),
               "n_input_spots": int(len(spot_ids)), "n_input_genes": 2005,
               "output_file": str(outfile.relative_to(ROOT)), "log_stdout": str(log_stdout.relative_to(ROOT)), "log_stderr": str(log_stderr.relative_to(ROOT))}
        t0 = time.perf_counter()
        try:
            p = subprocess.run(cmd, cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=540)
            wall = time.perf_counter() - t0
            log_stdout.write_text(p.stdout or ""); log_stderr.write_text(p.stderr or "")
            rec["exit_code"] = int(p.returncode); rec["runtime_sec"] = round(wall, 4)
            treal, peak = parse_time(p.stderr, wall); rec["time_real_sec"] = round(treal, 4); rec["peak_rss_mb"] = round(peak, 2) if peak is not None else None
            rec["stage"] = "worker_returned"
            if p.returncode != 0:
                rec["status"] = "failed"; rec["failure_reason"] = "worker_exit_code_%d" % p.returncode
                tail = (p.stderr or "").strip().splitlines()[-8:]
                rec["stderr_tail"] = "\n".join(tail)
            else:
                # Parse worker's JSON result line (Python) or R OK line; do not inspect labels against pathology.
                worker = None
                for line in (p.stdout or "").splitlines():
                    if line.startswith("SMOKE_RESULT_JSON:"):
                        worker = json.loads(line.split(":", 1)[1])
                if worker is not None:
                    rec["worker"] = worker
                    if worker.get("status") != "success":
                        rec["status"] = "failed"; rec["failure_reason"] = worker.get("error", "worker_not_success")
                    else:
                        rec["status"] = "success"
                if "BAYESSPACE_SMOKE_OK" in (p.stdout or ""):
                    rec["worker"] = {"status": "success", "method": "BayesSpace"}
                    rec["status"] = "success"
                if rec["status"] != "failed":
                    if not outfile.exists():
                        rec["status"] = "invalid_output"; rec["failure_reason"] = "labels_file_missing"
                    else:
                        # Read frozen source data or metrics from the project root.
                        df = pd.read_csv(outfile)
                        rec["n_output_spots"] = int(len(df))
                        rec["n_domains"] = int(df["domain"].nunique())
                        rec["domain_counts"] = {str(k): int(v) for k, v in df["domain"].value_counts().sort_index().items()}
                        rec["labels_sha256"] = label_hash(df)
                        ok_rows = set(df["spot_id"].astype(str)) == set(spot_ids) and len(df) == len(spot_ids)
                        ok_k = rec["n_domains"] == k
                        rec["spot_order_and_ids_ok"] = bool(ok_rows)
                        if not ok_rows:
                            rec["status"] = "invalid_output"; rec["failure_reason"] = "spot_ids_or_row_count_mismatch"
                        elif not ok_k:
                            rec["status"] = "invalid_output"; rec["failure_reason"] = "n_domains_%d_ne_K_%d" % (rec["n_domains"], k)
                        else:
                            rec["status"] = "success"
                if a.method == "SpaGCN" and rec["status"] == "success":
                    probfile = OUT / f"A1_{a.method}_{tag}_prob.npy"
                    if probfile.exists():
                        prob = np.load(probfile)
                        rec["prob_shape"] = list(map(int, prob.shape)); rec["prob_finite"] = bool(np.isfinite(prob).all())
                        rec["prob_rowsum_max_abs"] = float(np.max(np.abs(prob.sum(axis=1)-1.0))) if prob.ndim == 2 and len(prob) else None
                    else:
                        rec["status"] = "invalid_output"; rec["failure_reason"] = "prob_file_missing"
        except subprocess.TimeoutExpired as e:
            wall = time.perf_counter() - t0
            rec["status"] = "timeout"; rec["failure_reason"] = "attempt_timeout_540s"; rec["runtime_sec"] = round(wall,4)
            rec["exit_code"] = None
            log_stdout.write_text((e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""))
            log_stderr.write_text((e.stderr or b"").decode() if isinstance(e.stderr, bytes) else (e.stderr or ""))
        except Exception as e:
            rec["status"] = "failed"; rec["failure_reason"] = repr(e); rec["runtime_sec"] = round(time.perf_counter() - t0, 4)
        finally:
            rec["completed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
            rec_path = LOG / (attempt_id + ".json")
            rec_path.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
            print("ATTEMPT", attempt_id, rec["status"], "runtime_s", rec.get("runtime_sec"), "peak_rss_mb", rec.get("peak_rss_mb"), "K", k)
            print(json.dumps(rec, sort_keys=True))

if __name__ == "__main__":
    main()
