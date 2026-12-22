#!/usr/bin/env python3
# Purpose: Orchestrate benchmark stage b (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage B orchestrator: 228 independent fits with 8 single-thread workers, atomic checkpoints and resume."""
from __future__ import annotations
import argparse, concurrent.futures, csv, hashlib, json, os, re, subprocess, sys, threading, time
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
SB = EXP / "stage_b"
INP = SB / "inputs"
ATTEMPTS = SB / "attempts"
LABELS = SB / "labels"
PROBS = SB / "prob"
META = SB / "meta"
LOGS = SB / "logs"
RUNLOG = SB / "run_logs"
TASKS = SB / "tasks_v01.csv"
PROGRESS = SB / "run_progress_v01.json"
CONCURRENCY = SB / "concurrency_log_v01.csv"

METHODS = ["BayesSpace", "SpaGCN", "GraphST"]
VERSION = {"BayesSpace": "1.18.4", "SpaGCN": "1.2.2", "GraphST": "1.1.1"}
WORKERS = {
    "BayesSpace": ROOT / "scripts" / "57_run_bayesspace_stage_b.R",
    "SpaGCN": ROOT / "scripts" / "58_run_python_stage_b_worker.py",
    "GraphST": ROOT / "scripts" / "58_run_python_stage_b_worker.py",
}
TERMINAL = {"success", "failed", "invalid_output", "timeout"}


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def sha_bytes(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def label_hash(df):
    z = df[["spot_id", "domain"]].copy()
    z["spot_id"] = z["spot_id"].astype(str)
    z["domain"] = z["domain"].astype(str).str.strip()
    z = z.sort_values("spot_id").reset_index(drop=True)
    return hashlib.sha256("\n".join(z.spot_id + "\t" + z.domain).encode()).hexdigest()


def atomic_json(path, obj):
    tmp = str(path) + ".tmp"
    Path(tmp).write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def make_tasks():
    # Read frozen source data or metrics from the project root.
    cat = pd.read_csv(INP / "catalog_v01.csv")
    assert len(cat) == 38 and int(cat.n_spots.sum()) == 62844
    assert int(cat.is_largest_gate.sum()) == 1
    rows = []
    for _, r in cat.iterrows():
        for m in METHODS:
            for k in [4, 2]:
                gate = bool(r.is_largest_gate) and k == 4
                rows.append({
                    "task_id": f"{r.section_key}__{m}__K{k}",
                    "phase": "gate" if gate else "main",
                    "section_key": r.section_key, "cohort_id": r.cohort_id,
                    "section_id": r.section_id, "patient_id": r.patient_id,
                    "label_set": r.label_set, "method": m, "K": int(k), "seed": 0,
                    "is_largest_gate": gate, "n_spots": int(r.n_spots), "n_genes": int(r.n_genes),
                    "n_eval_edges": int(r.n_eval_edges), "n_boundary_edges": int(r.n_boundary_edges),
                    "bayesspace_platform": r.bayesspace_platform,
                })
    t = pd.DataFrame(rows)
    assert len(t) == 228 and t.task_id.is_unique
    # Gate first, then remaining tasks by descending section size for makespan; method order and K order break ties.
    order = {m: i for i, m in enumerate(METHODS)}
    t["_m"] = t.method.map(order)
    gate = t[t.phase == "gate"].sort_values("_m")
    main = t[t.phase == "main"].sort_values(["n_spots", "_m", "K"], ascending=[False, True, False])
    t = pd.concat([gate, main]).drop(columns="_m").reset_index(drop=True)
    t["schedule_order"] = np.arange(1, len(t) + 1)
    # Write deterministic output table for provenance tracking.
    t.to_csv(TASKS, index=False)
    return t


def load_tasks():
    if not TASKS.exists(): return make_tasks()
    # Read frozen source data or metrics from the project root.
    t = pd.read_csv(TASKS)
    assert len(t) == 228
    return t


def parse_time(stderr, wall):
    peak = None
    m = re.search(r"(\d+)\s+maximum resident set size", stderr or "")
    if m: peak = int(m.group(1)) / (1024.0 * 1024.0)
    m = re.search(r"([0-9.]+)\s+real", stderr or "")
    treal = float(m.group(1)) if m else wall
    return float(treal), peak


def terminal_read(tid):
    p = ATTEMPTS / (tid + ".json")
    if not p.exists(): return None
    try:
        r = json.loads(p.read_text())
        return r if r.get("status") in TERMINAL else None
    except Exception:
        return None


def progress_snapshot(mode, workers, planned, skipped, done_statuses, completed_this_run, min_avail_gb, started_run):
    status_counts = {}
    for n in METHODS:
        # Read frozen source data or metrics from the project root.
        z = pd.read_csv(TASKS)
        break
    # derive from records only on disk so resumed counts are exact
    sc = {}; by_method = {}
    # Read frozen source data or metrics from the project root.
    for tid in pd.read_csv(TASKS).task_id:
        r = terminal_read(tid)
        if r is None: continue
        s = r.get("status", "unknown"); sc[s] = sc.get(s, 0) + 1
        by_method.setdefault(r.get("method", ""), {}).setdefault(s, 0); by_method[r.get("method", "")][s] += 1
    out = {"updated_at": now(), "mode": mode, "workers_this_run": workers,
           "planned": int(planned), "already_terminal_at_start": int(skipped),
           "completed_this_run": int(completed_this_run),
           "terminal_total": int(sum(sc.values())), "expected_total": 228,
           "status_counts": sc, "status_by_method": by_method,
           "min_available_gib_this_run": min_avail_gb,
           "started_at": started_run, "outcome_metrics_computed": False}
    atomic_json(PROGRESS, out)
    return out


def append_concurrency(mode, requested, effective, n_to_run, avail_gb):
    new = not CONCURRENCY.exists()
    with CONCURRENCY.open("a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["timestamp", "mode", "workers_requested", "workers_effective", "n_to_run", "available_gib"])
        w.writerow([now(), mode, requested, effective, n_to_run, round(avail_gb, 2) if avail_gb is not None else ""])


def run_one(task, timeout, concurrency):
    t = task.to_dict()
    tid = t["task_id"]; m = t["method"]; k = int(t["K"])
    rec_path = ATTEMPTS / (tid + ".json")
    label_path = LABELS / (tid + ".csv")
    prob_path = PROBS / (tid + ".npy")
    meta_path = META / (tid + ".json")
    out_stdout = LOGS / (tid + ".stdout.txt")
    out_stderr = LOGS / (tid + ".stderr.txt")
    started = now(); t_start = time.perf_counter()
    env = dict(os.environ)
    env.update({"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                "PYTHONHASHSEED": "0", "PYTHONUNBUFFERED": "1", "KMP_DUPLICATE_LIB_OK": "TRUE"})
    if m == "BayesSpace":
        cmd = ["/usr/bin/time", "-l", "Rscript", str(WORKERS[m]), "--section-key", t["section_key"],
               "--k", str(k), "--platform", t["bayesspace_platform"], "--labels-out", str(label_path),
               "--meta-out", str(meta_path)]
    else:
        cmd = ["/usr/bin/time", "-l", sys.executable, str(WORKERS[m]), "--method", m.lower(),
               "--section-key", t["section_key"], "--k", str(k), "--labels-out", str(label_path),
               "--meta-out", str(meta_path)]
        if m == "SpaGCN":
            cmd += ["--prob-out", str(prob_path)]
    rec = {**t, "method_version": VERSION[m], "status": "failed", "exit_code": None,
           "n_workers_used": int(concurrency), "started_at": started,
           "attempts_json": str(rec_path.relative_to(ROOT)), "output_file": str(label_path.relative_to(ROOT)),
           "worker_meta_file": str(meta_path.relative_to(ROOT)), "log_stdout": str(out_stdout.relative_to(ROOT)),
           "log_stderr": str(out_stderr.relative_to(ROOT)), "outcome_metrics_computed": False}
    stdout = ""; stderr = ""
    try:
        p = subprocess.run(cmd, cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           text=True, timeout=timeout)
        wall = time.perf_counter() - t_start
        stdout = p.stdout or ""; stderr = p.stderr or ""
        rec["exit_code"] = int(p.returncode); rec["runtime_sec"] = round(wall, 4)
        treal, peak = parse_time(stderr, wall)
        rec["time_real_sec"] = round(treal, 4)
        rec["peak_rss_mb"] = round(peak, 2) if peak is not None else None
        meta = json.loads(meta_path.read_text()) if meta_path.exists() else None
        rec["worker_status"] = meta.get("status") if isinstance(meta, dict) else None
        if p.returncode != 0:
            rec["status"] = "failed"
            rec["failure_reason"] = "worker_exit_code_%d" % p.returncode
            if isinstance(meta, dict) and meta.get("error"): rec["failure_reason"] = meta["error"]
            rec["stderr_tail"] = "\n".join(stderr.strip().splitlines()[-10:])
        else:
            rec["stage"] = meta.get("stage") if isinstance(meta, dict) else None
            if not label_path.exists():
                rec["status"] = "invalid_output"; rec["failure_reason"] = "labels_file_missing"
            else:
                # Read frozen source data or metrics from the project root.
                df = pd.read_csv(label_path)
                rec["n_output_spots"] = int(len(df))
                rec["n_domains"] = int(df["domain"].nunique()) if "domain" in df.columns else None
                rec["domain_counts"] = {str(kk): int(vv) for kk, vv in
                                        df["domain"].value_counts().sort_index().items()} if "domain" in df.columns else {}
                rec["labels_sha256"] = label_hash(df)
                # Read frozen source data or metrics from the project root.
                coords = pd.read_csv(INP / "sections" / t["section_key"] / "coords.tsv", sep="\t", usecols=["spot_id"])
                expected = set(coords["spot_id"].astype(str)); got = set(df["spot_id"].astype(str))
                rec["spot_ids_ok"] = bool(expected == got and len(df) == len(expected) and df.spot_id.nunique() == len(df))
                if not rec["spot_ids_ok"]:
                    rec["status"] = "invalid_output"; rec["failure_reason"] = "spot_ids_or_row_count_mismatch"
                elif rec["n_domains"] != k:
                    rec["status"] = "invalid_output"; rec["failure_reason"] = "n_domains_%d_ne_K_%d" % (rec["n_domains"], k)
                elif isinstance(meta, dict) and meta.get("status") != "success":
                    rec["status"] = "invalid_output"; rec["failure_reason"] = "worker_meta_not_success"
                else:
                    rec["status"] = "success"
                if isinstance(meta, dict):
                    for key in ["l", "prob_shape", "prob_finite", "prob_rowsum_max_abs",
                                "embedding_shape", "embedding_finite", "embedding_absmax",
                                "emb_pca_shape", "emb_pca_finite", "emb_pca_absmax",
                                "platform", "n_pcs", "n_matched_genes", "preprocess_sec", "cluster_sec"]:
                        if key in meta: rec[key] = meta[key]
            if isinstance(meta, dict) and meta.get("status") == "invalid_output":
                rec["status"] = "invalid_output"; rec["failure_reason"] = meta.get("error", "worker_invalid_output")
    except subprocess.TimeoutExpired as e:
        wall = time.perf_counter() - t_start
        rec["status"] = "timeout"; rec["failure_reason"] = "attempt_timeout_%ss" % timeout
        rec["runtime_sec"] = round(wall, 4); rec["exit_code"] = None
        stdout = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        stderr = (e.stderr or b"").decode() if isinstance(e.stderr, bytes) else (e.stderr or "")
        rec["stderr_tail"] = "\n".join(stderr.strip().splitlines()[-10:])
    except Exception as e:
        rec["status"] = "failed"; rec["failure_reason"] = repr(e)
        rec["runtime_sec"] = round(time.perf_counter() - t_start, 4)
        rec["stderr_tail"] = str(e)
    # atomic logs then atomic record
    try:
        tmp = str(out_stdout) + ".tmp"; Path(tmp).write_text(stdout); os.replace(tmp, out_stdout)
        tmp = str(out_stderr) + ".tmp"; Path(tmp).write_text(stderr); os.replace(tmp, out_stderr)
    except Exception:
        pass
    rec["completed_at"] = now()
    rec["outcome_metrics_computed"] = False
    atomic_json(rec_path, rec)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["gate", "remaining", "all", "status"], default="status")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--write-tasks", action="store_true")
    a = ap.parse_args()
    for d in [SB, INP, ATTEMPTS, LABELS, PROBS, META, LOGS, RUNLOG]: d.mkdir(parents=True, exist_ok=True)
    if a.write_tasks:
        t = make_tasks(); print("wrote tasks", len(t), "gate", int((t.phase == "gate").sum()))
        if a.mode == "status": return
    t = load_tasks()
    if a.mode == "status":
        sc = {}; by = {};
        for tid in t.task_id:
            r = terminal_read(tid)
            if r is None: continue
            s = r.get("status"); sc[s] = sc.get(s, 0) + 1
            by.setdefault(r.get("method", ""), {}).setdefault(s, 0); by[r.get("method", "")][s] += 1
        print(json.dumps({"terminal": sum(sc.values()), "expected": 228, "status_counts": sc, "by_method": by}, indent=2))
        return
    if a.mode == "gate":
        todo = t[t.phase == "gate"].copy()
        default_workers = 3
    elif a.mode == "remaining":
        todo = t[t.phase == "main"].copy(); default_workers = 8
    else:
        todo = t.copy(); default_workers = 8
    workers = int(a.workers or default_workers)
    # resume: skip every terminal record (success, failure, invalid_output or timeout)
    before = {tid: terminal_read(tid) for tid in todo.task_id}
    todo = todo[[before[tid] is None for tid in todo.task_id]].copy()
    skipped = int(len(before) - len(todo))
    print("MODE", a.mode, "task_pool", int(len(before)), "already_terminal", skipped,
          "to_run", len(todo), "workers", workers, "timeout", a.timeout, flush=True)
    if len(todo) == 0:
        print("nothing to run", flush=True); return
    try:
        import psutil
        avail0 = psutil.virtual_memory().available / (1024**3)
    except Exception:
        avail0 = None
    append_concurrency(a.mode, a.workers or default_workers, workers, len(todo), avail0)
    state = {"done": 0, "success": 0, "failed": 0, "other": 0, "min_avail": avail0, "stop": False}
    lock = threading.Lock()
    started_run = now()

    def monitor():
        try:
            import psutil
            while not state["stop"]:
                v = psutil.virtual_memory().available / (1024**3)
                with lock:
                    if state["min_avail"] is None or v < state["min_avail"]: state["min_avail"] = v
                time.sleep(5)
        except Exception:
            return

    th = threading.Thread(target=monitor, daemon=True); th.start()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_one, row, a.timeout, workers): row.task_id for _, row in todo.iterrows()}
        for fut in concurrent.futures.as_completed(futs):
            tid = futs[fut]
            try:
                rec = fut.result()
            except Exception as e:
                rec = {"task_id": tid, "status": "failed", "failure_reason": repr(e)}
            results.append(rec)
            with lock:
                state["done"] += 1
                if rec.get("status") == "success": state["success"] += 1
                elif rec.get("status") == "failed": state["failed"] += 1
                else: state["other"] += 1
            print("PROGRESS", state["done"], "/", len(todo), "status", rec.get("status"),
                  tid, "wall_s", rec.get("runtime_sec"), "rss_mb", rec.get("peak_rss_mb"),
                  "this_run_success", state["success"], "failed", state["failed"], "other", state["other"], flush=True)
            snap = progress_snapshot(a.mode, workers, len(todo), skipped, state["done"], state["done"],
                                     state["min_avail"], started_run)
            if state["done"] % 5 == 0 or state["done"] == len(todo): print("COUNTS", json.dumps(snap["status_counts"]), flush=True)
    state["stop"] = True; th.join(timeout=2)
    snap = progress_snapshot(a.mode, workers, len(todo), skipped, state["done"], state["done"], state["min_avail"], started_run)
    print("DONE_MODE", a.mode, json.dumps(snap, indent=2), flush=True)
    # gate threshold check: report only; caller must not continue automatically if triggered
    if a.mode == "gate":
        recs = [terminal_read(x) for x in t[t.phase == "gate"].task_id]
        flags = []
        for r in recs:
            if r is None: flags.append({"task_id": None, "reason": "missing_gate_record"}); continue
            w = float(r.get("runtime_sec") or 0); mem = float(r.get("peak_rss_mb") or 0)
            if w > 1800 or mem > 32768:
                flags.append({"task_id": r["task_id"], "runtime_sec": w, "peak_rss_mb": mem})
        print("GATE_THRESHOLD_FLAGS", json.dumps(flags), flush=True)

if __name__ == "__main__":
    main()
