#!/usr/bin/env python3
# Purpose: Collate benchmark stage a (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Collate the nine successful Stage A smoke attempts into metrics, seed-check and runtime-projection files."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP016_published_benchmark"
LOG = EXP / "smoke_logs"
METHODS = ["BayesSpace", "SpaGCN", "GraphST"]
TAGS = ["K4", "K4_repeat", "K2"]
K_BY_TAG = {"K4": 4, "K4_repeat": 4, "K2": 2}

def main():
    rows = []
    recs = {}
    for m in METHODS:
        for t in TAGS:
            r = json.loads((LOG / f"{m}_{t}.json").read_text())
            recs[(m, t)] = r
            assert r["status"] == "success", (m, t, r["status"])
            assert r["n_output_spots"] == 346 and r["n_input_spots"] == 346
            assert r["n_input_genes"] == 2005
            assert r["n_domains"] == K_BY_TAG[t]
            rows.append({
                "method": m, "method_version": r["method_version"], "K": K_BY_TAG[t],
                "attempt": t, "attempt_id": r["attempt_id"], "seed": r["seed"],
                "status": r["status"], "runtime_sec": r["runtime_sec"], "peak_rss_mb": r["peak_rss_mb"],
                "n_input_spots": r["n_input_spots"], "n_input_genes": r["n_input_genes"],
                "n_output_spots": r["n_output_spots"], "n_domains": r["n_domains"],
                "domain_counts_json": json.dumps(r["domain_counts"], sort_keys=True),
                "labels_sha256": r["labels_sha256"], "output_file": r["output_file"],
                "log_stdout": r["log_stdout"], "log_stderr": r["log_stderr"],
            })
    df = pd.DataFrame(rows)
    # seed control: K4 and its identical-setting repeat only.
    for m in METHODS:
        a = recs[(m, "K4")]["labels_sha256"]; b = recs[(m, "K4_repeat")]["labels_sha256"]
        ok = (a == b)
        df.loc[(df.method == m) & (df.attempt.isin(["K4", "K4_repeat"])), "seed_repeatable"] = "yes" if ok else "no"
        df.loc[(df.method == m) & (df.attempt == "K2"), "seed_repeatable"] = "not_tested"
    extra = {}
    for m in METHODS:
        for t in TAGS:
            r = recs[(m, t)]
            e = {}
            if m == "SpaGCN":
                e = {"l": r["worker"].get("l"), "prob_shape": r.get("prob_shape"), "prob_finite": r.get("prob_finite"), "prob_rowsum_max_abs": r.get("prob_rowsum_max_abs")}
            elif m == "GraphST":
                w = r.get("worker", {})
                e = {"embedding_shape": w.get("embedding_shape"), "embedding_finite": w.get("embedding_finite"), "emb_pca_shape": w.get("emb_pca_shape"), "emb_pca_finite": w.get("emb_pca_finite"), "mclust_seed": 2020}
            extra[(m, t)] = json.dumps(e, sort_keys=True) if e else ""
    df["extra_json"] = [extra[(m, t)] for m, t in zip(df.method, df.attempt)]
    df["notes"] = ""
    df.loc[df.method == "GraphST", "notes"] = "mclust wrapper fixes internal R seed 2020; training seed=0"
    df.loc[df.method == "SpaGCN", "notes"] = "no histology; length scale search_l p=0.5 -> l=97.6652734375"
    df.loc[df.method == "BayesSpace", "notes"] = "ST platform (square); all 2005 matched genes in PCA; MCMC defaults"
    order = {m: i for i, m in enumerate(METHODS)}; torder = {t: i for i, t in enumerate(TAGS)}
    df = df.sort_values(["method", "attempt"], key=lambda c: c.map(order if c.name == "method" else torder)).reset_index(drop=True)
    # Write deterministic output table for provenance tracking.
    df.to_csv(EXP / "STAGE_A_SMOKE_METRICS_v01.csv", index=False)

    # Runtime projection: use mean wall time across the three A1 attempts per method.
    means = {m: float(df.loc[df.method == m, "runtime_sec"].mean()) for m in METHODS}
    # Read frozen source data or metrics from the project root.
    h = pd.read_csv(ROOT / "results/metrics/EXP007_her2st_section_covariates_v01.csv")
    e = pd.read_csv(ROOT / "results/metrics/EXP011_eligibility_v01.csv", dtype={"eligible": str})
    f = pd.read_csv(ROOT / "results/metrics/EXP011_fit_manifest_v01.csv")
    exts = []
    for cohort, ls in [("OSCC_Arora2023", "primary"), ("CRC_CMS_Valdeolivas2024", "primary"), ("BREAST_Wu2021", "S2")]:
        ids = e[(e.cohort_id == cohort) & (e.label_set == ls) & (e.eligible == "yes")].section_id.tolist()
        z = f[(f.cohort_id == cohort) & (f.panel == "epithelial_primary") & (f.section_id.isin(ids))]
        assert len(z) == len(ids), (cohort, ls, len(z), len(ids))
        exts.append(z.n_fit_spots.astype(float))
    n = np.concatenate([h.n_eval_spots.astype(float).values] + [z.values for z in exts])
    assert len(n) == 38 and n.sum() == 62844.0 and n.min() == 176 and n.max() == 4895
    ratios_linear = n.sum() / 346.0
    ratios_quad = float(((n / 346.0) ** 2).sum())
    proj = pd.DataFrame([
        {"method": m, "a1_mean_wall_sec": means[m],
         "a1_x228_hours": means[m] * 76 / 3600.0,
         "spot_linear_hours": means[m] * 2 * ratios_linear / 3600.0,
         "quadratic_sensitivity_hours": (means[m] * 2 * ratios_quad / 3600.0 if m in ("SpaGCN", "GraphST") else np.nan)}
        for m in METHODS
    ])
    proj.loc[len(proj)] = {"method": "TOTAL", "a1_mean_wall_sec": proj.a1_mean_wall_sec.sum(),
                            "a1_x228_hours": proj.a1_x228_hours.sum(),
                            "spot_linear_hours": proj.spot_linear_hours.sum(),
                            "quadratic_sensitivity_hours": float(np.nansum(proj.quadratic_sensitivity_hours))}
    # Write deterministic output table for provenance tracking.
    proj.to_csv(EXP / "STAGE_A_SMOKE_PROJECTION_v01.csv", index=False)

    summary = {
        "stage": "A", "status": "all_nine_attempts_success", "protocol_sha256": __import__("hashlib").sha256((EXP / "PROTOCOL_v01.md").read_bytes()).hexdigest(),
        "config_sha256": __import__("hashlib").sha256((ROOT / "configs/EXP016_config_v01.json").read_bytes()).hexdigest(),
        "input_manifest_sha256": __import__("hashlib").sha256((EXP / "smoke_inputs/INPUT_MANIFEST_v01.json").read_bytes()).hexdigest(),
        "n_attempts_success": int(len(df)), "n_methods": 3, "K_primary": 4, "K_sensitivity": 2,
        "seed_repeatable_K4": {m: bool(recs[(m, "K4")]["labels_sha256"] == recs[(m, "K4_repeat")]["labels_sha256"]) for m in METHODS},
        "outcome_metrics_computed": False,
        "projection": {
            "eligible_sections": 38, "eligible_spot_total": int(n.sum()), "mean_spots": float(n.mean()),
            "median_spots": float(np.median(n)), "min_spots": int(n.min()), "max_spots": int(n.max()),
            "a1_spots": 346, "total_spot_ratio_vs_A1": ratios_linear, "sum_spot_sq_ratio_vs_A1": ratios_quad,
            "method_mean_A1_wall_sec": means,
            "total_a1_x228_hours": float(proj.loc[proj.method == "TOTAL", "a1_x228_hours"].iloc[0]),
            "total_spot_linear_hours": float(proj.loc[proj.method == "TOTAL", "spot_linear_hours"].iloc[0]),
            "total_quadratic_sensitivity_hours": float(proj.loc[proj.method == "TOTAL", "quadratic_sensitivity_hours"].iloc[0]),
            "total_quadratic_sensitivity_with_BayesSpace_linear_hours": float(proj.loc[proj.method == "BayesSpace", "spot_linear_hours"].iloc[0] + proj.loc[proj.method == "TOTAL", "quadratic_sensitivity_hours"].iloc[0]),
            "assumption": "A1 mean wall time per fit; spot-linear scaling for all; a quadratic-in-n sensitivity is shown only for SpaGCN/GraphST, whose installed 10X paths build dense n*n adjacency.",
            "no_stage_b_run": True,
        },
        "files": {"metrics": "experiments/EXP016_published_benchmark/STAGE_A_SMOKE_METRICS_v01.csv", "projection": "experiments/EXP016_published_benchmark/STAGE_A_SMOKE_PROJECTION_v01.csv"}
    }
    (EXP / "STAGE_A_SMOKE_SUMMARY_v01.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print("\\nHEADLINE")
    print(proj.to_string(index=False))
if __name__ == "__main__":
    main()
