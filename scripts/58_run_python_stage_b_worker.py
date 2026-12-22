#!/usr/bin/env python3
# Purpose: Run python stage b worker (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage B Python workers (SpaGCN, GraphST): one section x one K, atomic labels/probability/meta."""
from __future__ import annotations
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "0")
os.environ.setdefault("PYTHONUNBUFFERED", "1")
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
import argparse, faulthandler, json, random, resource, sys, time, traceback
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "experiments" / "EXP016_published_benchmark" / "stage_b" / "inputs" / "sections"


def atomic_text(path, text):
    tmp = str(path) + ".tmp"
    Path(tmp).write_text(text)
    os.replace(tmp, path)


def atomic_csv(df, path):
    tmp = str(path) + ".tmp"
    # Write deterministic output table for provenance tracking.
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def atomic_npy(path, arr):
    path = Path(path)
    tmp = path.with_name(path.stem + ".tmp.npy")
    np.save(tmp, arr)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=["spagcn", "graphst"])
    ap.add_argument("--section-key", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--labels-out", required=True)
    ap.add_argument("--meta-out", required=True)
    ap.add_argument("--prob-out", default=None)
    a = ap.parse_args()
    t0 = time.perf_counter()
    result = {"method": a.method, "section_key": a.section_key, "K": a.k, "status": "failed", "stage": "load"}
    rc = 1
    try:
        indir = INP / a.section_key
        X = np.load(indir / "X.npy")
        # Read frozen source data or metrics from the project root.
        coords = pd.read_csv(indir / "coords.tsv", sep="\t")
        genes = pd.read_csv(indir / "genes.tsv", sep="\t")["gene"].astype(str).to_numpy()
        spot_ids = coords["spot_id"].astype(str).to_numpy()
        assert X.shape[0] == len(spot_ids) and X.shape[1] == len(genes), X.shape
        coords_np = coords[["x_um", "y_um"]].to_numpy(dtype=float)
        result.update({"n_spots": int(len(spot_ids)), "n_genes": int(X.shape[1])})
        from anndata import AnnData

        if a.method == "spagcn":
            from SpaGCN import SpaGCN as SpaGCNClass, calculate_adj_matrix
            from SpaGCN.util import search_l
            adata = AnnData(X=X.astype(np.float32))
            adata.obs_names = spot_ids
            adata.var_names = genes
            print("STAGE adjacency", flush=True)
            result["stage"] = "adjacency"
            adj = calculate_adj_matrix(x=coords_np[:, 0], y=coords_np[:, 1], histology=False)
            result["n_adj"] = int(adj.shape[0])
            l = search_l(0.5, adj, start=0.01, end=1000, tol=0.01, max_run=100)
            if l is None:
                raise RuntimeError("search_l returned None for p=0.5")
            result["l"] = float(l)
            # Keep numba adjacency/search_l before torch thread initialisation (Stage A amendment 003/004).
            import torch
            torch.set_num_threads(1)
            random.seed(0); np.random.seed(0); torch.manual_seed(0); torch.cuda.manual_seed_all(0)
            clf = SpaGCNClass(); clf.set_l(float(l))
            print("STAGE train", flush=True); result["stage"] = "train"
            clf.train(adata, adj, num_pcs=50, lr=0.005, max_epochs=2000, weight_decay=0,
                      opt="admin", init_spa=True, init="kmeans", n_clusters=a.k, tol=1e-3)
            print("STAGE predict", flush=True); result["stage"] = "predict"
            y_pred, prob = clf.predict()
            y_pred = np.asarray(y_pred)
            prob = np.asarray(prob, dtype=float)
            result.update({"prob_shape": list(map(int, prob.shape)), "prob_finite": bool(np.isfinite(prob).all()),
                           "prob_rowsum_max_abs": float(np.max(np.abs(prob.sum(axis=1) - 1.0))) if prob.ndim == 2 and prob.shape[0] else None})
            if a.prob_out:
                atomic_npy(a.prob_out, prob)
            labels = y_pred.astype(int)
        else:
            import scanpy as sc
            import GraphST as graphst_pkg
            from GraphST.GraphST import GraphST as GraphSTClass
            adata = AnnData(X=X.astype(np.float32))
            adata.obs_names = spot_ids
            adata.var_names = genes
            adata.obsm["spatial"] = coords_np.astype(np.float32)
            adata.var["highly_variable"] = True
            import torch
            torch.set_num_threads(1)
            random.seed(0); np.random.seed(0); torch.manual_seed(0); torch.cuda.manual_seed_all(0)
            print("STAGE scale", flush=True); result["stage"] = "scale"
            sc.pp.scale(adata, zero_center=False, max_value=10)
            result["scaled_X_shape"] = list(adata.X.shape)
            print("STAGE train", flush=True); result["stage"] = "train"
            model = GraphSTClass(adata, device="cpu", random_seed=0, epochs=600,
                                 deconvolution=False, datatype="10X")
            adata = model.train()
            emb = np.asarray(adata.obsm["emb"], dtype=float)
            result["embedding_shape"] = list(map(int, emb.shape))
            result["embedding_finite"] = bool(np.isfinite(emb).all())
            result["embedding_absmax"] = float(np.nanmax(np.abs(emb))) if emb.size else None
            print("STAGE cluster", flush=True); result["stage"] = "cluster"
            # Same documented installed-library compatibility shims as Stage A amendments 005/006.
            import rpy2.robjects as _rpy2_ro
            import rpy2.robjects.numpy2ri as _rpy2_numpy2ri
            if getattr(_rpy2_numpy2ri.activate, "__name__", "") == "activate":
                _rpy2_numpy2ri.activate = lambda: None
            _orig_numpy2rpy = _rpy2_numpy2ri.numpy2rpy
            if not getattr(_orig_numpy2rpy, "_hmrf_names_wrapped", False):
                def _numpy2rpy_with_names(x):
                    r = _orig_numpy2rpy(x)
                    if isinstance(x, np.ndarray) and x.ndim == 2:
                        _rpy2_ro.r.assign(".hmrf_graphst_matrix", r)
                        _rpy2_ro.r(".hmrf_graphst_matrix <- as.matrix(.hmrf_graphst_matrix); colnames(.hmrf_graphst_matrix) <- paste0('PC', seq_len(ncol(.hmrf_graphst_matrix)))")
                        rr = _rpy2_ro.r[".hmrf_graphst_matrix"]
                        _rpy2_ro.r("rm(.hmrf_graphst_matrix)")
                        return rr
                    return r
                _numpy2rpy_with_names._hmrf_names_wrapped = True
                _rpy2_numpy2ri.numpy2rpy = _numpy2rpy_with_names
            graphst_pkg.clustering(adata, n_clusters=a.k, method="mclust", refinement=False)
            if "emb_pca" in adata.obsm:
                ep = np.asarray(adata.obsm["emb_pca"], dtype=float)
                result["emb_pca_shape"] = list(map(int, ep.shape)); result["emb_pca_finite"] = bool(np.isfinite(ep).all())
                result["emb_pca_absmax"] = float(np.nanmax(np.abs(ep))) if ep.size else None
            labels = np.asarray(adata.obs["domain"].astype(str))
            result["clustering_seed_note"] = "mclust_R fixed internal R seed 2020 (not exposed by clustering wrapper)"

        labels = np.asarray(labels)
        if len(labels) != len(spot_ids): raise RuntimeError("label length mismatch")
        if a.method == "spagcn" and not np.isfinite(labels.astype(float)).all(): raise RuntimeError("nonfinite labels")
        n_domains = int(len(np.unique(labels)))
        result["n_domains"] = n_domains
        result["domain_counts"] = {str(k): int(v) for k, v in zip(*np.unique(labels, return_counts=True))}
        if n_domains != a.k:
            result["stage"] = "validate"; result["status"] = "invalid_output"; result["error"] = "n_domains_%d_ne_K_%d" % (n_domains, a.k); rc = 2
        else:
            result["status"] = "success"; result["stage"] = "complete"; rc = 0
        atomic_csv(pd.DataFrame({"spot_id": spot_ids, "domain": labels}), a.labels_out)
    except Exception as e:
        result.update({"status": "failed", "error": repr(e), "traceback": traceback.format_exc()})
        rc = 1
        print("STAGE_ERROR", repr(e), flush=True)
        traceback.print_exc()
    finally:
        result["runtime_internal_sec"] = time.perf_counter() - t0
        result["maxrss_self_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
        try:
            atomic_text(a.meta_out, json.dumps(result, indent=2, sort_keys=True) + "\n")
        finally:
            print("STAGE_B_RESULT_JSON:" + json.dumps(result, sort_keys=True), flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
