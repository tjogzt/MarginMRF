#!/usr/bin/env python3
# Purpose: Run python stage a smoke (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage A Python smoke workers (SpaGCN, GraphST) on frozen HER2ST A1 matched inputs."""
from __future__ import annotations
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "0")
import argparse, faulthandler, json, random, resource, sys, time, traceback
faulthandler.enable()
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "experiments" / "EXP016_published_benchmark" / "smoke_inputs"

def load_inputs():
    X = np.load(INP / "A1_X.npy")
    # Read frozen source data or metrics from the project root.
    coords = pd.read_csv(INP / "A1_coords.tsv", sep="\t")
    genes = pd.read_csv(INP / "A1_genes.tsv", sep="\t")["gene"].astype(str).to_numpy()
    assert X.shape == (346, 2005), X.shape
    assert coords.shape[0] == X.shape[0] and len(genes) == X.shape[1]
    return X, coords, genes

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=["spagcn", "graphst"])
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--prob-out", default=None)
    a = ap.parse_args()
    t0 = time.perf_counter()
    result = {"method": a.method, "K": a.k, "status": "failed", "stage": "load"}
    try:
        X, coords, genes = load_inputs()
        coords_np = coords[["x_um", "y_um"]].to_numpy(dtype=float)
        spot_ids = coords["spot_id"].astype(str).to_numpy()
        from anndata import AnnData

        if a.method == "spagcn":
            from SpaGCN import SpaGCN as SpaGCNClass, calculate_adj_matrix
            from SpaGCN.util import search_l
            import torch  # kept after the SpaGCN/numba import stack (pre-outcome crash fix; amendment 004)
            adata = AnnData(X=X.astype(np.float32))
            adata.obs_names = spot_ids
            adata.var_names = genes
            print("SMOKE_STAGE adjacency", flush=True)
            result["stage"] = "adjacency"
            adj = calculate_adj_matrix(x=coords_np[:, 0], y=coords_np[:, 1], histology=False)
            result["n_adj"] = int(adj.shape[0])
            l = search_l(0.5, adj, start=0.01, end=1000, tol=0.01, max_run=100)
            if l is None:
                raise RuntimeError("search_l returned None for p=0.5")
            result["l"] = float(l)
            clf = SpaGCNClass()
            clf.set_l(float(l))
            # Keep numba adjacency/length-scale before torch thread initialisation (a pre-outcome crash fix).
            torch.set_num_threads(1)
            random.seed(0); np.random.seed(0); torch.manual_seed(0); torch.cuda.manual_seed_all(0)
            print("SMOKE_STAGE train", flush=True)
            result["stage"] = "train"
            clf.train(adata, adj, num_pcs=50, lr=0.005, max_epochs=2000, weight_decay=0,
                      opt="admin", init_spa=True, init="kmeans", n_clusters=a.k, tol=1e-3)
            print("SMOKE_STAGE predict", flush=True)
            result["stage"] = "predict"
            y_pred, prob = clf.predict()
            y_pred = np.asarray(y_pred)
            prob = np.asarray(prob, dtype=float)
            result["prob_shape"] = list(prob.shape)
            result["prob_finite"] = bool(np.isfinite(prob).all())
            result["prob_rowsum_maxabs"] = float(np.max(np.abs(prob.sum(axis=1) - 1.0))) if prob.ndim == 2 and prob.shape[0] else None
            if a.prob_out:
                np.save(a.prob_out, prob)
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
            print("SMOKE_STAGE scale", flush=True)
            result["stage"] = "scale"
            sc.pp.scale(adata, zero_center=False, max_value=10)
            result["scaled_X_shape"] = list(adata.X.shape)
            print("SMOKE_STAGE train", flush=True)
            result["stage"] = "train"
            model = GraphSTClass(adata, device="cpu", random_seed=0, epochs=600,
                                 deconvolution=False, datatype="10X")
            adata = model.train()  # native API returns the AnnData with obsm['emb']
            emb = np.asarray(adata.obsm["emb"], dtype=float)
            result["embedding_shape"] = list(map(int, emb.shape))
            result["embedding_finite"] = bool(np.isfinite(emb).all())
            result["embedding_absmax"] = float(np.nanmax(np.abs(emb))) if emb.size else None
            print("SMOKE_STAGE cluster", flush=True)
            result["stage"] = "cluster"
            # Installed rpy2 3.6.8 removed numpy2ri.activate (it now raises DeprecationWarning).
            # GraphST 1.1.1 calls it inside its unchanged mclust_R helper.  A no-op shim lets the
            # installed code use numpy2rpy (verified conversion still returns the right R matrix).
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
                        _rpy2_ro.r(".hmrf_graphst_matrix <- `colnames<-`(.hmrf_graphst_matrix, paste0('PC', seq_len(ncol(.hmrf_graphst_matrix))))")
                        r = _rpy2_ro.r[".hmrf_graphst_matrix"]
                        _rpy2_ro.r("rm(.hmrf_graphst_matrix)")
                    return r
                _numpy2rpy_with_names._hmrf_names_wrapped = True
                _rpy2_numpy2ri.numpy2rpy = _numpy2rpy_with_names
            graphst_pkg.clustering(adata, n_clusters=a.k, method="mclust", refinement=False)
            if "emb_pca" in adata.obsm:
                ep = np.asarray(adata.obsm["emb_pca"], dtype=float)
                result["emb_pca_shape"] = list(map(int, ep.shape))
                result["emb_pca_finite"] = bool(np.isfinite(ep).all())
                result["emb_pca_absmax"] = float(np.nanmax(np.abs(ep))) if ep.size else None
            labels = np.asarray(adata.obs["domain"].astype(str))
            result["clustering_seed_note"] = "mclust_R fixed internal R seed 2020 (not exposed by clustering wrapper)"

        labels = np.asarray(labels)
        if len(labels) != len(spot_ids):
            raise RuntimeError(f"label length {len(labels)} != spots {len(spot_ids)}")
        if not np.isfinite(np.asarray(labels, dtype=float)).all():
            raise RuntimeError("non-finite labels")
        # Save canonical labels in input spot order.
        # Write deterministic output table for provenance tracking.
        pd.DataFrame({"spot_id": spot_ids, "domain": labels}).to_csv(a.out, index=False)
        result.update({"status": "success", "stage": "complete",
                       "n_spots": int(len(labels)),
                       "n_domains": int(len(np.unique(labels))),
                       "domain_counts": {str(k): int(v) for k, v in zip(*np.unique(labels, return_counts=True))},
                       "out": str(a.out)})
    except Exception as e:
        result.update({"status": "failed", "error": repr(e), "traceback": traceback.format_exc()})
        print("SMOKE_RESULT_JSON:" + json.dumps(result, sort_keys=True))
        raise
    finally:
        result["runtime_internal_sec"] = time.perf_counter() - t0
        result["maxrss_self_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
        print("SMOKE_RESULT_JSON:" + json.dumps(result, sort_keys=True))

if __name__ == "__main__":
    main()
