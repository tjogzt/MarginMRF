#!/usr/bin/env python3
# Purpose: Apply benchmark protocol amendment (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Apply pre-outcome amendment 007: BayesSpace PCA on all 2,005 matched genes via skip.PCA + scater::runPCA."""
from pathlib import Path
import json, shutil

ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "experiments" / "EXP016_published_benchmark" / "smoke_logs"
for suffix in [".json", ".stderr.txt", ".stdout.txt"]:
    a = LOG / ("BayesSpace_K4" + suffix)
    b = LOG / ("BayesSpace_K4_attempt3_nHVG_785_not_all_genes" + suffix)
    if a.exists() and not b.exists():
        shutil.copy2(a, b)

rpath = ROOT / "scripts" / "50_run_bayesspace_stage_a_smoke.R"
r = rpath.read_text()
assert "library(BiocSingular)\n" in r and "library(scater)" not in r
r = r.replace("  library(BiocSingular)\n", "  library(BiocSingular)\n  library(scater)\n", 1)
old_r = """sce <- spatialPreprocess(sce,
  platform="ST", n.PCs=15, n.HVGs=nrow(sce), skip.PCA=FALSE,
  log.normalize=FALSE, assay.type="logcounts",
  BSPARAM=ExactParam(), BPPARAM=SerialParam())
t1 <- proc.time()[["elapsed"]]
stopifnot(sum(rowData(sce)$is.HVG) == nrow(sce))
stopifnot(ncol(reducedDim(sce, "PCA")) == 15)
stopifnot(all(is.finite(reducedDim(sce, "PCA"))))
"""
new_r = """sce <- spatialPreprocess(sce,
  platform="ST", n.PCs=15, n.HVGs=nrow(sce), skip.PCA=TRUE,
  log.normalize=FALSE, assay.type="logcounts",
  BSPARAM=ExactParam(), BPPARAM=SerialParam())
sce <- scater::runPCA(sce, subset_row=rownames(sce), ncomponents=15,
  exprs_values="logcounts", BSPARAM=ExactParam())
rowData(sce)$is.HVG <- rep(TRUE, nrow(sce))
t1 <- proc.time()[["elapsed"]]
stopifnot(sum(rowData(sce)$is.HVG) == nrow(sce))
stopifnot(ncol(reducedDim(sce, "PCA")) == 15)
stopifnot(all(is.finite(reducedDim(sce, "PCA"))))
"""
assert old_r in r
r = r.replace(old_r, new_r)
rpath.write_text(r)

pp = ROOT / "experiments" / "EXP016_published_benchmark" / "PROTOCOL_v01.md"
t = pp.read_text()
old_proto = """- Preprocess: spatialPreprocess(sce, platform="ST" for HER2ST; "Visium" for external sections, n.PCs=15, n.HVGs=nrow(sce), skip.PCA=FALSE, log.normalize=FALSE, assay.type="logcounts", BSPARAM=ExactParam(), BPPARAM=SerialParam()).
  - Explanation: platform="ST" is used for HER2ST because its frozen geometry is the square grid4 lattice (not Visium hex). n.HVGs=nrow(sce) prevents BayesSpace's internal HVG selection from changing the matched gene set; log.normalize=FALSE because the matched matrix is already log-normalised in logcounts.
  - Verify after preprocessing that all matched genes are retained (rowData(sce)$is.HVG all TRUE) and ncol(reducedDim(sce,"PCA"))==15; otherwise record failure rather than silently changing the gene set.
"""
new_proto = """- Preprocess (amended by amendment 007): spatialPreprocess(sce, platform="ST" for HER2ST; "Visium" for external sections, n.PCs=15, n.HVGs=nrow(sce), skip.PCA=TRUE, log.normalize=FALSE, assay.type="logcounts", BSPARAM=ExactParam(), BPPARAM=SerialParam()); then scater::runPCA(sce, subset_row=rownames(sce), ncomponents=15, exprs_values="logcounts", BSPARAM=ExactParam()) on ALL matched genes; set rowData(sce)$is.HVG=TRUE for all matched genes.
  - Explanation: platform="ST" is used for HER2ST because its frozen geometry is the square grid4 lattice (not Visium hex). scran getTopHVGs with n.HVGs=nrow(sce) does not return all genes: on A1 it retained only the 785 genes with positive biological variance, so I use BayesSpace's documented skip.PCA path and run the same scater::runPCA on all 2,005 matched genes. log.normalize=FALSE because the matched matrix is already log-normalised in logcounts.
  - Verify after preprocessing that all matched genes are retained (sum(rowData(sce)$is.HVG)==nrow(sce)==2,005) and ncol(reducedDim(sce,"PCA"))==15; otherwise record failure rather than silently changing the gene set.
"""
assert old_proto in t
t = t.replace(old_proto, new_proto)
t += """

## 16. Stage A pre-outcome amendment 007 (2026-12-22)

BayesSpace spatialPreprocess with n.HVGs=nrow(sce)=2005 retained only 785 genes (scran getTopHVGs returns only genes with positive biological variance) and the pre-specified retention assertion correctly failed. To keep the matched 2,005-gene set, use BayesSpace's documented skip.PCA=TRUE path (it still sets platform/geometry metadata), then call the same scater::runPCA that spatialPreprocess uses with subset_row=rownames(sce) (all 2,005 matched genes), ncomponents=15, exprs_values="logcounts", BSPARAM=ExactParam(); set rowData(sce)$is.HVG=TRUE for all matched genes. No gene selection, value transformation, model, d=15, q=K, MCMC settings, seed or endpoint changes. Failed attempt retained at smoke_logs/BayesSpace_K4_attempt3_nHVG_785_not_all_genes.*.
"""
pp.write_text(t)

cp = ROOT / "configs" / "EXP016_config_v01.json"
c = json.loads(cp.read_text())
c["methods"]["BayesSpace"]["preprocess"] = ("spatialPreprocess(platform='ST' for HER2ST else 'Visium', n.PCs=15, n.HVGs=nrow(sce), skip.PCA=TRUE, log.normalize=FALSE, assay.type='logcounts', BSPARAM=ExactParam(), BPPARAM=SerialParam()); then scater::runPCA(subset_row=rownames(sce), ncomponents=15, exprs_values='logcounts', BSPARAM=ExactParam()) on all 2005 matched genes; set rowData(sce)$is.HVG=TRUE")
c["amendments"].append({"id": "007", "date": "2026-12-22", "reason": "n.HVGs=nrow retained only 785 scran-positive-bio genes; use skip.PCA=TRUE + scater::runPCA on all 2005 matched genes; no model/K/seed change"})
cp.write_text(json.dumps(c, indent=2) + "\n")
print("amendment 007 applied")
