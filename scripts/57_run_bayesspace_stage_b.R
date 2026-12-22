#!/usr/bin/env Rscript
# Purpose: Run bayesspace stage b (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
# TASK018 Stage B BayesSpace worker: one section x one K, all 2005 matched genes in PCA.

args <- commandArgs(trailingOnly=TRUE)
getarg <- function(key) {
  i <- match(key, args)
  if (is.na(i) || i == length(args)) stop(paste("missing", key))
  args[[i + 1L]]
}
section_key <- getarg("--section-key")
k <- as.integer(getarg("--k"))
platform <- getarg("--platform")
out <- getarg("--labels-out")
meta_out <- getarg("--meta-out")
root <- getwd()
inp <- file.path(root, "experiments", "EXP016_published_benchmark", "stage_b", "inputs", "sections", section_key)

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(BayesSpace)
  library(BiocParallel)
  library(BiocSingular)
  library(scater)
  library(S4Vectors)
  library(SummarizedExperiment)
})

coords <- read.delim(file.path(inp, "coords.tsv"), sep="\t", check.names=FALSE, stringsAsFactors=FALSE)
genes <- read.delim(file.path(inp, "genes.tsv"), sep="\t", check.names=FALSE, stringsAsFactors=FALSE)$gene
nspots <- nrow(coords); ngenes <- length(genes)
bin_path <- file.path(inp, "X_T_float64.bin")
stopifnot(file.info(bin_path)$size == nspots * ngenes * 8)
con <- file(bin_path, "rb")
z <- readBin(con, what="double", n=nspots*ngenes, size=8, endian="little")
close(con)
X <- matrix(z, nrow=ngenes, ncol=nspots, byrow=TRUE)  # genes x spots
stopifnot(all(is.finite(X)))
colnames(X) <- coords$spot_id
rownames(X) <- genes
cd <- DataFrame(
  spot_id=coords$spot_id,
  array_row=as.integer(coords$array_row),
  array_col=as.integer(coords$array_col),
  row=as.integer(coords$array_row),
  col=as.integer(coords$array_col),
  row.names=coords$spot_id
)
rd <- DataFrame(gene=genes, row.names=genes)
sce <- SingleCellExperiment(assays=list(logcounts=X), rowData=rd, colData=cd)
rm(X); gc()

set.seed(0)
t0 <- proc.time()[["elapsed"]]
sce <- spatialPreprocess(sce,
  platform=platform, n.PCs=15, n.HVGs=nrow(sce), skip.PCA=TRUE,
  log.normalize=FALSE, assay.type="logcounts",
  BSPARAM=ExactParam(), BPPARAM=SerialParam())
sce <- scater::runPCA(sce, subset_row=rownames(sce), ncomponents=15,
  exprs_values="logcounts", BSPARAM=ExactParam())
rowData(sce)$is.HVG <- rep(TRUE, nrow(sce))
t1 <- proc.time()[["elapsed"]]
stopifnot(sum(rowData(sce)$is.HVG) == nrow(sce))
stopifnot(ncol(reducedDim(sce, "PCA")) == 15)
stopifnot(all(is.finite(reducedDim(sce, "PCA"))))

set.seed(0)
sce <- spatialCluster(sce, q=k, use.dimred="PCA", d=15, platform=platform,
  model="t", precision="equal", init.method="mclust",
  nrep=50000, burn.in=1000, thin=100)
t2 <- proc.time()[["elapsed"]]
lab <- as.integer(as.character(sce$spatial.cluster))
stopifnot(length(lab) == nspots)
stopifnot(all(is.finite(lab)))
tmp <- paste0(out, ".tmp")
write.csv(data.frame(spot_id=coords$spot_id, domain=lab), tmp, row.names=FALSE)
stopifnot(file.rename(tmp, out))

meta <- list(status="success", method="BayesSpace", K=k, n_spots=nspots, n_genes=ngenes,
             n_domains=length(unique(lab)), seed=0, n_pcs=15, n_matched_genes=nrow(sce),
             platform=platform, preprocess_sec=(t1-t0), cluster_sec=(t2-t1))
mtmp <- paste0(meta_out, ".tmp")
writeLines(jsonlite::toJSON(meta, auto_unbox=TRUE), mtmp)
stopifnot(file.rename(mtmp, meta_out))
cat(sprintf("BAYESSPACE_STAGEB_OK\t%s\tK=%d\tpreprocess_sec=%.3f\tcluster_sec=%.3f\tn_domains=%d\n",
            section_key, k, t1-t0, t2-t1, length(unique(lab))))
