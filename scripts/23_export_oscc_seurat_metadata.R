#!/usr/bin/env Rscript
# Purpose: Export oscc seurat metadata (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) stop("usage: export_annotation.R OUT.csv sample_1.Robj ...")
outfile <- args[1]; files <- args[-1]
library(Seurat)
chunks <- list()
meta_fields <- c()
for (f in files) {
  e <- new.env()
  load(f, envir=e)
  objs <- ls(e)
  if (length(objs) != 1) stop(paste("expected one object in", f, "got", length(objs)))
  x <- e[[objs[1]]]
  md <- x@meta.data
  path_cols <- grep("pathologist", colnames(md), value=TRUE)
  sample_cols <- grep("^sample", colnames(md), value=TRUE)
  pat_cols <- grep("patient", colnames(md), value=TRUE)
  if (length(path_cols) < 1) stop(paste("no pathologist column in", f))
  v <- md[[path_cols[1]]]
  s <- if (length(sample_cols)) as.character(md[[sample_cols[1]]]) else NA_character_
  cl <- if ("cluster_annotations" %in% colnames(md)) as.character(md[["cluster_annotations"]]) else NA_character_
  chunks[[length(chunks)+1]] <- data.frame(section_file=basename(f), barcode=rownames(md),
      pathologist_anno=as.character(v), sample_id=s, cluster_annotations=cl,
      stringsAsFactors=FALSE)
  meta_fields <- c(meta_fields, paste(colnames(md), collapse="|"))
  if (length(pat_cols)) cat("PATIENT_COLUMN_FOUND", f, paste(pat_cols, collapse=","), "\n")
}
res <- do.call(rbind, chunks)
write.csv(res, outfile, row.names=FALSE, na="")
cat("EXPORTED", nrow(res), "rows; objects", length(files), "\n")
cat("META_FIELDS", paste(unique(meta_fields), collapse=" ; "), "\n")
