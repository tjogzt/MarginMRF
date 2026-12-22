# EXTERNAL EVALUATION PROTOCOL v01 — Amendment 01 (pre-outcome clarification)

- Date: 2026-12-20 (Asia/Shanghai)
- Status: FROZEN CLARIFICATION — issued before any external cohort file was downloaded or inspected.
- Applies to: TASK011 external download, ingestion and pre-outcome QC.
- This document amends only the listed clarifications; the original docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md (sha256 f2bc5b440945305caa2dd269e29105301fde4c349d37d1e4b64964a113edaa99) is not edited or replaced.

## Clarifications

1. **Fit set versus evaluation set.** The phrase "spots present in the join of counts, coordinates, and annotation" in protocol v01 section 3 is clarified as follows. The model fit set is every spot with counts and coordinates, in_tissue = 1 when that flag exists, and library size > 0, regardless of annotation category or missing annotation. Labels are evaluation-only. The primary evaluation set is the subset of fit spots with primary_label 0 or 1. This matches the HER2ST pipeline: fitting uses selected tissue spots and labels never enter fitting. Edges touching excluded/unmapped/unannotated spots are excluded from primary evaluation.

2. **Preprocessing.** External preprocessing follows the frozen HER2ST pipeline exactly: library size is the sum over all genes in the count matrix; log1p(count / library * 10000); HVG top 2000 by variance (ddof=0) of log-normalised counts across fit spots within section, stable descending argsort; always retain present panel genes; marker score is per-gene z-score across fit spots on the log-normalised matrix, then mean tumour-side panel minus mean stromal-side panel. Missing panel genes are dropped and recorded, never substituted.

3. **Visium coordinates and graph.** Physical coordinates are x_um = array_col * 50, y_um = array_row * 50 * sqrt(3) (86.6025 um row pitch), giving 100 um nearest-neighbour spacing. Hexagonal neighbours use array offsets (-1,-1), (-1,+1), (0,-2), (0,+2), (+1,-1), (+1,+1). Pixel coordinates are retained for provenance only and are not model coordinates.

4. **Duplicate gene symbols.** If a count matrix contains duplicate gene symbols after any Ensembl-to-symbol mapping supplied by the source files, counts are summed by symbol and the number of collapsed rows is recorded. No gene is selected or dropped based on outcomes.

5. **Unknown annotation categories.** Any category not covered by the v01 crosswalk gets primary_label blank and mapping_status = UNMAPPED_REQUIRES_AMENDMENT. It remains in the fit set, is excluded from primary evaluation, and must be resolved by a dated amendment before TASK012 outcomes for that cohort.

6. **Eligibility denominator.** Frozen section thresholds apply to primary-labelled fit spots and primary-label boundary edges. Excluded, mixed, unannotated, and unmapped spots do not count toward the 100-spot threshold.

## Unchanged

Endpoints, contrasts, marker panels, D/A/P/C definitions, MarginMRF hyperparameters, patient-level inference rules, and the no-winner rule are unchanged from protocol v01. No outcome is computed in TASK011.
