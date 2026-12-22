# TASK011 — Approved external download, integrity check, canonical ingestion, pre-outcome QC

## Lead acceptance and authorization

TASK010 audit and lead decisions are accepted:

- OSCC Option A: `GSE208253_RAW.tar` + whole Figshare 20304456 bundle,
  2,826,312,726 bytes.
- CRC: 15 files, 1,450,273,168 bytes.
- Breast filtered route: 3 files, 210,203,822 bytes.
- Melanoma: held as secondary, `BLOCKED`; no download.
- Total approved: 20 files, 4,486,789,716 bytes.

Source of truth:

- `docs/decisions/TASK010_LEAD_DECISIONS_20261220.md`
- `results/metrics/TASK010_download_manifest.csv` (20/20 `APPROVED`)
- `results/metrics/TASK010_cohort_registry.csv`
- `docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md`

This task authorizes downloading exactly those 20 approved items and nothing
else. No melanoma, prostate, FASTQ, BAM, raw breast count matrix, CRC
intermediary archive, WSI, or supplementary file may be downloaded.

TASK011 stops before outcomes:

- no MarginMRF fitting;
- no marker-score values, score AUC, m_field, q, affinity, D/A/P/C;
- no boundary AUC/AUPRC or method comparison;
- no panel, label, graph, threshold, or hyperparameter change beyond the
  pre-outcome clarification amendment specified below.

Structural QC is allowed: file integrity, archive inventory, spot/gene
counts, joins, annotation vocabulary and counts, patient-section mapping,
panel-gene presence, library-size summaries, graph degree, primary-label
counts, boundary-edge counts, and frozen eligibility thresholds.

## Required pre-outcome protocol clarification

Before downloading, create
`docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment01_20261220.md`.
Do not edit the frozen v01 file or its recorded hash. The amendment is a
clarification authorized by the lead before external outcomes, with exactly
these points:

1. **Fit set versus evaluation set.** Protocol v01 section 3 wording
   "spots present in the join of counts, coordinates, and annotation" is
   clarified as follows. The model fit set is every spot with counts and
   coordinates, `in_tissue = 1` when that flag exists, and library size > 0,
   regardless of annotation category or missing annotation. Labels are
   evaluation-only. The primary evaluation set is the subset of fit spots
   with primary label 0/1. This matches the HER2ST pipeline, where fitting
   uses selected tissue spots and labels never enter fitting.
2. **Preprocessing.** External preprocessing follows the frozen HER2ST
   pipeline exactly: library size over all genes in the count matrix;
   log1p(count / library * 10000); HVG top 2000 by variance (ddof=0) of
   log-normalised counts across fit spots within section, stable descending
   argsort; always retain present panel genes; marker score is per-gene
   z-score across fit spots on the log-normalised matrix, then mean
   tumour-side panel minus mean stromal-side panel; missing panel genes are
   dropped and recorded, never substituted.
3. **Visium coordinates and graph.** Physical coordinates are
   `x_um = array_col * 50`, `y_um = array_row * 50 * sqrt(3)`
   (86.6025 um row pitch), giving 100 um nearest-neighbour spacing.
   Hexagonal neighbours are array offsets
   (-1,-1), (-1,+1), (0,-2), (0,+2), (+1,-1), (+1,+1).
   Pixel coordinates are retained for provenance only and are not model
   coordinates.
4. **Duplicate gene symbols.** If a count matrix contains duplicate gene
   symbols after any Ensembl-to-symbol mapping supplied by the source files,
   counts are summed by symbol and the number of collapsed rows is recorded.
   No gene is selected or dropped based on outcomes.
5. **Unknown annotation categories.** Any category not covered by the v01
   crosswalk gets `primary_label` blank and
   `mapping_status = UNMAPPED_REQUIRES_AMENDMENT`. It remains in the fit set,
   is excluded from primary evaluation, and must be resolved by a dated
   amendment before TASK012 outcomes for that cohort.
6. **Eligibility denominator.** Frozen section thresholds are applied to
   primary-labelled fit spots and primary-label boundary edges. Excluded,
   mixed, unannotated, and unmapped spots do not count toward the 100-spot
   threshold.

State in the amendment that endpoints, contrasts, panels, D/A/P/C,
hyperparameters, patient-level inference, and the no-winner rule are
unchanged.

## Download procedure

### Preflight

- Record model, DSH version, and actual permission preset. The standing
  waiver recorded in the TASK010 audit applies; record the preset as-is.
- Check free disk space. Require at least 25 GB free before starting, to
  cover 4.49 GB downloads plus selective extraction and canonical outputs.
  If less is available, stop and report; do not delete anything.
- Verify the manifest still has exactly 20 rows, all `APPROVED`, total
  4,486,789,716 bytes. If not, stop.
- Create `configs/EXP010_config_v01.json` recording cohort IDs, approved
  manifest path and SHA-256, protocol and amendment paths, raw/interim
  directories, panels, label crosswalk version, eligibility thresholds, and
  `outcomes_computed: false`.

### Destinations

Raw archives are Tier 2, read-only after verification, never packaged:

- `data/raw/OSCC_Arora2023/`
- `data/raw/CRC_CMS_Valdeolivas2024/`
- `data/raw/BREAST_Wu2021/`

Download to `<file>.part` first, resume/retry where the tool supports it,
then atomically rename only after exact byte-size verification. A partial
file must never be treated as complete. Re-running the script must skip
already verified files by size and SHA-256, not re-download them.

Use only URLs in the approved manifest, with one exception: the OSCC
Figshare manifest row contains the DOI landing page, not a direct file URL.
Resolve DOI 10.6084/m9.figshare.20304456.v1 to the Figshare download
endpoint(s) for that exact dataset version. Before downloading, verify by
HEAD or API metadata that the endpoint total is exactly 2,665,483,286 bytes.
If the bundle is served as multiple constituent files, downloading all
constituent files of that exact version is equivalent to the approved
bundle, provided their sizes sum to 2,665,483,286 bytes; record every
constituent URL, name, and size. If the total differs, or only a different
version is available, stop OSCC, report the blocker, and continue CRC and
breast. Do not substitute a subset of the Figshare bundle.

For Zenodo files, source MD5 checksums may be retrieved from the Zenodo API
metadata for the same record and checked. Metadata lookup for checksums is
allowed; it does not authorize extra files.

### Integrity record

Create `results/metrics/EXP010_download_log_v01.csv`, one row per approved
manifest item (Figshare constituent files as sub-rows linked to the bundle
row), with:

`cohort_id, manifest_file_name, downloaded_file_name, source_url,
expected_bytes, actual_bytes, size_match, sha256, source_md5, md5_match,
download_started, download_finished, local_path, status, notes`

Every completed item must have exact size match and a recorded SHA-256.
Any mismatch is quarantined as `.part` or `.mismatch`, never extracted, and
reported as a blocker for that cohort.

Append the completed downloads to `data/metadata/download_manifest.csv`
using its existing columns, preserving all pre-existing rows byte-identical
as a prefix. Append the three cohorts to
`data/metadata/dataset_registry.csv` with accession, licence, download date,
patient/section counts as verified in this task, and checksum notes.
Preserve existing registry rows byte-identical as a prefix.

## Archive inventory and selective extraction

Create `results/metrics/EXP010_archive_inventory_v01.csv`:

`cohort_id, archive_file, member_path, member_bytes, member_type,
extracted, extracted_path, member_sha256, extraction_reason`

- List every archive member without extracting images, loom files, scPred
  models, or other unneeded payloads.
- Extract selectively only what canonical ingestion needs: count matrices
  (h5, mtx/tsv/csv), feature/barcode lists, tissue positions, scalefactors,
  spot metadata, pathology annotations, and Seurat/R objects that carry OSCC
  annotations or patient mapping.
- Extraction guard: reject absolute paths, `..` traversal, and symlink/hardlink
  members. Extract under `data/interim/external_v01/<cohort_id>/extracted/`.
- Record SHA-256 for every extracted member.
- Do not modify raw archives. Do not delete archives or extracted files.

OSCC note: GEO supplies counts and coordinates; annotations and possibly
patient mapping are in Figshare Seurat objects. Use only already available
tools to read them; do not install packages. If R/Seurat or another existing
reader is unavailable, inventory the objects, complete GEO-side ingestion,
and report OSCC annotation extraction as the exact blocker with object file
names and sizes. Do not guess annotations from images.

## Canonical ingestion

Write a reproducible script `scripts/22_ingest_external_cohorts.py` with
`--dry-run` support. It must read paths and panels from
`configs/EXP010_config_v01.json`, contain no hard-coded absolute paths, and
be idempotent.

For every discovered section, write under
`data/interim/external_v01/<cohort_id>/<section_id>/`:

- `counts.npz`: scipy sparse CSR, spots x genes, raw counts;
- `genes.csv`: `gene_index, gene_symbol, source_feature_id`;
- `spots.csv`: one row per count-matrix spot with columns
  `cohort_id, patient_id, section_id, spot_id, barcode, array_row,
  array_col, x_um, y_um, in_tissue, library_size, annotation_raw,
  annotation_norm, primary_label, mapping_status, fit_included,
  exclusion_reason`.

Rules:

- `spot_id` is `<cohort_id>:<section_id>:<barcode>`; barcode is preserved
  exactly as in the source, with any `-1` suffix handling recorded.
- Counts must be non-negative and integer-valued; if a matrix is normalized
  or non-integer, flag it and do not silently round. Report which matrix was
  used per section and why it is the raw/filtered count matrix.
- Gene symbols are preserved as supplied; duplicate-symbol summing follows
  the amendment and is counted.
- Coordinates come from array row/col. If only pixel coordinates exist for a
  section, flag the section as blocked for graph construction; do not infer
  array positions from pixels without a lead amendment.
- `fit_included` follows the amendment fit-set rule. Zero-library spots are
  excluded from fit and counted.
- Annotation join is by barcode/spot ID only. Report join rates in both
  directions. No manual per-spot editing, no label imputation.
- `annotation_norm` is stripped/lowercased raw text for matching only;
  `annotation_raw` is never overwritten.

### Patient-section mapping

Create `results/metrics/EXP010_patient_section_map_v01.csv`:

`cohort_id, patient_id, section_id, source_sample_name, mapping_source,
mapping_status, notes`

- OSCC: 12 samples, 10 patients claimed. Patient ID must come from approved
  file metadata. If patient mapping is absent, leave `patient_id` blank,
  set `mapping_status = BLOCKED_PATIENT_MAPPING`, and state that OSCC cannot
  enter patient-level TASK012 until resolved. Never treat 12 samples as 12
  patients.
- CRC: 14 sections, 7 patients claimed. Verify mapping from annotation or
  metadata files. Filename structure alone (for example repeated A-IDs) is
  `INFERRED_FROM_FILENAME`, not verified; flag it for lead acceptance.
- Breast: record actual specimen/section structure found in the files,
  including any multi-region specimen. Patient ID comes from metadata if
  present; otherwise specimen ID is `INFERRED_SPECIMEN_AS_PATIENT` and must
  be flagged, not silently verified.

Populate `data/metadata/sample_manifest.csv` only with sections whose
mapping status is verified or explicitly inferred as above, keeping the
status in `notes`. Preserve its existing header.

### Label vocabulary and mapping

Create `results/metrics/EXP010_label_vocabulary_v01.csv`:

`cohort_id, annotation_raw, annotation_norm, n_spots, n_sections,
primary_label, mapping_status, protocol_basis`

Map only through the v01 crosswalk. Enumerate every raw category exactly as
found, including empty/missing annotation as its own row. Unknown or mixed
categories follow the amendment: blank primary label,
`UNMAPPED_REQUIRES_AMENDMENT` or excluded-mixed status as applicable.
CRC categories beyond tumor/stroma/non-neoplastic mucosa must be listed
verbatim for lead amendment; do not map them by intuition.

### Section QC and eligibility flow

Create `results/metrics/EXP010_section_qc_v01.csv`, one row per section:

`cohort_id, patient_id, section_id, mapping_status, n_count_spots,
n_coordinate_spots, n_annotation_spots, n_fit_spots, n_zero_library,
n_primary_labelled, n_tumour, n_non_tumour, n_excluded_category,
n_unmapped_category, n_unannotated, n_boundary_edges_primary,
mean_hex_degree_fit, n_genes, n_duplicate_gene_symbols_collapsed,
panel_genes_present, panel_genes_missing, library_size_median,
library_size_iqr, eligible_primary, ineligibility_reason`

- Boundary edges use the frozen hex offsets among primary-labelled fit
  spots. This count is eligibility QC only; no edge score is computed.
- Eligibility is exactly protocol v01 section 6 thresholds.
- Panel presence is checked for the primary epithelial-stromal panel and,
  for breast, the ERBB2 sensitivity panel. Presence only; no score values.
- Report patients with zero eligible sections per cohort.

## Tests and verification

Add `tests/82_test_external_ingestion.py` covering at minimum:

- Visium hex offsets give 6 neighbours and 100 um spacing under the
  coordinate transform;
- unknown annotation category maps to blank label with
  `UNMAPPED_REQUIRES_AMENDMENT`;
- archive member path traversal is rejected;
- manifest parser refuses non-approved rows and wrong totals.

Run the new tests and the full test suite. Preserve stdout/stderr in the
experiment folder. A download or extraction failure in one cohort must not
delete or corrupt completed work in another; report per-cohort status.

## Experiment folder and report

Create `experiments/EXP010_external_ingestion_qc/` with `RUN_REPORT.md`
(Chinese summary, English file names), exact commands, environment, model,
permission preset, DSH version, per-cohort download/ingestion status,
deviations, and blockers. Append new outputs to
`results/OUTPUT_MANIFEST.csv` if that manifest is still maintained,
preserving prior rows byte-identical.

Report back:

1. download verification: 20/20 items, bytes, size/SHA-256 status, Figshare
   route actually used;
2. per cohort: sections found, patients verified/inferred/blocked, fit spots,
   primary-labelled spots, eligible sections and patients;
3. exact annotation vocabulary per cohort, with every unmapped category
   listed verbatim;
4. panel-gene presence/missing per cohort;
5. every blocker that must be resolved by amendment or lead decision before
   TASK012, with options and a recommendation;
6. confirmation that no model was fitted and no outcome was computed.

Do not start TASK012. External evaluation begins only after the lead accepts
the ingestion QC, patient mappings, and any label amendments.
