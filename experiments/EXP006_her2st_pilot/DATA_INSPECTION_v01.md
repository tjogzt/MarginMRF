# EXP006 HER2ST data inspection v01 (written before model fitting)

- Date: 2026-12-20 (Asia/Shanghai)
- Source: Zenodo 4751624 (CC BY 4.0); only the three approved files were downloaded.
- Raw files and md5: see data/metadata/download_manifest.csv (three HER2ST rows).
- This note records the join/duplicate/zero-library audit and the handling rules fixed before modelling. No model was fitted at the time of writing.

## Inventory

- Count matrices: 36 sections, A1..H3 (all files loaded); per-section spots n=176..712, genes n=14861..15842.
- Spot-selection: 36 files, rows=177..712; every row has selected=1 (no selected=0 rows in any file).
- Labeled metadata: 8 files for annotated sections A1, B1, C1, D1, E1, F1, G2, H1.
- Count values: per-spot library total 0..47186 (min before zero filtering is the D5 zero-library spot); max single count 465; sparsity (zero fraction) 0.7154..0.9428.
- Duplicate spot ids: 0 across all 36. Duplicate gene names: 0 across all 36. No de-duplication was needed.
- Full audit: results/metrics/EXP006_her2st_data_audit_v01.csv (36 rows x 26 cols); label counts: results/metrics/EXP006_her2st_label_counts_v01.csv (41 rows).

## Spot matching audit

- Count matrix row index is the array grid id (e.g. 10x13); spot-selection has integer columns x and y. The join key count_index == str(int(x))+"x"+str(int(y)).
- Totals: count-matrix spots 13620; selected spot-selection rows 13653; matched selected spots 13620; selected rows not in count matrix 33; count-matrix spots not in selection 0. Therefore all count spots are selected, and 33 selection-only spots are dropped because they have no expression data (0.24% of selected rows).
- Per-section counts are in EXP006_her2st_data_audit_v01.csv columns n_spots_count, selection_selected, n_match_selected, n_selected_not_in_count, n_count_not_in_selection, n_spots_used.
- Handling rule fixed before modelling: modelling/evaluation set = matched selected count-matrix spots; selection-only spots are NOT imputed and are dropped with the audit count retained.

## Zero-library rule (reported before modelling)

- One zero-library spot exists, only in D5: D5 n_spots_count=306, zero_library_spots=1, n_spots_used=305. All other 35 sections have 0 zero-library spots.
- Rule fixed before modelling: exclude zero-library spots from library-size normalisation, feature selection, model fitting and all summaries. No imputation. Total n_spots_count=13620 -> n_spots_used=13619. D5 is unannotated, so annotated evaluation is unaffected.

## Coordinates / spacing

- Count-matrix index x,y is an integer array grid (integer step 1). Using the task-provided ST array center-to-center spacing, coords_um = [x*200, y*200] microns. Only the index grid is used for model coordinates.
- The spot-selection new_x/new_y floats agree with metadata x/y to 3 decimals (they are used only to map meta rows to selection); new_x/new_y and pixel coordinates are not used as model distance coordinates.
- Spacing caveat for all tau values: array center-to-center spacing is 200 um; tau is an apparent width on this grid and is not a calibrated physical width at this stage.

## Annotated-section label audit (labels matched to count-matrix spots; n labelled = labeled_matched_count)

Primary label: invasive cancer = positive; all other labels = negative.  
Sensitivity label: invasive cancer + cancer in situ = positive; all other labels = negative.  
Boundary_true uses only the labeled spots that enter evaluation: a labeled spot is boundary_true iff a supplied 4-neighbour grid neighbour has the opposite primary/sensitivity label. No unlabeled neighbour contributes.

| section | meta_rows | meta_matched_selection | labeled_matched_count | primary positive | primary boundary_true | sens positive | sens boundary_true |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A1 | 348 | 348 | 346 | 282 | 49 | 303 | 75 |
| B1 | 295 | 295 | 295 | 63 | 31 | 63 | 31 |
| C1 | 177 | 177 | 176 | 127 | 41 | 127 | 41 |
| D1 | 309 | 309 | 306 | 139 | 68 | 139 | 68 |
| E1 | 587 | 587 | 587 | 340 | 195 | 340 | 195 |
| F1 | 692 | 691 | 691 | 577 | 175 | 577 | 175 |
| G2 | 475 | 467 | 467 | 140 | 148 | 160 | 190 |
| H1 | 613 | 613 | 613 | 90 | 52 | 187 | 103 |

- 8 annotated sections total: labeled_matched_count=3481; primary positive=1758; primary boundary_true=759; sensitivity positive=1896; sensitivity boundary_true=878.
- Metadata rows not matched to count spots (excluded from evaluation, explicitly counted): A1 2, C1 1, D1 3, F1 1, G2 8. The F1 and G2 mismatches are metadata rows with missing x/y coordinates (F1 one `immune infiltrate`, G2 eight `adipose tissue`) and cannot be mapped to any spot (meta_matched_selection: F1 691/692, G2 467/475). These losses are not silent: they are the difference meta_rows - labeled_matched_count in the audit CSV; the multi-spot selection-only losses are the A1 2, C1 1, D1 3 (and other count-vs-selection gaps) entries in n_selected_not_in_count.
- Label categories in labeled metadata: invasive cancer, cancer in situ, connective tissue, adipose tissue, breast glands, immune infiltrate, undetermined. Undetermined is negative under both label definitions (as required by "all other labels negative").
- Label counts (meta and matched-count) are in EXP006_her2st_label_counts_v01.csv.
- Marker panel presence: all 12 pre-registered genes were found in all 36 count matrices (0 missing): tumor EPCAM, KRT8, KRT18, KRT19, CDH1, ERBB2; stromal COL1A1, COL3A1, DCN, LUM, ACTA2, PDGFRA.
- ERBB2-only sensitivity was NOT run (per clarification).

## Preprocessing rules fixed before modelling

- Library-size normalise each used spot to 10000 counts (total count positivity required; the D5 zero spot excluded), then log1p.
- Select top 2000 HVGs by variance of the log-normalised values within each section; always retain the 12 panel genes where present (all present here).
- Marker score = scores.marker_score on the log-normalised selected-gene matrix (per-gene z-score across used spots; mean tumor panel minus mean stromal panel).
- Model hyperparameters same as simulation: n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6, n_iter=40, knn_k=6, seed=0; anisotropic vs isotropic only differs.
- tau profile: tau.estimate_signed_distance on m_field with spacing 200 um then tau.fit_tau_profile(s_max=800); v0 tau_est_um recorded for every fit.
