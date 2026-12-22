# TASK006: EXP006 HER2ST real-data pilot

Status: ready, download step gated on explicit user approval
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission: record the actual preset; standing user waiver applies.
Network: ONLY the approved Zenodo download in step 1. Nothing else.
Date: 2026-12-20

## Research lead assessment of EXP005
Accepted, including the weakest-tail removal rule: it was fixed before
execution and fully documented, but note it makes contamination
milder than random removal, so contam results are optimistic.
Headlines: combined degradation AUC 0.877, anisotropic advantage
survives (+0.0114, 114/120 positive), tau monotonicity survives.
Panel quality beats quantity (k2 AUC 0.9119 > k4 0.9105). Contam50
tau MAE improving to 29.0 is bias cancellation, not a better
estimator. Simulation phase is sufficient; move to real data.

## Verified dataset facts (research lead, 2026-12-20)
HER2ST: Andersson et al., Nat Commun 2021, DOI
10.1038/s41467-021-26271-2. Processed data at Zenodo record 4751624,
DOI 10.5281/zenodo.4751624, licence CC BY 4.0. Files are encrypted;
the password is published in the record description on that page.
36 sections, 8 HER2-positive breast cancer patients; pathologist
spot labels for one annotated section per patient (categories include
invasive cancer, in situ cancer, connective tissue, breast glands,
adipose tissue, inflammatory cells). Raw sequencing is restricted
access at EGA EGAD00001008031 and is NOT needed.
Approved download scope, three files only, about 37.5 MB total:
- count-matrices.zip (37.2 MB, md5 d0dd522b61892435d21ac437af289ae5)
- meta.zip (62.6 kB, md5 57d358398d7f8cc1410398aa032ff029)
- spot-selections.zip (212.2 kB, md5 edd47d57c97d9563ca9f3ccc70767c7b)
Do NOT download images.zip (592 MB) or code.zip (997 MB).

## Objective
First real-data pilot: run MarginMRF (anisotropic and isotropic) on
all 36 HER2ST sections with a pre-registered literature marker panel,
evaluate boundary detection on the 8 pathologist-annotated sections,
and report apparent tau per section with failure modes. This is a
feasibility and sanity pilot, not a benchmark claim.

## Step 1: approval gate and download
1. Before any network access, show the user the exact three files,
   sizes, source DOI and destination data/raw/HER2ST/, and wait for
   explicit approval in this session. If approval was already given
   in the session prompt, state that and proceed.
2. Download only those three files from Zenodo record 4751624.
   Verify md5 against the values above; report any mismatch and stop.
   Decrypt with the password from the record description; do not write
   the password into any project file or report. Extract under
   data/raw/HER2ST/. Raw data must not be copied into results/, not
   zipped for sharing, and not committed if git is later approved.
3. Update the HER2ST row in data/metadata/dataset_registry.csv:
   accession 10.5281/zenodo.4751624, source DOI, licence CC BY 4.0,
   download date, annotation_type pathologist_on_8_sections, notes
   with the three file md5s and EGA raw accession. Touch no other row
   except appending SIM-EXP006 is NOT needed (real data).

## Step 2: data inspection (report before modelling)
4. Inventory: sections found, spots per section, genes per section,
   count value range and sparsity, spot-selection columns, meta label
   categories and counts per annotated section. Confirm how array
   coordinates are encoded. Original ST arrays have 200 um centre to
   centre spacing; if array grid coordinates are available, coords_um
   = grid * 200. If only pixel coordinates exist, derive the scale
   from the grid structure and state the assumption explicitly.
   Spacing used for tau must be stated; expect about 200 um, where
   EXP004 showed tau floor bias is large, so tau is apparent width.
5. Pre-registered marker panel, fixed here before seeing results:
   tumor/epithelial: EPCAM, KRT8, KRT18, KRT19, CDH1, ERBB2
   stromal: COL1A1, COL3A1, DCN, LUM, ACTA2, PDGFRA
   Check presence in the gene lists and report missing genes. Missing
   genes are dropped and recorded; do NOT substitute genes after
   seeing performance. A secondary ERBB2-only score may be reported
   as sensitivity, clearly labelled.

## Step 3: preprocessing and model run
6. Per section: keep spots under tissue per spot-selection/meta;
   library-size normalise counts to 10000, log1p; select top 2000
   highly variable genes by variance of log-normalised values within
   the section, but always retain panel genes present. Marker score
   from log-normalised values via scores.marker_score. Record n_spots,
   n_genes_used, panel genes found per section.
7. Fit anisotropic and isotropic MarginMRF with the same
   hyperparameters as simulation (n_domains 4, beta0 0.45, kappa 1.5,
   lambda_couple 0.6, n_iter 40, knn_k 6, seed 0) on all 36 sections.
   If a section fails (too few spots, single-sign field, optimiser
   failure), record the failure status; do not silently skip.
   Tau profile estimator per section/model with spacing from step 4;
   profile_status recorded. Warnings captured and counted.
8. Metrics results/metrics/EXP006_her2st_pilot_metrics.csv, one row
   per section x model: section_id, patient_id, annotated (bool),
   n_spots, spacing_um, model, tau_profile_um, tau_v0_um, n_band,
   profile_status, and for annotated sections the evaluation columns
   below (blank otherwise).

## Step 4: evaluation on annotated sections
9. Primary label: invasive cancer = positive, all other labels
   negative. Sensitivity label: invasive + in situ cancer positive.
   Boundary ground truth: a spot is boundary_true if it has a grid
   neighbour (array adjacency, or knn distance <= 1.5 x spacing if
   grid unavailable) with the opposite primary label. Report per
   annotated section and model: boundary AUC (boundary_prob vs
   boundary_true), tumor AUC (m_field vs primary label), same for
   sensitivity label. Paired anisotropic minus isotropic differences
   across the 8 sections: mean, median, fraction positive. n=8 is
   small; descriptive only, no p values, no bootstrap theatre.
   Sections where a class is absent get explicit status, not NaN
   silently.
10. Figure FigEXP006_her2st_example_v01 (pdf+png) with source data:
    one annotated section chosen by a pre-stated rule (the section
    with median boundary AUC under anisotropic), panels: pathologist
    label, m_field, boundary_prob, each with scale bar. Plus a
    per-section paired AUC dot plot if space allows, or second figure
    FigEXP006_her2st_paired_v01. Colourblind-safe palette.
11. Append EXP006 outputs to results/OUTPUT_MANIFEST.csv with verified
    hashes; verify all previous rows unchanged. Full test suite green;
    add a small test for the boundary-label construction on a
    synthetic grid.
12. RUN_REPORT.md in experiments/EXP006_her2st_pilot/: Chinese
    summary; download provenance (files, md5, licence, approval);
    data inventory; panel genes found/missing; per-section table;
    annotated-section AUCs and paired differences; tau distribution
    across 36 sections with spacing caveat; failure modes with
    section ids; warnings; files/hashes; deviations; blockers.
    Report disappointing sections plainly with ids.

## Forbidden in this task
- Downloading anything beyond the three approved files; any other
  network use; package installs; deleting files; computer use.
- Writing the decryption password into project files or the report.
- Substituting marker genes, tuning hyperparameters, or choosing the
  example section by best performance after seeing results.
- Overwriting EXP001-EXP005 outputs; running
  scripts/10_run_baseline_simulation_check.py; git commit without approval.
- Clinical claims. This is a methods pilot on public data.

## Acceptance criteria
- Approval recorded, three files md5-verified, registry updated.
- 36 sections attempted with explicit status per section/model.
- Annotated evaluation with paired differences and label definitions.
- Tau reported as apparent width with spacing caveat.
- Manifest updated, tests green, report complete with failure modes.

## When done
Tell the user: TASK006 done, mean boundary AUC aniso vs iso on
annotated sections, paired difference, tau median/range, worst
section and why, any blocker. Next: baselines and calibration
planning with the research lead.
