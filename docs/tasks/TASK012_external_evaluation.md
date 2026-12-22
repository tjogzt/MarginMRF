# TASK012 — External evaluation outcomes (EXP011)

- Date: 2026-12-20 (Asia/Shanghai)
- Prerequisite: TASK011 complete; protocol v01 + amendment01 + amendment02 frozen. Amendment02 resolves all label/mapping blockers. Read amendment02 in full before starting; it is part of this task spec.
- Scope: Stage A (metadata + labels + eligibility, no outcomes) then Stage B (fits and outcomes). No winner selection, no redesign trigger, no hyperparameter/panel/label changes after Stage B begins.

## Stage A — mapping retrieval, crosswalk v02, eligibility (no outcomes)

1. OSCC mapping attempt (bounded): download the Arora et al. Nat Commun 2023 Supplementary Information PDF only (approved in amendment02 section 7; record URL, bytes, SHA-256 in the download log as a new row), extract Supplementary Table 1; also record GEO GSE208253 per-sample characteristics fields. Determine whether a sample_1..12 -> patient mapping exists. Save extracted table verbatim to results/metrics/EXP011_oscc_supplementary_table1_v01.csv (or a NOT_FOUND record with what was checked). Do not download any other new file.
2. CRC mapping: update patient-section map provenance to VERIFIED_FROM_PUBLICATION_TABLE citing Valdeolivas Table 1 (A551763=S1_Cec, A595688=S2_Col_R, A416371=S3_Col_R, A120838=S4_Col_Sig, A121573=S5_Rec, A938797=S6_Rec, A798015=S7_Rec/Sig non-neoplastic). A798015 status NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION.
3. Apply amendment02 crosswalk: write EXP011_label_crosswalk_v02.csv (all 73 vocabulary rows with primary/S1/S2/S3 label or exclusion status per amendment02 sections 2-5; zero UNMAPPED rows; assert this in tests). Canonical spot files are not edited; labels are derived at analysis time from annotation_raw via this crosswalk.
4. Recompute eligibility per section x label set (primary, S1, S2, S3) under frozen thresholds: EXP011_eligibility_v01.csv with n_labelled, n_pos, n_neg, n_boundary_edges, eligible, reason. Expected checks (assert, investigate if different): breast primary 1/6 (CID4535), breast S2 6/6, CRC primary 12/14 sections and 6/7 patients, OSCC primary 12/12 sections.
5. Stage A stop-report to lead before Stage B only if: OSCC mapping found with a structure other than 12->10, or any expected check in (4) fails, or any category remains unmapped. Otherwise proceed directly to Stage B in the same run and report Stage A results at the top of the final report.

## Stage B — fits and outcomes

Reuse frozen pipeline exactly: amendment01 preprocessing (library-size log1p CP10k, HVG top2000 ddof=0 stable argsort, panel genes retained, marker score z-scored across fit spots), Visium hex graph offsets from amendment01, MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6, n_iter=40, seed=0), anisotropic and isotropic fits per section. Reuse EXP008 code paths for _edge_scores/aggregate/_q_and_mf semantics (import or copy with provenance note; do not re-derive D/A/P/C).

Fits required:
- Every external section eligible under >=1 label set, primary epithelial-stromal panel: aniso + iso. (A798015 sections and any section eligible under no label set: not fitted, recorded.)
- Breast 6 sections additionally with ERBB2 sensitivity panel: aniso + iso (separate fit; score changes, so q changes).
- HER2ST 8 annotated sections re-scored under primary panel and ERBB2 panel as separate reference analysis (primary + sensitivity DCIS labels as in EXP008). HER2ST primary-panel edge results must reproduce EXP008 HER2ST edge AUCs within 5e-7 as a regression gate; if the gate fails, stop and report before interpreting external results.

Per section x label set (only where eligible) compute:
- Edge level (hex graph edges with both endpoints labelled): AUC and AUPRC for D, A, P, C under q_aniso (primary), q_iso and q_init (secondary); baselines: |marker score gradient| and |m_field_q_aniso gradient| edge AUC/AUPRC.
- Node adjacency (secondary): mean_k6 and max_k6 aggregations of D/A/P/C under q_aniso; truth = labelled spot adjacent to opposite-label labelled spot. Node truth/score restricted to labelled spots; aggregation uses all hex neighbours' edge scores where the neighbour is labelled (record neighbour-count distribution; spots with zero labelled neighbours excluded and counted).
- Calibration/diagnostics: marker-score tumour AUC, m_field_q_aniso tumour AUC, affinity range and affinity vector, boundary-edge prevalence, label prevalence, hard-domain (argmax q_aniso) vs label NMI on labelled spots, fit-spot count, labelled-spot count.

Aggregation and contrasts (patient first, cohort-stratified, never pooled sections):
- CRC: average Rep1/Rep2 within patient (6 tumour patients). Breast: 1 section/patient (primary n=1 descriptive only; S2 n=6). OSCC: patient level n=10 if mapping found; else section-level table + unknown-clustering bounds per amendment02 section 7 (enumerate 1,485 two-pair + 220 triple partitions; report min-max patient-mean for each AUC and contrast; sign-robust flag).
- Primary contrasts on q_aniso edge AUC: A-C, D-C, P-D, A-D, per cohort x label set. Report patient-mean, median, fraction positive, sign counts, every patient value (n<8), and patient-bootstrap 95% CI (10,000 resamples, seed 0) labelled descriptive for n<8. Same for AUPRC as secondary. No p-value winner selection.
- Cross-cohort summary: descriptive range across cohorts only, per label set, with cohort n stated. Breast primary (n=1) excluded from any cross-cohort range; breast S2 never mixed with other cohorts' primary.

## Deliverables

- experiments/EXP011_external_evaluation/RUN_REPORT.md (Stage A results first, then outcomes; null/unfavourable results plainly; no winner language)
- configs/EXP011_config_v01.json (panels, hyperparameters, label sets, seeds, thresholds; hash recorded in report)
- scripts/34_run_external_cohort_evaluation.py (+ stage A helper only if needed)
- results/metrics/EXP011_label_crosswalk_v02.csv
- results/metrics/EXP011_eligibility_v01.csv
- results/metrics/EXP011_patient_section_map_v02.csv
- results/metrics/EXP011_section_metrics_v01.csv (one row per section x panel x label set x q_source x score x level/aggregation)
- results/metrics/EXP011_patient_metrics_v01.csv
- results/metrics/EXP011_contrasts_v01.csv
- results/metrics/EXP011_calibration_v01.csv
- results/metrics/EXP011_oscc_clustering_bounds_v01.csv (only under fallback; else mapping provenance file)
- results/metrics/EXP011_her2st_reference_v01.csv
- tests/83_test_external_evaluation.py: crosswalk completeness (0 unmapped, 73 rows), eligibility expected checks, D/A/P/C in [0,1], q rows sum to 1, HER2ST regression gate, partition counts 1485/220 under fallback, patient aggregation correctness on synthetic reps.
- Append OUTPUT_MANIFEST.csv rows with SHA-256 for all new outputs; full test suite run reported.

## Hard rules

- No outcome-dependent changes after Stage B begins. Any bug fix that changes numbers after first outcome computation is logged in the report with before/after values.
- Labels never enter fitting. Fit set per amendment01.
- Do not describe OSCC sections as patients under the fallback; do not present breast primary n=1 as cohort evidence; do not pool label sets or cohorts.
- Stop and report instead of improvising if: HER2ST regression gate fails, any panel gene missing in a fitted section, affinity range zero in any section (record and continue only for that section's A score = 0 flagged, per v01), or eligibility expected checks fail.
