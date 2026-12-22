# EXTERNAL EVALUATION PROTOCOL v01 — frozen before external data inspection

- Status: FROZEN
- Freeze date: 2026-12-20 (Asia/Shanghai)
- Task: TASK010
- Applies to: external annotated spatial-transcriptomics evaluation cohorts approved after EXP010 audit; HER2ST remains the internal reference.
- This protocol was frozen before any external cohort count matrix, coordinate file, or annotation file was inspected or downloaded. Later deviations require a dated amendment recorded before any outcome associated with the affected cohort is examined.
- No boundary-score winner, q source, aggregation, or redesign candidate is selected by this protocol. External results are validation evidence for a later research-lead decision, not an automatic redesign trigger.

## 1. Unit of inference and uncertainty

- The patient is the independent unit.
- Multiple sections or replicates from one patient are averaged within patient first. Sections are never pooled as independent observations.
- Report cohort-stratified patient-level results. A cross-cohort summary may be reported only with explicit cohort weights (or as a clearly labelled descriptive range); never pool sections across cohorts.
- Primary uncertainty: patient-level bootstrap within cohort for paired contrasts. Use seed 0 and report the number of resamples with every estimate. With fewer than 8 patients, also report every individual patient value and sign counts; do not present narrow CIs as definitive for 4-7 patient cohorts.
- No p-value-based winner selection is part of this protocol. Exact p values may be descriptive only if clearly labelled and pre-specified in an amendment.

## 2. Labels and label harmonisation

All matching is on the cohort annotation vocabulary after stripping surrounding whitespace and lowercasing; punctuation is normalised only for matching, never by editing spot records.

### Primary endpoint label

- Positive: unambiguous tumour spots per cohort vocabulary (invasive carcinoma / SCC / melanoma / CRC tumour).
- Negative: unambiguous annotated non-tumour spots per cohort vocabulary (stroma, normal epithelium/mucosa, lymphoid aggregates, muscle, adipose, vessels, keratin, etc. when the cohort's vocabulary explicitly treats them as non-tumour).
- Excluded: artifact, undetermined, unannotated, and any mixed tumour-containing category (unless the cohort vocabulary makes a tumour component inseparable; then flag and exclude from primary).
- Boundary edge: graph edge whose endpoints have opposite primary labels. Edges touching excluded spots are excluded from primary evaluation.

### Cohort label crosswalk frozen at v01

- OSCC (Arora): positive SCC; negative lymphocyte-positive stroma, lymphocyte-negative stroma, normal mucosa, glandular stroma, muscle, keratin, artery/vein; excluded artifact.
- CRC CMS (Valdeolivas): positive tumor; negative stroma and non-neoplastic mucosa; any other/mixed/undetermined category excluded unless its name explicitly identifies it as non-tumour or wholly tumour. The exact complete vocabulary must be inspected from the approved annotation file before scoring; any newly seen category is recorded in the flow log and mapped only by a dated amendment before outcomes.
- Breast (Wu): positive invasive cancer; negative stroma, adipose, normal glands, lymphocyte aggregates, and other explicitly non-tumour categories; excluded DCIS for primary (unless DCIS is inseparable from invasive in the annotation vocabulary, then flag); mixed tumour-containing categories excluded. Sensitivity 3 counts DCIS as tumour.
- Melanoma (Thrane): positive melanoma; negative stroma and lymphoid; unannotated excluded. This cohort is blocked in TASK010 because no spot-level annotation file was identified; no scoring can proceed until resolved.
- HER2ST reference: primary = invasive cancer positive; all other labels negative; sensitivity = invasive + cancer in situ; original TASK006 primary result is not changed. HER2ST may be re-scored under both external epithelial panels in the later evaluation for comparability, as a separate reference analysis.

### Pre-specified sensitivity labels

1. Tumour versus stroma only: positive as primary tumour; negative restricted to stromal categories only; all other categories excluded.
2. Mixed tumour-containing categories counted as tumour: primary-positive plus explicitly mixed tumour-containing categories; other excluded categories remain excluded.
3. DCIS counted as tumour in breast cohorts: invasive + DCIS positive; other primary-negative spots unchanged. In non-breast cohorts this sensitivity is identical to primary.

## 3. Graph and coordinates

- Visium: 6-neighbour hexagonal adjacency from array row/column. Use the platform's hexagonal offsets; do not substitute a kNN graph.
- Legacy ST: 4-neighbour grid adjacency.
- Record physical centre spacing per cohort: Visium 100 um, legacy ST 200 um (platform specification); spot diameter 55 um / 100 um respectively. Do not rescale coordinates to a common spacing in the primary analysis. Coordinates remain in microns.
- Graph construction uses only coordinates/array row-column and supplied spot IDs; no distance-threshold tuning after outcomes.
- Use only spots present in the join of counts, coordinates, and annotation by spot ID. No manual per-spot editing; no imputation of missing labels.

## 4. Marker-score panels (fixed before data inspection)

Score construction is unchanged from the frozen HER2ST pipeline: per-gene z-scoring across the spots in a section, then mean of tumour-side panel genes minus mean of stromal-side panel genes. Missing panel genes are recorded and dropped without substitution; do not select replacements after outcomes.

### Primary epithelial-stromal panel (breast, CRC, OSCC)

- epithelial/tumour side: EPCAM, KRT8, KRT18, KRT19, CDH1
- stromal side: COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2

### Breast sensitivity panel

- primary panel plus ERBB2 on the epithelial side.
- Primary breast analysis excludes ERBB2. In the later evaluation, HER2ST is re-scored under both epithelial panels for comparability without changing the original HER2ST result.

### Melanoma panel (separate, lineage-specific)

- melanoma side: PMEL, MLANA, TYR, DCT, MITF, S100B
- stromal side: COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2
- Melanoma tests a lineage-specific score, not the epithelial panel, and is reported separately in any pan-cancer summary.

## 5. Scores, baselines, contrasts, metrics

With frozen MarginMRF settings (n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6) and frozen D/A/P/C definitions from TASK008:

- D_disagreement: 1 - sum_k q_ik q_jk.
- A_affinity_expected: sum_kl q_ik q_jl |affinity_k - affinity_l| / (max(affinity)-min(affinity)); zero and flagged if range is zero.
- P_tumour_state: p_i(1-p_j) + (1-p_i)p_j with w_k=clip((affinity_k+1)/2,0,1), p_i=sum_k q_ik w_k.
- C_current_product: D * clip(|m_field_q_i - m_field_q_j|/0.5, 0, 1).

Simple baselines: marker-score gradient magnitude and m_field gradient magnitude.

Primary estimand: edge-level AUC for q_aniso. Secondary: edge AUPRC and node-adjacency AUC (mean_k6 and max_k6 only). Primary contrasts for q_aniso edge AUC: A-C, D-C, P-D, A-D. All cohort-level contrasts are patient-averaged first. Report mean paired difference, median, fraction positive, and patient sign counts; report all patient values when n<8.

Calibration diagnostics per cohort (and per patient where possible): score tumour AUC, m_field tumour AUC, affinity range, domain-inside NMI where computable (needs an inside/outside truth or evaluable external label approximation; record how computed), and boundary prevalence. Also report label prevalence, boundary-edge prevalence, and size of evaluated patient/section set.

## 6. Inclusion thresholds for a section

A section enters evaluation only if all are true:

- at least 100 primary-labelled spots;
- at least 20 tumour and 20 non-tumour primary-labelled spots;
- at least 10 boundary edges;
- counts, coordinates, and annotations joinable by spot ID without manual per-spot editing.

Sections failing thresholds are reported in a flow table, not silently dropped. Patients with no eligible section are excluded from patient-level summaries and counted. Report both per-section and patient-level eligibility counts.

## 7. Freeze, amendments, and no-winner rule

- Version v01 is frozen 2026-12-20 before downloads/data inspection. It has a SHA-256 recorded in the TASK010 audit report and manifest.
- Deviations require a dated amendment appended before outcomes are seen; all changes are listed with reason and old/new text.
- No boundary-score winner is selected by TASK010; no automatic redesign trigger exists. No post-hoc change of D/A/P/C, hyperparameters, panels, graphs, thresholds, labels, or endpoints will be made after external outcomes are seen.
- External outcomes are validation evidence for a later research-lead decision. Covariate/calibration diagnostics are reported in full; null or unfavourable results are reported plainly.

## 8. Download gate

- TASK010 proposes files in results/metrics/TASK010_download_manifest.csv with every approval_status = PENDING_LEAD_APPROVAL.
- No external data may be downloaded until the research lead approves the exact files. No raw FASTQ/BAM files are proposed.
- The manifest records file sizes, content flags and required/optional status. Any file over 1 GB is flagged in the TASK010 audit report; archives bundling unneeded raw data are not proposed.
- If a candidate is blocked (for example, no spot-level annotation source), no evaluation is attempted until the blocker is resolved by a dated amendment.
