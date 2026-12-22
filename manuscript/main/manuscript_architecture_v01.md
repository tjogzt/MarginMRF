# Manuscript architecture v01 — TASK016
**Status:** planning/audit document only; not a full manuscript draft.
**Date:** 2026-12-21
**Evidence source:** manuscript/main/claim_evidence_ledger_v01.csv (91 claims). Claim IDs in square brackets refer to that ledger.

## 1. Working title and thesis

**Working title:** Boundary-score construction determines the transportability of spatial tumour-margin inference.

**One-sentence thesis:** MarginMRF separates the domain-posterior source from the boundary-score construction; across the available simulation, HER2ST and external pathology-labelled evaluations, anisotropic coupling most consistently improves disagreement-type scores, while affinity-state and product constructions that dominate an aligned simulation do not transport uniformly and no single construction is best across the evaluated cohorts.

**Scope sentence to carry into the abstract:** The claim that the C (current-product) construction was never best is limited to the primary-label/S2 external cohort analyses and HER2ST mean results [CBEST-01]; it is not a statement about every sensitivity label set (CRC S1 is an exception [CBEST-02], ABS-06).

## 2. Abstract skeleton (numbers only from ledger IDs)

- **Problem.** Boundary scores for spatial tumour margins are compared under heterogeneous pathology labels, yet the field lacks a clean separation between the domain posterior and the score construction. [No single prior claim asserted; background.]
- **Decomposition.** We separate domain-posterior source (q_init, q_iso, q_aniso) from boundary-score construction (D disagreement, A affinity-state, P tumour-state/product, C current product): the four scores make different assumptions about how a domain posterior becomes a boundary ranking. [SIM-01; SIM-03; ABS-09]
- **Data.** Aligned simulation: 120 datasets (3 geometries × 4 tau × 10 seeds) [SIM-01]. HER2ST: 8 pathologist-annotated sections (3,481 labelled spots) [HER-01]. External pathology-labelled cohorts: OSCC (10 patients, 12 sections), CRC (6 patients, 12 sections; 12 of 14 sections eligible) and breast S2 (6 patients, 6 sections) [ABS-01; ABS-02; ABS-03; Table 1]. All external analyses use patient-level means, not pooled sections.
- **Principal findings.** In the aligned simulation edge-level evaluation, q_aniso means ordered P 0.9593 > C 0.8268 > A 0.7796 > D 0.6948 [SIM-01], and q_aniso outperformed q_iso for D (+0.0985) and A (+0.0252), but not P (−0.0024) [ANISO-01; ANISO-02; ANISO-03]. This hierarchy did not transport: on HER2ST edge-level, D 0.6105, A 0.6155, P 0.5638, C 0.5890; D−C was +0.0215 vs −0.1320 in simulation and P−D −0.0467 vs +0.2646 [SIM-05; ANISO-06]. Across external cohorts the best construction differed (OSCC primary: A 0.6597; CRC primary: P 0.7055; breast S2: P 0.6501) and every primary-label cross-cohort contrast range spanned zero [ABS-01; ABS-02; ABS-03; ABS-05; ABS-09]. Simple marker/m_field gradient baselines exceeded every D/A/P/C value in three CRC epithelial-primary rows [BASE-03].
- **What transports.** q_aniso had the highest mean D/A/P/C AUC in all 16 external cohort×label×panel rows [QINIT-01], and its edge-level aniso−iso differences were positive for D, A and C in all three primary-label cohorts, while P was near zero/mixed [ANISO-07; ANISO-08]. q_init was not uniformly worse and beat q_aniso for CRC primary C and P [QINIT-02]. In simulation only combined weak-score/independent-domain conditions reversed both contrasts [TRANSPORT-01].
- **Mechanisms tested and not confirmed.** The score-AUC moderator hypothesis failed in 22 patients (pooled rho vs P−D −0.072, p=0.751; vs D−C −0.313, p=0.156) [MOD-01]. EXP014 found tau was not the main sign-flip factor [EXP14-02], score SNR was the main D−C flip factor in simulation [EXP14-03], and band-exclusion variants were affected by AUC ceiling [EXP14-04]. The EXP015 affinity-mismatch gate failed: P−D declined 0.1959→0.1678 but never crossed zero [EXP15-01], so no proxy was frozen and no external check was performed [EXP15-03].
- **Limitation.** These data do not benchmark published spatial-domain methods [WORD-07], do not calibrate boundary probabilities [WORD-02], do not establish conserved boundary width [WORD-04], immune permeability [WORD-05], clinical association [WORD-06], pan-cancer generalisation [WORD-03], a learnable HMRF-GNN [WORD-01] or a causal mechanism [WORD-08]. Tau estimators are biased [TAU-01–TAU-07]; patient numbers are small [ABS-01–03]; multiple label sets and boundary geometries are not interchangeable [ABS-05; EXP14-04].

## 3. Introduction logic

1. **Boundary estimand problem.** A spatial tumour margin is an edge-level target: an edge is a boundary edge when adjacent spots differ in pathology or inferred state. The quantity we rank (boundary edge) is not the same as the label unit (spot/pathology label) or the model unit (domain posterior). This distinction must be explicit before comparing score constructions. [SIM-07; HER-01; Table 1]
2. **Two separate modeling choices.** MarginMRF makes a domain posterior q (from a fixed encoder + KMeans + mean-field MRF; q_init before messages, q_iso without anisotropic weights, q_aniso with anisotropic weights) and then transforms it into an edge score (D, A, P or C). A claim about a boundary score must therefore identify both the posterior source and the score construction. [SIM-03; QINIT-01; QINIT-02]
3. **Why transportability is the question.** Simulated aligned domains produce a clear ordering [SIM-01; SIM-02], yet small pathology-labelled datasets use different label vocabularies, boundaries and cancer biology [ABS-01–03; ABS-05; HER-01]. A single simulation-selected score need not survive these changes. The observed question is not "which score is best?" but "which part of the construction travels?"
4. **Gap addressed by MarginMRF.** Existing work on spatial-domain discovery does not systematically evaluate boundary-score construction and transportability on the same labelled spots; our contribution is a factorial decomposition and an empirical audit. It is not a claim that MarginMRF outperforms published domain callers (no such benchmark was run) [WORD-07].
5. **What this paper is not.** We do not estimate a probabilistic margin, a conserved width, immune permeability, a clinical association or pan-cancer generalisation; those claims are killed or unsupported by the ledger [WORD-01–WORD-08; TAU-06].

## 4. Results subsections

### Results 1 — "A factorial decomposition: domain posterior source and boundary-score construction"
**Question:** In a controlled aligned setting, how much of boundary-score performance is attributable to the domain posterior source, the score construction and the node aggregation?
**Evidence/claim IDs:** EXP008 120-dataset edge-level and node-level factorial; q_aniso edge means and contrasts [SIM-01; SIM-02]; q source effects are score-dependent [SIM-03]; aggregation [SIM-04]; q_init is a diagnostic competitor, not default [QINIT-03]; aniso-vs-iso for D/A/P/C [ANISO-01–ANISO-05]; no candidate passes the advancement gate [SIM-06].
**Figure/table:** Fig2; SuppTable1.
**Allowed conclusion:** In aligned simulation, the ordering of boundary-score constructions depends on q source and aggregation; q_aniso helps D/A/C but not P; no candidate earned advancement.
**Explicit non-claim:** These simulation rankings do not establish real-data superiority, a winner, or a causal mechanism.

### Results 2 — "The aligned-simulation ordering does not transport to HER2ST"
**Question:** Does the simulation ordering hold on pathologist-annotated HER2ST, and what happens under different boundary definitions?
**Evidence/claim IDs:** HER2ST is 8 annotated sections of 36 (3,481 labelled spots) [HER-01]; edge-level q_aniso means [ANISO-06]; the D−C and P−D sign differences from simulation [SIM-05]; pilot aniso-vs-iso boundary AUC +0.0089, 3/8 positive [ANISO-09]; tumour AUC near equal and sensitivity analysis [HER-02]; heterogeneity/H1 [HER-03]; simple baselines [BASE-01; BASE-02]; estimand difference [SIM-07].
**Figure/table:** Fig3; SuppTable2.
**Allowed conclusion:** The simulation hierarchy does not transport to HER2ST; anisotropic coupling does not have a robust section-level advantage there; a pure edge-domain disagreement construction is a descriptive tie, not a winner.
**Explicit non-claim:** No benchmark superiority, no generalisation, and no inference from 8 sections as if they were 36 independent validation sections.

### Results 3 — "External cohorts show cohort-dependent score performance and no universal construction"
**Question:** On external pathology-labelled cohorts, which D/A/P/C construction performs best, and is the ranking consistent across cohorts, label sets and baselines?
**Evidence/claim IDs:** OSCC primary absolute/contrasts [ABS-01]; CRC primary [ABS-02]; breast S2 [ABS-03; ABS-04]; cross-cohort ranges span zero [ABS-05]; best construction differs [ABS-09]; C scope [CBEST-01; CBEST-02; CBEST-03; ABS-06]; baseline exceptions in CRC primary/S1/S3 [BASE-03; BASE-04]; q-source overall [QINIT-01]; aniso−iso external pattern [ANISO-07; ANISO-08; ANISO-10].
**Figure/table:** Fig4; Table2; SuppTable2.
**Allowed conclusion:** In the external cohorts the top construction differs by cohort and label set; every primary-label cross-cohort contrast interval spans zero. C was not top in the primary/S2 cohort analyses or HER2ST mean results, but was top in CRC S1. Gradient baselines can beat all D/A/P/C scores in specific CRC rows.
**Explicit non-claim:** No single construction is universally best; no winner is selected; "C never best" is not stated outside the specified scope; results do not support pan-cancer generalisation, clinical association, or immune permeability.

### Results 4 — "Anisotropic coupling helps disagreement-type scores most consistently, but not P"
**Question:** Which part of the boundary-score machinery transports across the evaluated settings?
**Evidence/claim IDs:** simulation aniso-vs-iso D/A/P/C [ANISO-01–ANISO-05]; HER2ST aniso-vs-iso [ANISO-06; ANISO-09]; external primary-label aniso-vs-iso [ANISO-07; ANISO-08; ANISO-10]; q_aniso overall external [QINIT-01; QINIT-02]; aggregation [SIM-04]; q_init exceptions [QINIT-02; QINIT-05].
**Figure/table:** Fig4B; SuppTable2.
**Allowed conclusion:** Across the tested settings, anisotropic coupling gave the most consistent gains for disagreement-type scores; q_aniso had the highest average D/A/P/C AUC across external analyses; P gains were small or inconsistent; q_init and q_iso remain score-specific alternatives.
**Explicit non-claim:** "Aniso helps D/A" does not mean it helps only D/A or all scores; no causal claim or universal q-source winner.

### Results 5 — "Candidate explanations for P's failure do not survive the pre-specified tests"
**Question:** Do tau/SNR/label-variant structure, a score-AUC moderator, or affinity mismatch explain the failure of P?
**Evidence/claim IDs:** EXP009 multi-factor transportability [TRANSPORT-01–04; SIM-08; SIM-09]; moderator null [MOD-01–05]; EXP014 tau not main [EXP14-02], SNR main for D−C [EXP14-03], ceiling [EXP14-04], truth-sign P advantage [EXP14-01], proxy branch not entered [EXP14-07]; EXP015 mismatch gate failed [EXP15-01; EXP15-02; EXP15-03]; mismatch diagnostic limits [EXP15-04–06]; tau bias/width limits [TAU-01–TAU-07]; post-hoc range [POSTHOC-01–03].
**Figure/table:** Fig5; SuppFig1; SuppTable3; SuppTable5.
**Allowed conclusion:** None of the candidate mechanisms is confirmed. The simulation did not reproduce P's failure mode; the affinity-mismatch gate failed; tau is biased; no proxy was frozen.
**Explicit non-claim:** The null simulation result does not falsify the OSCC pEMT/affinity-mismatch hypothesis; no mechanistic, clinical or generality claim can be made.

## 5. Discussion structure

- **Interpretation.** Frame the paper as a boundary-score transportability audit, not a model-winner paper: domain posterior source and boundary-score construction must be analysed separately [SIM-03; QINIT-01; ANISO-07].
- **What transports.** Anisotropic coupling has the most consistent descriptive signal for D/A/C across simulation and external analyses; not for P [ANISO-01–08]. C was not top in the main primary/S2 external analyses or HER2ST mean results [CBEST-01], but this is scoped and has a sensitivity exception [CBEST-02; ABS-06].
- **Failure modes and label-geometry limits.** Label-set definitions, mixed-label exclusion, boundary graph/estimand and label prevalence all change which score appears best [ABS-05; SIM-07; EXP14-04; HER-03]. HER2ST has only 8 annotated sections [HER-01].
- **Simulation-to-real gap.** Aligned simulation ordering is not a reliable oracle [SIM-05]; EXP009 shows multifactorial sensitivity [TRANSPORT-01–03]; EXP014 tau/SNR factorial is descriptive and ceiling-limited [EXP14-02–06]; EXP015 mismatch gate failed [EXP15-01–06].
- **Tau/width paragraph.** Report tau only as an apparent, biased estimator; no conserved width claim [TAU-01–07; WORD-04].
- **What would be required for confirmation.** A new independent, pre-specified pathologist-labelled cohort with a frozen score/proxy and threshold, a published-method benchmark, probability calibration, and an independent width standard; none of these were done here. Do not treat the existing 22 patients as confirmation [MOD-01; EXP15-03].
- **Limitations to state explicitly.** Fixed encoder + KMeans + mean-field MRF (not a learnable HMRF-GNN) [WORD-01]; no probability calibration [WORD-02]; no pan-cancer, clinical, immune or wet-lab evidence [WORD-03, WORD-05, WORD-06]; small patient numbers [ABS-01–03]; no formal multiplicity correction; no published benchmark [WORD-07].
- **Positioning paragraph.** This document is written to a high standard of evidence and limitation reporting. It does not establish readiness for any named journal, including Nature Methods; a submission claim would need external benchmark, calibration, independent validation and a stated scope.

## 6. Methods checklist (mapped to source files; see methods_provenance_checklist_v01.csv for the exhaustive checklist)

| Methods block | Primary source(s) | Status / note |
|---|---|---|
| Simulator / geometry / seeds | src/marginmrf/03_tissue_margin_simulator.py; src/marginmrf/04_regime_transportability_simulator.py; configs/EXP008–EXP015 | documented in configs/scripts; no new simulation needed |
| Fixed encoder (SVD6 + two k6 smoothing passes) | src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py | fixed implementation; not a learnable GNN [WORD-01] |
| KMeans posterior and affinity | src/marginmrf/01_marginmrf_mean_field_model.py | K=4, n_init=10, seed=0/simulation seed; fixed hyperparameters |
| Mean-field MRF and anisotropic weights | src/marginmrf/01_marginmrf_mean_field_model.py | equations in code; hyperparameters fixed; no learning |
| D/A/P/C formulas and aggregation | scripts/19_run_boundary_score_factorial.py; scripts/34_run_external_cohort_evaluation.py | frozen formulas; edge primary estimand; aggregation defined for node analyses |
| Preprocessing (simulation, HER2ST, external) | configs/EXP006_config_v01.json; configs/EXP011_config_v01.json; experiments/EXP011_external_evaluation/RUN_REPORT.md | external: log1p 10k, top 2000 HVG + panel genes; HER2ST analogous |
| Panels | EXP006/EXP011 configs and reports; EXP005 config | fixed 8+8 simulation; 12-gene HER2ST; external epithelial/ERBB2; no panel search |
| Cohorts, patients, sections, labels | EXP010/EXP011 reports and metrics; data/metadata/dataset_registry.csv | patient mapping provenance; breast primary n=1; label set aliases flagged |
| Evaluation edges | EXP008/EXP011 scripts and reports | simulation grid4; HER2ST grid4; external hex; EXP014/EXP015 Delaunay; do not mix |
| Uncertainty / multiplicity | EXP008–EXP015 reports | 10,000-resample bootstrap seed 0 descriptive CIs; moderator p-values unadjusted; no multiple-testing correction |
| Software / environment | EXP001–EXP015 RUN_REPORT headers | Python 3.12.7, numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, sklearn 1.6.1, matplotlib 3.9.3; requirements.txt is not pinned |
| Data accessions / licences | data/metadata/dataset_registry.csv; EXP010 report | HER2ST CC BY 4.0; OSCC CC BY 4.0 article, Figshare data licence UNVERIFIED; CRC/breast CC BY 4.0 |
| Code / reproducibility | scripts/, configs/, results/OUTPUT_MANIFEST.csv | local workspace only; no git repository; no public archive DOI; no code LICENSE file; raw data not redistributed |

## 7. Boundary-score construction and claim mapping summary

- The title and thesis use only [SIM-01], [SIM-05], [ANISO-01–08], [ABS-01–03], [ABS-05], [CBEST-01], [WORD-07] and [WORD-08].
- The Results conclusions avoid any claim killed by the ledger: no calibrated probability, no learnable GNN, no pan-cancer generalisation, no conserved width, no immune permeability, no clinical association, no SOTA.
- Where wording would exceed the ledger (especially "C never best across all external analyses"), use the scoped claim [CBEST-01] and the exception [CBEST-02; ABS-06].

## 8. Readiness statement

High-standard writing is not the same as readiness for a specific high-tier journal. This architecture is an evidence-bounded audit: the study lacks a published spatial-domain method benchmark [WORD-07], probability calibration [WORD-02], a validated unbiased width estimator [TAU-06; TAU-07], a large independent patient cohort [ABS-01–03], and a confirmed mechanism [WORD-08]. Those are stated as limitations; the manuscript does not claim a winner, a validated mechanism, or Nature Methods readiness.
