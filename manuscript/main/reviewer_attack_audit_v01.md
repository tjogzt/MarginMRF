# Reviewer-attack audit v01 — TASK016

**Date:** 2026-12-21
**Scope:** evidence audit only; no refits, no new outcome analyses, no new cohort downloads. This document supersedes the old one-line reviewer_attack_log in interpretation, but does not modify that historical file (TASK016 boundary).
**Ledger:** manuscript/main/claim_evidence_ledger_v01.csv.
**Disposition codes:** W = writing fix (claim/limitation rewrite); S = supplementary-analysis candidate for lead approval (NOT run here; out of TASK016 scope); H = hard limitation to state explicitly.

## Summary table (12 mandatory attacks)

| ID | Attack | Severity | Existing defence (evidence) | Missing evidence | Disposition |
|---|---|---|---|---|---|
| A01 | No benchmark against published spatial-domain methods | High | Only internal baselines (marker gradient, m_field gradient, GMM2, KMeans4, pure D) [BASE-01–04]; no published-method benchmark claim. | No implementation/reproduction of published spatial-domain callers, no common benchmark or held-out comparison. | H + W; S (lead approval, out of scope): benchmark against a pre-declared method set. |
| A02 | Fixed encoder/KMeans prototype versus HMRF-GNN wording | Critical | src/marginmrf/01_marginmrf_mean_field_model.py: standardization -> top-6 SVD -> two rounds of k6 neighbour smoothing; KMeans4; fixed mean-field MRF messages; no trainable parameters, loss or optimizer [WORD-01]. | No learnable GNN, no training evidence; old README/reviewer-log wording is stale. | W (mandatory): call it fixed-encoder KMeans-initialized mean-field MRF; never GNN/HMRF-GNN. H. |
| A03 | K=4 and fixed hyperparameters: provenance and sensitivity | High | K=4, beta0=.45, kappa=1.5, lambda=.6, n_iter=40, knn_k=6 fixed from EXP001 and never tuned; configs/EXP008_config_v01.json; EXP005 varied marker/noise only [PANEL-01; PANEL-02]. | No K/hyperparameter sensitivity sweep; n_domains=4 and graph k=6 are design choices, not validated optima. | W + H; S (out of scope): prespecified K/graph sensitivity grid. |
| A04 | Marker-panel dependence and cancer-specific biology | High | Simulation EXP005: 8 prespecified panel/noise conditions, aniso advantage persisted (+.0092 to +.0197); HER2ST panel deltas small on average [PANEL-01–03]. | No independent panel validation; ERBB2-only not run; panels chosen per cancer type; no panel-selection uncertainty; cancer-specific marker biology unmodelled. | H + W; S (out of scope): predeclared panel perturbation/sensitivity in external cohorts. |
| A05 | Heterogeneous pathology labels and multiple label sets | High | EXP010/EXP011 frozen crosswalk v02 (73 rows, 0 UNMAPPED), primary/S1/S2/S3 definitions; label-source provenance; aliases flagged [ABS-05; ABS-06; HER-01]. | No inter-pathologist concordance, no shared ontology, different label meanings across cohorts; mixed-label exclusion and sensitivity definitions change rankings; CRC S1 makes C top [CBEST-02]. | H + W: never pool label sets or claim one universal ranking; label sets explicit. S (out of scope): harmonised pathology re-audit. |
| A06 | Small patient numbers; section-versus-patient inference | High | OSCC 10 patients/12 sections; CRC 6 eligible patients/12 sections; breast S2 6 patients/6 sections; patient-level means not pooled sections; 95% patient bootstrap descriptive [ABS-01–03; ABS-05]. | n=10/6/6 is small; breast primary=1 and breast S3=2 excluded from cohort ranges; no external replication; p-values not confirmatory. | H + W: no winner/generalisation claim; always show patient n and section nesting. |
| A07 | Edge AUC/AUPRC estimand and boundary prevalence | Medium | Edge-level evaluable pairs are explicit; same spots/edges for all scores; AUPRC and AUC both reported; prevalence ranges reported (e.g. 0.009–0.254 external calibration) [BASE-01; ABS-05; HER-03]. | No prevalence-matched/precision-recall calibration; boundary definition depends on graph (grid4 vs hex vs Delaunay); no independent boundary ground truth; boundary prevalence varies widely across sections. | W + H; S (out of scope): prevalence-stratified or prevalence-matched evaluation. |
| A08 | Absence of probability calibration | High | Boundary scores are heuristic rankings; boundary_prob is a derived edge measure, not a probability; no reliability/Brier/log-loss analysis exists [WORD-02]. | No calibration data, reliability diagram, Brier/log-loss, calibration slope/intercept, or prevalence-matched calibration. | W (mandatory): avoid "probabilistic/calibrated probability"; H. S (out of scope): calibration analysis. |
| A09 | Tau bias and width interpretation | High | Multiple tau diagnostics: EXP001 mean bias +109 µm; EXP002 pc1 vs oracle bias 219.5 vs 108.5; EXP003 marker bias 53.6; EXP004 per-tau profile bias +39→−69 µm; HER2ST apparent median 139.2 µm at 200 µm spacing [TAU-01–05]. | No independent width ground truth; estimators biased/spacing-dependent; no cross-cancer width test. | H + W: report tau as apparent biased estimator; kill conserved-width claim [TAU-06; TAU-07]. S (out of scope): validated width calibration. |
| A10 | Simulation realism and unreproduced P failure mode | High | EXP009 multi-regime decomposition; EXP014 360-dataset factorial; EXP015 240-dataset mismatch gate failed; no causal mechanism claim [SIM-08; EXP14-01–06; EXP15-01–06]. | Simulation is an aligned stylised construction; P−D was positive in 350/360 EXP014 truth-sign datasets; mismatch gate did not cross zero; no unique mechanism; no real-tissue pEMT/immuno validation. | H + W: the simulation did not reproduce P failure; do not claim validation or falsification [EXP15-04; EXP15-06]. S (out of scope): new pre-registered mechanistic experiment. |
| A11 | No wet-lab, clinical-outcome or prospective validation | High | No such claims in ledger; all analyses are public pathology-label and in-silico only [WORD-05; WORD-06]. | No prospective cohort, functional experiment, survival/response endpoint, immune/stroma measurement or clinical utility. | H + W: remove clinical, immune-permeability and translational claims. |
| A12 | Code, data, licence and reproducibility availability | Medium | Configs, protocols, scripts, hashes and OUTPUT_MANIFEST; data accessions and most licences in registry; raw data not redistributed [EXP008–EXP015 reports]. | Workspace is not a git repo; no public code archive/DOI; no code LICENSE file; requirements.txt unpinned; OSCC Figshare data licence UNVERIFIED; no public processed-data deposit. | W + H; S (lead approval): repository/Docker/versioned release and licence audit. |

## Detailed notes

### A01 — no benchmark against published spatial-domain methods
The manuscript cannot use "state of the art", "outperforms", or "benchmarked against" language [WORD-07]. The only comparison set is internal: marker score, marker gradient, smoothed gradient, GMM2 contrast, KMeans4 disagreement, pure edge domain disagreement, m_field gradient and anisotropic/isotropic MarginMRF [BASE-01, BASE-02]. In fact pure edge domain disagreement was descriptively +0.0060 higher than anisotropic on HER2ST (4/8 sections positive) and gradient baselines beat all D/A/P/C in CRC primary/S1/S3 [BASE-02, BASE-03]. A benchmark is a major missing experiment, not a writing fix.

### A02 — model wording
The old manuscript outline claimed a "probabilistic tumor margin field ... conserved boundary width and immune permeability across cancers" and README describes "Anisotropic HMRF-GNN for probabilistic tumour margin field inference". These are superseded and unsupported. The implementation in src/marginmrf/01_marginmrf_mean_field_model.py is a fixed encoder (per-gene z-score; top-6 SVD; two k=6 neighbour mean passes), KMeans4 initialization, then 40 fixed mean-field HMRF iterations; there is no trainable parameter, loss or optimizer [WORD-01]. All manuscript language must say fixed-encoder, KMeans-initialized mean-field MRF prototype.

### A03 — K=4 and fixed hyperparameters
The settings n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6, n_iter=40, knn_k=6 are documented in configs and were not tuned after outcomes. However the audit found no systematic K or graph-choice sensitivity evidence. EXP005 varies marker panel and noise, not K; EXP008 varies q/source/aggregation/score construction. Do not call the model "validated" or "optimised". Text must say "fixed at 4 domains"; a sensitivity analysis is a supplementary candidate for lead approval only.

### A04 — marker panel dependence and cancer biology
EXP005's 8 prespecified conditions show an anisotropic advantage persisted in all conditions (paired AUC Δ +.0092 to +.0197; AUC 0.8770–0.9356) and mean tau profiles stayed monotonic [PANEL-01], but these are simulations with a fixed 8+8 panel. HER2ST 12-gene panel and external epithelial-primary 12-gene panel differ; switching panels changed mean HER2ST AUC by ≤~0.01 on average [PANEL-03], but this is not an independent panel validation, ERBB2-only was never run [PANEL-04], and cancer-specific biology was not tested. State panel dependence as a limitation; do not make ERBB2-specific claims.

### A05 — heterogeneous labels
The external analyses used 4 label sets: primary (pure invasive tumour positive, mixed excluded), S1 (restricted negative), S2 (tumour-containing mixed categories positive for CRC/breast; OSCC unchanged), S3 (DCIS positive for breast; otherwise primary). Label sets are not interchangeable; OSCC S2/S3 and CRC S3 alias primary; breast S2 is a different estimand from primary. CRC S1 is the explicit exception where C is highest among D/A/P/C [CBEST-02, ABS-06]. Mixed-label exclusion also created AUC ceiling in EXP014 band variants (206/360 and 357/360 datasets with any D/A/P/C AUC=1) [EXP14-04]. Report each label set separately; no pooled "cross-cancer universal ranking".

### A06 — small patient numbers and pseudo-replication
Cohort evidence is from 10 OSCC, 6 CRC and 6 breast S2 patients (12 OSCC/CRC and 6 breast sections). Patient means, not pooled sections, are the inference unit; 95% patient bootstrap CIs are descriptive only. Breast primary is n=1, breast S3 n=2 and must not be called cohort-level evidence; OSCC/CRC S2/S3 aliases are not independent evidence. No external cohort replicates these findings. Do not mention "pan-cancer generalisation" [WORD-03].

### A07 — edge AUC/AUPRC and boundary prevalence
The primary unit is an edge (pair of adjacent spots), not a spot. Simulation/HER2ST evaluation use 4-neighbour grid edges; external evaluation uses Visium hex adjacency; EXP014/EXP015 use Delaunay truth-sign edges. Boundary prevalence is low and variable (range 0.009–0.254 in 116 external calibration cells), and AUPRC is reported alongside AUC. Boundary geometry/estimand choice strongly changes AUC (EXP008 node band vs adjacency; [SIM-07]). Do not combine these estimands or claim a single calibration-independent ranking.

### A08 — probability calibration
No reliability diagram, Brier score, log-loss, calibration intercept/slope or prevalence-matched calibration was computed. boundary_prob is derived from mean edge_margin, and D/A/P/C are ranking scores [WORD-02]. Remove every use of "probabilistic", "probability", or "calibrated" for the boundary score in the manuscript. Calibration is a supplementary-analysis candidate for lead approval, not a result.

### A09 — tau bias and width
EXP001 mean tau bias +109 µm (anisotropic, n=35 finite; one insufficient-band NaN); EXP002 pc1 bias 219.5 vs oracle 108.5 µm; EXP003 marker bias 53.6 (corrected 41.6); EXP004 profile_mfield per-tau bias +39.1/+16.4/−11.7/−69.1 µm; HER2ST apparent median 139.2 µm at 200 µm spacing (range 6.5–230.5) [TAU-01–05]. No independent width standard exists. Do not claim conserved width, calibrated width, or "boundary width tau". Report tau only as an apparent estimator with known bias [TAU-06, TAU-07; WORD-04].

### A10 — simulation realism and unreproduced P failure
The aligned expansion in EXP014 produced truth-sign P−D +.231 and positive P−D in 350/360 datasets [EXP14-01]. The EXP015 mismatch manipulation lowered P−D from .196 to .168 monotonically but never crossed zero (0/24 cells, 0/240 datasets), and D stayed stable while A rose; gate failed [EXP15-01–03]. There is no claim that the OSCC pEMT mechanism is proven; the simulation did not reproduce P failure [EXP15-06]. The EXP009 13-regime analysis is multifactorial [TRANSPORT-01–04]. Do not say the mechanism is confirmed or falsified; state precisely "simulation did not reproduce P's failure mode".

### A11 — no wet-lab/clinical/prospective validation
All evidence comes from in-silico simulation and public pathology-labelled spatial transcriptomics. No immune phenotype, permeability measurement, clinical outcome, survival, response or prospective cohort was analysed. Kill all clinical/translational/immune-permeability claims [WORD-05, WORD-06]. This is a hard limitation to state.

### A12 — code, data, licence and reproducibility availability
Strengths: protocols with hashes; configs; scripts; outputs; append-only SHA-256 manifest; dataset registry with accessions/licences. Gaps: not a git repository, no public archive DOI, no code LICENSE file, requirements.txt unpinned, no container/lock, OSCC Figshare data licence UNVERIFIED, raw data cannot be redistributed. The manuscript must say code is available from the authors/local workspace and that a public release is required; do not claim a DOI-backed code repository that does not exist. A public reproducible release and licence audit are supplementary/repository work for lead approval.

## Attack-to-claim anchors
- A01: [WORD-07; BASE-01–04]
- A02: [WORD-01]
- A03: [SIM-04; QINIT-04; PANEL-01; PANEL-02]
- A04: [PANEL-01–04; BASE-01–04]
- A05: [ABS-05; ABS-06; CBEST-02; EXP14-04]
- A06: [ABS-01–03; ABS-07; HER-01; MOD-01]
- A07: [SIM-07; HER-01; HER-03; ABS-05]
- A08: [WORD-02]
- A09: [TAU-01–07; WORD-04]
- A10: [SIM-05; SIM-08; SIM-09; EXP14-01–06; EXP15-01–06]
- A11: [WORD-05; WORD-06]
- A12: [methods_provenance_checklist_v01.csv; TASK016 report]
