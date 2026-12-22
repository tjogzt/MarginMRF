# EXP007 — HER2ST baselines and failure decomposition

- Status: COMPLETE
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK007_exp007_her2st_baselines.md
- Communication: manual relay via the research lead; the cancelled bridge was not used for intake or reporting.
- Model used: DeepSeek Flash (deepseek-flash); no V4 Pro debugging session.
- Permission preset recorded: danger-full-access (user said "权限不变"; approvals disabled in this session).
- DSH version: 0.2.1-rc.5
- Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scikit-learn 1.6.1; scipy 1.13.1; matplotlib 3.9.3
- Seed: 0 (TASK007 random seed; same seed for all random components).
- Git: this workspace is not a git repository; no commit or push was made.

## 1. Answer to the task question

Simple marker-score gradient and neighbour-contrast baselines did not match anisotropic MarginMRF: mean primary boundary AUC was 0.5370 for marker gradient, 0.5308 for neighbour contrast, 0.5602 after two-round smoothing, 0.5865 for the GMM2 contrast, and 0.5927 for KMeans4 domain disagreement, versus 0.6084 for anisotropic MarginMRF (all mean paired differences negative).

The pure edge domain-disagreement ablation (same anisotropic q; 1 - sum(q_i q_j); no m_field contrast multiplier) had mean primary boundary AUC 0.6144 (+0.0060 vs anisotropic; median +0.0004; 4/8 sections positive; mean AUPRC +0.0197). This is a tie/slight descriptive advantage, not a benchmark win. The m_field gradient-only ablation was 0.5473, below anisotropic.

Interpretation: the domain-assignment component carries essentially all of the aniso boundary AUC; adding the m_field contrast/anisotropic gate does not add average boundary-AUC performance. The weak overall performance is therefore not solved by marker-score gradients, smoothing, GMM thresholding, or KMeans hard domains. This points to a boundary-score/model-construction problem (and possibly data resolution/label geometry) rather than a marker-score magnitude problem.

## 2. Frozen definitions and inputs (unchanged from TASK006)

- Coordinates in microns; HER2ST spacing 200 um; tau is apparent width at this spacing, not calibrated physical width.
- Primary label = invasive cancer positive; all other labels negative (undetermined negative). Sensitivity label = invasive cancer + cancer in situ.
- Boundary truth = 4-neighbour array-grid adjacency among labelled evaluation spots only; no unlabelled neighbours; no kNN fallback.
- Frozen 12-gene tumour/stromal marker panel; all 12 present; top 2000 HVGs + 12 panel genes; library-size 10k normalisation + log1p.
- Settings: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6, seed 0; anisotropic vs isotropic only.
- Evaluation: 8 annotated sections; n=3481 evaluation spots; primary positive 1758; primary boundary_true 759; sensitivity positive 1896; sensitivity boundary_true 878. All 9 methods were evaluated on exactly the same spots and boundary-truth arrays.
- Inputs: experiments/EXP006_her2st_pilot/RUN_REPORT.md; results/metrics/EXP006_her2st_pilot_metrics.csv; configs/EXP006_config_v01.json; scripts/17_run_her2st_pilot.py; src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py. No downloads and no package installs were done.

## 3. Methods actually computed (no pathologist labels used for fitting)

1. marker_gradient: norm of the least-squares local linear gradient of marker_score on the same k=6 graph (estimate_gradient).
2. marker_neighbour_contrast: mean over k=6 neighbours of abs(score_i - score_j).
3. marker_smoothed_gradient: two rounds of score = 0.5*score + 0.5*mean(k=6 neighbour score) applied to the 1D marker_score, then gradient magnitude. (The two-round smoothing rule is the existing one; the helper neighbour_mean is 2D-only, so the identical 1D mean was computed directly.)
4. gmm2_boundary_contrast: two-component full-covariance Gaussian mixture on marker_score (n_init=10, random_state=0); tumour-like component = component with higher mean; node tumour posterior p; boundary score = mean over k=6 neighbours of p_i*(1-p_j)+(1-p_i)*p_j.
5. kmeans4_domain_disagreement: KMeans n_clusters=4, n_init=10, random_state=0 on the existing encoder embedding H (marginmrf.scores.encoder_embedding); node score = mean over k=6 neighbours of indicator(cluster_i != cluster_j).
6. isotropic_marginmrf: existing EXP006 isotropic boundary_prob.
7. anisotropic_marginmrf: existing EXP006 anisotropic boundary_prob.
8. aniso_edge_domain_disagreement: mean over k=6 neighbours of 1 - sum_k(q_ik*q_jk) using anisotropic q; no m_field contrast multiplier.
9. aniso_mfield_gradient: norm of estimate_gradient(m_field) from the anisotropic fit only.

Tumour score used where available: marker_score for methods 1-3; GMM tumour posterior for method 4; m_field for methods 6-9. KMeans4 has no tumour score (NaN). Full operational details are in configs/EXP007_config_v01.json. No label, boundary truth, marker, or hyperparameter was changed.

## 4. Commands, reproduction gate, validation

    python3 scripts/18_run_her2st_nine_baselines.py --dry-run
    python3 scripts/18_run_her2st_nine_baselines.py > experiments/EXP007_her2st_baselines/EXP007_run_stdout_v01.txt 2> experiments/EXP007_her2st_baselines/EXP007_run_stderr_v01.txt
    python3 -m pytest -q > experiments/EXP007_her2st_baselines/EXP007_pytest_stdout_v01.txt 2> experiments/EXP007_her2st_baselines/EXP007_pytest_stderr_v01.txt

- EXP006 reproduction gate: anisotropic mean boundary AUC 0.608385695660625 (EXP006 0.608385695660625) and isotropic 0.59944871206425 (EXP006 0.59944871206425); maximum absolute per-section difference across the 8 annotated sections = 0.0 for both models. All 16 AUCs reproduced exactly.
- Validation: 72 metric rows = 9 methods x 8 sections; identical n_eval_spots and boundary truth across methods; finite primary/sensitivity boundary AUC and AUPRC; 19 tests passed (1.17 s), 0 skipped/failed.
- Runtime: 6.261 s for the full run; exit code 0.
- Warnings: 230 stderr lines, all known RuntimeWarnings from sklearn matmul/Accelerate (24 each of divide-by-zero/overflow/invalid in extmath.py and 14 each in 01_marginmrf_mean_field_model.py), plus 1 "Mean of empty slice" from the KMeans method's undefined tumour mean; all primary boundary metrics are finite. No traceback, no failed assertion.
- No EXP001-EXP006 outputs were modified. OUTPUT_MANIFEST.csv was appended from 46 rows to 54 rows (8 EXP007 rows); the first 46 rows are byte-identical.

## 5. Results (descriptive n=8; no p values or bootstrap)

Difference = method minus anisotropic, so positive means the baseline is higher. Mean = unweighted mean over the 8 annotated sections. AUPRC = sklearn average_precision_score (average precision). Fraction > aniso is the fraction of sections with a positive paired difference. The anisotropic row is the comparator itself; its 0.000 values are placeholders, not evidence.

| # | method | mean AUC | mean AUPRC | mean sens AUC | mean sens AUPRC | mean diff | median diff | frac > aniso |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | marker_gradient | 0.5370 | 0.2417 | 0.5563 | 0.2856 | -0.0714 | -0.0457 | 0.000 |
| 2 | marker_neighbour_contrast | 0.5308 | 0.2285 | 0.5370 | 0.2617 | -0.0776 | -0.0575 | 0.000 |
| 3 | marker_smoothed_gradient | 0.5602 | 0.2662 | 0.6059 | 0.3425 | -0.0482 | -0.0348 | 0.125 |
| 4 | gmm2_boundary_contrast | 0.5865 | 0.2522 | 0.5764 | 0.2801 | -0.0219 | -0.0198 | 0.250 |
| 5 | kmeans4_domain_disagreement | 0.5927 | 0.2817 | 0.6117 | 0.3249 | -0.0157 | -0.0164 | 0.250 |
| 6 | isotropic_marginmrf | 0.5994 | 0.2890 | 0.6093 | 0.3358 | -0.0089 | +0.0079 | 0.625 |
| 7 | anisotropic_marginmrf | 0.6084 | 0.2835 | 0.6214 | 0.3324 | +0.0000 | +0.0000 | 0.000 |
| 8 | aniso_edge_domain_disagreement | 0.6144 | 0.3032 | 0.6278 | 0.3586 | +0.0060 | +0.0004 | 0.500 |
| 9 | aniso_mfield_gradient | 0.5473 | 0.2493 | 0.5676 | 0.2970 | -0.0611 | -0.0395 | 0.000 |

Key observations:
- No simple marker-gradient or neighbour-contrast baseline matched anisotropic MarginMRF. GMM2 and KMeans4 were also below anisotropic; smoothing marker_score helped relative to raw gradient (0.5602) but remained below.
- Only pure edge domain disagreement was positive on average vs anisotropic: +0.0060 AUC, median +0.0004, 4/8 positive; mean AUPRC 0.3032 vs 0.2835; sensitivity boundary AUC 0.6278 vs 0.6214. This is a tied/slightly higher descriptive result, not a claim of superiority.
- Replacing the full anisotropic boundary_prob with m_field gradient only gave 0.5473, below anisotropic (mean difference -0.0611). The m_field contrast multiplier is not what carries boundary performance; edge domain disagreement does.
- Isotropic vs anisotropic is the TASK006 pattern: mean aniso is higher by 0.0089, but isotropic is higher in 5/8 sections (median method-aniso +0.0079), driven by H1; this is not a robust anisotropic advantage.
- Mean tumour AUC (primary) where a tumour score exists: anisotropic/isotropic m_field 0.6727/0.6722; marker_score 0.6479; GMM posterior 0.6421; KMeans4 undefined.

### Per-section context and boundary prevalence beside AUPRC

| section | n_eval | boundary_true | prev | invasive prev | in-situ frac | undetermined frac | marker tumour AUC | aniso AUC | aniso AUPRC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | 346 | 49 | 0.142 | 0.815 | 0.061 | 0.014 | 0.604 | 0.7127 | 0.2804 |
| B1 | 295 | 31 | 0.105 | 0.214 | 0.000 | 0.088 | 0.609 | 0.7656 | 0.2806 |
| C1 | 176 | 41 | 0.233 | 0.722 | 0.000 | 0.051 | 0.712 | 0.6556 | 0.3549 |
| D1 | 306 | 68 | 0.222 | 0.454 | 0.000 | 0.167 | 0.721 | 0.5782 | 0.2601 |
| E1 | 587 | 195 | 0.332 | 0.579 | 0.000 | 0.090 | 0.744 | 0.5959 | 0.4175 |
| F1 | 691 | 175 | 0.253 | 0.835 | 0.000 | 0.046 | 0.642 | 0.5358 | 0.2778 |
| G2 | 467 | 148 | 0.317 | 0.300 | 0.043 | 0.139 | 0.532 | 0.5202 | 0.3143 |
| H1 | 613 | 52 | 0.085 | 0.147 | 0.158 | 0.135 | 0.620 | 0.5030 | 0.0827 |

Total: 3481 evaluation spots, 1758 primary positives, 759 primary boundary-true spots (21.8% pooled boundary prevalence), 1896 sensitivity positives, 878 sensitivity boundary-true spots (25.2%).

### Failure decomposition: H1, G2, F1, B1

Complete 9-method failure matrix and diagnosis: experiments/EXP007_her2st_baselines/EXP007_failure_decomposition_v01.csv.

| section | n | boundary prev | aniso AUC | iso AUC | edge AUC | KMeans4 AUC | marker gradient | m_field gradient | component failure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| H1 | 613 | 0.085 | 0.503 | 0.406 | 0.502 | 0.445 | 0.488 | 0.503 | Primary boundary near chance for every method; sparse primary boundary (52/613), high in-situ (0.158) and undetermined (0.135). Smoothing/domain/gradient do not rescue. Failure is label geometry/sparse primary-boundary signal; sensitivity boundary AUC rises to 0.597 for aniso when in-situ boundary is included. |
| G2 | 467 | 0.317 | 0.520 | 0.532 | 0.530 | 0.580 | 0.483 | 0.471 | Domain-disagreement signal is present (KMeans4 0.580; edge 0.530), while m_field gradient and GMM fail; the anisotropic boundary_prob underuses domain disagreement. Failure is boundary-probability construction, not lack of domain information. |
| F1 | 691 | 0.253 | 0.536 | 0.478 | 0.538 | 0.526 | 0.457 | 0.466 | High invasive prevalence (0.835), no in-situ; all methods near chance. No smoothing/domain/gradient component rescues; shared boundary-signal weakness rather than aniso-specific defect. |
| B1 | 295 | 0.105 | 0.766 | 0.823 | 0.789 | 0.767 | 0.616 | 0.640 | Aniso is below isotropic and edge domain disagreement; the anisotropic gate/m_field contrast reduces boundary AUC here. Failure is the anisotropic contrast weighting, not absent domain signal (marker-smoothed 0.758, KMeans4 0.767). |

### Spearman correlations of section-level boundary AUC with section composition

Descriptive Spearman rho only, n=8 sections, no p values and no multiple-testing inference. Full table for AUC and AUPRC, all methods: results/metrics/EXP007_her2st_auc_correlations_v01.csv.

| method | invasive | boundary prev | in-situ | undetermined | marker tumour AUC |
|---|---:|---:|---:|---:|---:|
| marker_gradient | -0.05 | -0.14 | -0.35 | -0.21 | +0.29 |
| marker_neighbour_contrast | +0.14 | -0.31 | -0.19 | -0.62 | +0.12 |
| marker_smoothed_gradient | -0.10 | +0.02 | -0.65 | +0.14 | +0.33 |
| gmm2_boundary_contrast | +0.45 | -0.24 | -0.25 | -0.48 | +0.21 |
| kmeans4_domain_disagreement | +0.05 | -0.17 | -0.16 | -0.31 | -0.40 |
| isotropic_marginmrf | +0.12 | -0.21 | -0.33 | -0.33 | -0.10 |
| anisotropic_marginmrf | +0.26 | -0.14 | -0.41 | -0.52 | +0.02 |
| aniso_edge_domain_disagreement | +0.26 | -0.14 | -0.41 | -0.52 | +0.02 |
| aniso_mfield_gradient | -0.21 | -0.19 | -0.46 | -0.02 | +0.33 |

For the anisotropic primary boundary AUC, rho was +0.26 with invasive prevalence, -0.14 with boundary prevalence, -0.41 with in-situ fraction, -0.52 with undetermined fraction, and +0.02 with marker-score tumour AUC. These are descriptive associations only (n=8).

## 6. Deviations, limitations, blockers

- Deviations from the frozen TASK006 definitions: none. Operational choices for unspecified baseline details (GMM covariance/n_init, KMeans hard labels, posterior-disagreement formula, method-specific tumour scores, use of 8 annotated sections only) are documented above and in configs/EXP007_config_v01.json.
- The GMM boundary contrast uses the posterior disagreement p_i(1-p_j)+(1-p_i)p_j, not abs(p_i-p_j); the KMeans4 baseline uses hard cluster labels, whereas method 8 uses the anisotropic soft q. This is intentional: method 8 is the specified ablation.
- Limitations: n=8 annotated sections; 200 um array spacing; descriptive only; no p values, bootstrap, external validation, or benchmark claim. Marker-gradient baselines share the same 12-gene panel as the prior pilot; they are not independent marker panels. AUC differences of this size are not evidence of a robust advantage.
- Warnings are the known sklearn/Accelerate matmul RuntimeWarnings also seen in EXP006 (230 stderr lines); no invalid primary boundary metric and no failed validation. The single Mean of empty slice warning comes from computing a mean tumour AUC for KMeans4, which has no tumour score by design.
- Unresolved blockers: none.

## 7. Suggested next step

Because the pure edge domain-disagreement ablation matches/slightly exceeds anisotropic MarginMRF while the m_field gradient-only ablation does not, the next step is a boundary-score model redesign, not another hyperparameter or marker search: test a simpler domain-disagreement boundary score (without the anisotropic gate/m_field contrast), and check whether the apparent H1/G2/F1 defects are boundary-label geometry. In parallel, evaluate whether higher-resolution spatial data provide denser, less ambiguous boundary labels before making any benchmark claim. This is a recommendation only; do not change TASK006 definitions or claim a win from n=8.

## 8. Artifacts and SHA256

All hashes are SHA-256 of the file contents after the final EXP007 run; RUN_REPORT.md itself is the report (not included in its own table). Output manifest was updated after the EXP007 outputs were final; RUN_REPORT is not listed in the manifest, following the EXP006 precedent.

| path | sha256 | role |
|---|---|---|
| configs/EXP007_config_v01.json | de359cc2bb6662a31e94fa53e649accb2173a25f539b527fd55cb581f4d03425 | frozen EXP006 definitions + EXP007 analysis config |
| scripts/18_run_her2st_nine_baselines.py | 63d870303608b0b0ed34b5bf2853604d9eebb9451aca2e4748872b5b6fdaaaf1 | EXP007 baseline/failure script |
| results/metrics/EXP007_her2st_baselines_metrics.csv | ffb17d8dfca2c4f840b1d56c417f48390118f4bb54baeafa029e252ac75065fe | per-section x method metrics (72 rows) |
| results/metrics/EXP007_her2st_baselines_summary.csv | 75b59ede160e6e3e9e38b93f8d4d978d6c8bc88e44bbc2482eaf3cc85c9ff7b7 | method summary and paired contrasts |
| results/metrics/EXP007_her2st_section_covariates_v01.csv | 7c6f5de515bb751d0cc5322d0dd473d1d7786e6b98c26cf3eaeb5ed24a6f403f | section composition covariates |
| results/metrics/EXP007_her2st_auc_correlations_v01.csv | 5daebfd87914a46487d0379c212c7967bbe4fc0085a41ff9cc7a9fa688a6ec83 | descriptive Spearman correlations |
| experiments/EXP007_her2st_baselines/EXP007_failure_decomposition_v01.csv | dbe2263d22dca3101d880d7b9e9ab27206a27bcd780e86d1e76e6981573e5e63 | failure matrix + diagnoses |
| results/figures/main/FigEXP007_her2st_baselines_v01.pdf | f79ce881bd628df79cb775ae28d3d75a171676be86df41d1e0dc833d17b7ab7f | 4-panel figure (vector) |
| results/figures/main/FigEXP007_her2st_baselines_v01.png | a789501be7bfc2c3a7909ef3f4d49976ad89bfa12a9f4ce2b2709edeb05b9fce | 4-panel figure (300 dpi) |
| results/figures/source_data/FigEXP007_her2st_baselines_v01_source_data.csv | fc32573676a84d696e9fa4beec714c8f871a99b746644f04155a18c5c609372c | figure source data (all panels) |
| experiments/EXP007_her2st_baselines/EXP007_run_stdout_v01.txt | e34d566e2436a9b7791c25b51b3e3ca397a7a458721a5b7738a196903cb25ad2 | full-run stdout |
| experiments/EXP007_her2st_baselines/EXP007_run_stderr_v01.txt | 502f1c0f411c3d6f2a236c2714dece672edcd67aa3b657fbb10ca43670efbaeb | full-run stderr warnings |
| experiments/EXP007_her2st_baselines/EXP007_pytest_stdout_v01.txt | 2ef5291a339c001d250d6886123bd8cb7aa282b190e1cbd9a1d7a434872d5034 | full pytest output |
| experiments/EXP007_her2st_baselines/EXP007_pytest_stderr_v01.txt | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 | pytest stderr (empty) |
| results/OUTPUT_MANIFEST.csv | 1081dad126f15a4285cd28e43873ec3a74942b3b32bedc05bb74b33353630184 | manifest with 8 appended EXP007 rows; prior 46 rows unchanged |
| configs/EXP006_config_v01.json | 5745f49d3e4746b789a15863f0da273a4e41c1cb22d3ebb44476084cce12d422 | input, unchanged |
| scripts/17_run_her2st_pilot.py | 968b5ea8f652cd5ec5f6e3c8416782a976beea77fa527c0f679a1769e4810f83 | input, unchanged |
| experiments/EXP006_her2st_pilot/RUN_REPORT.md | 0c865cfa6bb477dfc893ef8e1edae33f1cc973cf4fb0ed1f72f903dfd538446b | input, unchanged |
| results/metrics/EXP006_her2st_pilot_metrics.csv | e12f26346ee20a2ab8170b3a10f3d7d3ac1f8f52316b1a28153f915609e7ecb8 | reproduction reference, unchanged |

## 9. Acceptance checklist

- [x] TASK006 anisotropic and isotropic boundary AUCs reproduced exactly (max abs diff 0.0).
- [x] All methods use identical evaluation spots and boundary truth.
- [x] No method uses pathologist labels for fitting; labels used for evaluation only.
- [x] Negative and null baseline results reported plainly; no benchmark win claimed.
- [x] 19 tests passed; manifest hashes verify; prior manifest rows byte-identical.
- [x] Report includes artifact paths, SHA256, commands, seeds, key metrics, blockers, and suggested next step; model, permission preset and DSH version recorded.
- [x] No downloads, no package installs, no marker substitution, no hyperparameter tuning, no label/boundary redefinition, no EXP001-006 overwrites.
