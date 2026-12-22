# TASK009 — EXP009 simulation transportability and construct-validity decomposition

Status: APPROVED for planning. Per AGENTS.md, state a short plan and wait for research-lead confirmation before executing. The plan must include the exact regime parameter table described below.
Communication mode: manual relay by the research lead. Do not use the archived bridge.
Permission: follow AGENTS.md; record the actual preset. If danger-full-access remains active under the research lead's standing waiver, state that explicitly in the plan and report.

## Why this task exists
EXP008 found a sign reversal that blocks boundary-score redesign:
- Simulation edge level, q_aniso: D-C = -0.1320 over 120 datasets, 0% positive; P-D = +0.2646, 100% positive.
- HER2ST descriptive n=8: D-C = +0.0215 primary edge AUC, 7/8 positive; P-D = -0.0467.
- A_affinity_expected was intermediate: below C in simulation by 0.0471 edge AUC, above C descriptively on HER2ST edge/node AUC.
- Advancement gate: 0/60 candidates passed. Correct wording: 25 candidates improved simulation edge AUC by at least 0.01 and 20 also passed the tau gate, but those simulation-advancing candidates failed HER2ST edge consistency; D/A candidates could pass HER2ST consistency while failing simulation improvement. No candidate passed all gates.

The immediate question is therefore not which score wins. It is whether the EXP001-protocol simulator is transportable enough to select a boundary score at all. Known mismatches include:
- Simulation score quality is near-oracle: EXP003 oracle score correlation with m_true 0.9761 and marker score correlation 0.9846. HER2ST marker-score tumour AUC is 0.6479 and m_field tumour AUC is 0.6727.
- Simulation spacing is 100 um; HER2ST spacing is 200 um and tau is apparent width at that spacing.
- Current simulator latent domains are constructed from deep tumour, a margin band, and left/right stroma. Domain transitions therefore occur at margin-band edges and at x=0, not only at the tumour boundary.
- Simulation labels are exact signed-distance sign. HER2ST labels are pathologist regions on mixed spots, with in-situ/invasive distinctions and region geometry.
- Simulation expression is generated from clean latent margin/domain programs with strong loadings. Real expression has overlapping programmes, count noise, library variation, and imperfect marker specificity.

TASK009 identifies which of these assumptions are sufficient to attenuate or reverse D-C and P-D. It must not select or advance a redesign candidate.

## Objective
Decompose the simulation-to-HER2ST sign reversal by controlled departures from the EXP008 simulation regime toward realistic score quality, spacing, domain alignment, expression noise, and annotation geometry, while holding MarginMRF model settings and D/A/P/C definitions frozen.

## Frozen model and score definitions
- MarginMRF settings unchanged: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6.
- Edge scores D, A, P, C exactly as TASK008. No new score variants, thresholds, exponents, or weights.
- Primary q source: q_aniso. Secondary: q_iso. q_init may be retained as a diagnostic but is not a redesign candidate.
- Primary evaluation: edge-level AUC on unordered grid4 edges. Secondary: edge AUPRC and node adjacency AUC with mean_k6 and max_k6 only.
- Coordinates in microns; signed distance negative inside tumour, positive outside; margin width = tau.
- No HER2ST refitting for selection in this task. HER2ST values from EXP007/EXP008 are reference calibration summaries only.
- No downloads, package installs, marker substitution, hyperparameter tuning, or overwriting EXP001 to EXP008 outputs.

## Required plan before execution
Before running EXP009, present a short plan containing an exact regime parameter table. The table must specify, for every regime, the values or transformation rules for:
1. score input source and quality manipulation;
2. spacing and extent;
3. domain-program alignment mode and amplitude;
4. expression noise/count-sampling model and parameters;
5. annotation-label transformation and parameters;
6. geometries, tau values, seeds, and number of fits;
7. calibration diagnostics to be reported.

Wait for research-lead confirmation of that parameter table. Parameters must be chosen from mechanism and plausible ranges before seeing EXP009 ordering results. Do not adjust parameters to make D, A, P, or C win.

## Regime design
Use paired geometries, tau values, and seeds across regimes wherever the manipulation permits. Minimum design: 3 geometries x tau 75 and 150 um x seeds 0 to 9 for departure regimes, with tau 25 and 300 retained for baseline and combined realistic regime if compute permits. The plan may propose the full 3 x 4 x 10 design for all regimes if runtime is acceptable.

Required regime families:
1. `baseline_oracle_100`: EXP008 simulation protocol as closely as possible; oracle malignant_score input, spacing 100 um, exact sign labels. This anchors D-C and P-D.
2. `marker_input`: expression-derived marker score from a predeclared panel, not oracle malignant_score and not a panel selected using the realised true loadings for that dataset. If fixed-loadings simulation is used, state exactly how panel indices are predeclared.
3. `score_quality_gradient`: at least three pre-specified marker-score quality levels spanning strong to HER2ST-like weak score performance. Quality may be manipulated by marker specificity, programme overlap, expression noise, or score contamination, but the mechanism must be explicit. Report achieved score correlation with m_true and score tumour-state AUC for every level; do not hide the achieved calibration.
4. `spacing_200`: same physical geometry and tau definitions at 200 um spacing. State extent and spot count. Do not rescale tau to make the problem easier.
5. `domain_alignment`: at least three modes: current margin-band/left-right aligned domains; tumour/stroma-region-aligned domains; independent spatial domains crossing the margin. Keep total domain-programme amplitude comparable across modes and report the amplitude rule.
6. `expression_realism`: count sampling or equivalent noise with library-size variation and overlapping programme loadings. State distribution, dispersion/depth parameters, normalisation, and marker-panel specificity.
7. `annotation_geometry`: pathologist-like evaluation labels generated from true geometry by at least two pre-specified mechanisms, such as smooth boundary displacement and majority/region smoothing or minimum-region handling. Fitting must not use transformed labels. Report label prevalence, boundary-edge prevalence, and agreement with exact sign labels.
8. `combined_realistic`: marker input at weak-to-moderate quality, spacing 200 um, independent or region-aligned domains as pre-specified, expression realism, and annotation geometry together.

One-factor departures should change one family at a time from a clearly stated comparator. If a new simulator module is needed, add it as a separate module or clearly versioned function; do not change legacy `simulate_margin` behaviour. Legacy regression tests must still pass.

## Calibration diagnostics
For every regime and dataset, report or summarise:
- input score correlation with m_true;
- input score tumour-state AUC against exact sign and against evaluation labels where they differ;
- m_field tumour-state AUC;
- affinity range and q entropy summary;
- evaluation-label prevalence and positive boundary-edge prevalence;
- spot count and spacing;
- domain-label alignment diagnostic if domain modes are manipulated.

Reference HER2ST calibration values for interpretation only: marker tumour AUC 0.6479, anisotropic m_field tumour AUC 0.6727, spacing 200 um. Do not tune simulator parameters iteratively to hit these values after seeing score ordering. A broad pre-specified quality gradient that brackets weak performance is preferred to exact matching.

## Primary contrasts and interactions
For q_aniso edge AUC, report by regime:
- D-C, A-C, P-C, A-D, P-D;
- mean, median, fraction positive over paired datasets;
- interaction versus baseline: contrast in regime minus contrast in baseline, paired by geometry/tau/seed where possible;
- stratification by tau and geometry.

Bootstrap intervals over simulated datasets may be reported for overall regime contrasts and interactions with fixed seed 0 and 10000 resamples. No p values. HER2ST remains descriptive reference only; do not bootstrap HER2ST or claim confirmation from n=8.

Interpretation rules fixed in advance:
- A mechanism is considered sufficient to explain the reversal only if it moves D-C from clearly negative toward zero or positive and moves P-D downward, with the interaction direction consistent across most paired datasets.
- Attenuation without sign reversal is still informative and must be reported as attenuation, not reversal.
- If no single mechanism reverses the ordering but the combined realistic regime does, conclude that transportability failure is multifactorial.
- If even the combined realistic regime preserves simulation ordering, conclude that remaining explanations include HER2ST-specific label/resolution/cohort effects or model/domain-definition mismatch, and external labelled data become the priority.
- No boundary-score candidate is advanced from EXP009 alone.

## Regression and validity gates
- Legacy simulator behaviour unchanged; existing tests pass.
- Baseline regime reproduces EXP008 q_aniso edge means approximately under the stated protocol: C 0.8268, D 0.6948, A 0.7796, P 0.9593. If fixed-loadings or another unavoidable protocol change prevents exact reproduction, quantify the difference and do not call it exact.
- Identical evaluation edges across D/A/P/C within each dataset/regime.
- Transformed annotation labels are evaluation-only and never used for fitting, affinity estimation, marker-panel selection, or aggregation.
- All AUC/AUPRC finite or explicitly flagged with reason; no silent dropping.
- Full test suite green; add tests for any new simulator/label transformation, including signed-distance convention, label prevalence sanity, deterministic seeding, and legacy simulator invariance.
- OUTPUT_MANIFEST.csv appended only; prior rows byte-identical; hashes verify.

## Deliverables
- configs/EXP009_config_v01.json
- scripts/20_run_transportability_regimes.py
- experiments/EXP009_simulation_transportability/RUN_REPORT.md
- results/metrics/EXP009_regime_metrics.csv
- results/metrics/EXP009_primary_contrasts.csv
- results/metrics/EXP009_calibration_diagnostics.csv
- results/figures/main/FigEXP009_simulation_transportability_v01.pdf
- results/figures/main/FigEXP009_simulation_transportability_v01.png
- results/figures/source_data/FigEXP009_simulation_transportability_v01_source_data.csv
- Updated results/OUTPUT_MANIFEST.csv with prior rows unchanged.

RUN_REPORT must include Chinese summary, exact regime parameter table, commands, environment, model used, permission preset, DSH version if visible, seeds, artifact paths and SHA256, regression gates, calibration table, primary contrast/interaction table, warnings/blockers, and a mechanism conclusion using the interpretation rules above.

## Forbidden
- Selecting D, A, P, C, q_init, max_k6, or any cell as the redesign winner.
- Tuning simulator parameters after seeing ordering results to force a sign reversal.
- Using HER2ST labels or HER2ST score ordering to choose regime parameters beyond the pre-stated broad calibration references.
- Changing MarginMRF hyperparameters or D/A/P/C formulas.
- Downloads, network access, package installs, deleting prior outputs, or git commit/push without explicit research-lead approval.
