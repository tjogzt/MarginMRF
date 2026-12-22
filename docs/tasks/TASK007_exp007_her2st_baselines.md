# TASK007 — EXP007 HER2ST baselines and failure decomposition

Status: APPROVED, not yet executed.
Communication mode: manual relay by the research lead. The bridge mechanism is cancelled as of 2026-12-20. Do not use `_bridge/INBOX_FROM_META.md`, do not append bridge events, and do not rely on the bridge watcher. If the watcher process (last known PID 77613, `_bridge/watch_bridge.py`) is still running, stop it first and confirm that it has stopped. Report results back through the research lead.

## Objective
Using only the already downloaded HER2ST data and the frozen TASK006 preprocessing, labels, boundary truth, marker panel, and evaluation sections, determine whether weak boundary performance comes from the marker score, spatial smoothing, domain assignment, boundary-probability construction, or label geometry.

No downloads, no package installs, no marker substitution, no hyperparameter tuning, and no redefinition of labels or boundary truth.

## Frozen TASK006 definitions (do not redefine)
- Coordinates are in microns. Signed distance is negative inside tumor and positive outside. Margin width = tau.
- HER2ST array spacing is 200 um. Tau is an apparent width at this spacing, not a calibrated physical margin width.
- Primary label = invasive cancer positive, all other labels negative (undetermined negative). Sensitivity label = invasive cancer + cancer in situ positive.
- Boundary truth = 4-neighbour array-grid adjacency among labelled evaluation spots only; unlabelled neighbours do not contribute; no kNN fallback.
- Pre-registered 12-gene tumour/stromal marker panel; all 12 genes present; no substitution. Top 2000 HVGs + 12 panel genes; library-size 10k normalisation + log1p.
- Model settings: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6, seed 0; anisotropic vs isotropic only.
- Evaluation: n=8 pathologist-annotated sections; descriptive only, no p values or bootstrap; feasibility pilot, not a benchmark claim.
- TASK006 accepted results: primary boundary AUC anisotropic 0.6084 vs isotropic 0.5994; paired mean +0.0089, median -0.0079, 3/8 positive. This does not support a robust anisotropic advantage on HER2ST.

## Inputs
- experiments/EXP006_her2st_pilot/RUN_REPORT.md
- results/metrics/EXP006_her2st_pilot_metrics.csv
- configs/EXP006_config_v01.json
- scripts/17_run_her2st_pilot.py
- src/marginmrf/01_marginmrf_mean_field_model.py
- src/marginmrf/02_boundary_score_constructions.py

## Methods required
1. Marker-score gradient magnitude.
2. Neighbour contrast of marker_score on the same k=6 graph.
3. Spatially smoothed marker_score gradient magnitude using the existing two-round neighbour smoothing.
4. Two-component Gaussian mixture posterior on marker_score, converted to neighbour boundary contrast.
5. KMeans n_domains=4 on the existing encoder embedding, converted to neighbour domain-disagreement probability.
6. Existing isotropic MarginMRF boundary_prob.
7. Existing anisotropic MarginMRF boundary_prob.
8. Ablation: anisotropic model with boundary_prob replaced by pure edge domain disagreement 1 - sum(q_i q_j), without the m_field contrast multiplier.
9. Ablation: anisotropic model with boundary_prob replaced by m_field gradient magnitude only.

## Evaluation required
- Primary and sensitivity labels exactly as TASK006.
- Per-section boundary AUC and boundary AUPRC for the 8 annotated sections.
- Per-section tumour AUC where a tumour score exists.
- Paired differences versus anisotropic MarginMRF: mean, median, fraction positive; descriptive only, no p values.
- Boundary prevalence per section beside AUPRC.
- Failure table for H1, G2, F1 and B1 explaining which component fails.
- Correlation of section-level boundary AUC with invasive prevalence, boundary prevalence, in-situ fraction, undetermined fraction, and marker-score tumour AUC; descriptive Spearman only.

## Deliverables
- experiments/EXP007_her2st_baselines/RUN_REPORT.md
- results/metrics/EXP007_her2st_baselines_metrics.csv
- results/metrics/EXP007_her2st_baselines_summary.csv
- results/figures/main/FigEXP007_her2st_baselines_v01.pdf
- results/figures/main/FigEXP007_her2st_baselines_v01.png
- results/figures/source_data/FigEXP007_her2st_baselines_v01_source_data.csv
- Updated results/OUTPUT_MANIFEST.csv with prior rows unchanged.

## Acceptance criteria
- TASK006 anisotropic and isotropic boundary AUCs reproduce exactly within rounding.
- All methods use identical evaluation spots and boundary truth.
- No method uses pathologist labels for fitting; labels are evaluation only.
- Negative or null baseline results reported plainly.
- Full test suite green and manifest hashes verify.
- RUN_REPORT includes artifact paths, SHA256, commands, seeds, key metrics, blockers, and suggested next step. Also record model used, permission preset, and DSH version if visible, per AGENTS.md.

## Forbidden
- New downloads or network access.
- Package installs.
- Marker substitution.
- Hyperparameter tuning.
- Label or boundary-truth redefinition.
- Overwriting EXP001 to EXP006 outputs.
- Claiming a benchmark win from n=8 descriptive results.
- Using the cancelled bridge mechanism for task intake or reporting.

## Random seeds
- 0

## Suggested next step after report
Report whether simple marker-gradient or domain-disagreement baselines match or exceed MarginMRF; this determines whether the next step is model redesign or higher-resolution data.
