# TASK004: EXP004 tau profile estimator and spacing sweep

Status: ready
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission: record the actual preset; standing user waiver applies.
No network access is needed or allowed in this task.
Date: 2026-12-20

## Research lead assessment of EXP003
Accepted. Part A provenance work is complete and verified. Marker score
is the winning score mode (AUC 0.9356, tau estimates monotonic), but
treat it as an ideal-panel upper bound: the panel was selected from the
true loadings and marker averaging denoises better than the noisy
oracle score (corr 0.9846 vs 0.9761), which is why it exceeds oracle.
Real marker panels will be dirtier; robustness testing is EXP005.
pc_selected failed as designed (Moran x BC mostly reselects PC1) and is
dropped. Anisotropic advantage persists under every score mode.

## Objective
Replace the gradient-based tau readout with a profile estimator and
measure its bias as a function of spot spacing. Marker score only,
anisotropic model only: 3 spacings (50/100/200 um) x 3 geometries x
4 tau (25/75/150/300 um) x 10 seeds = 360 fits, fixed loadings.
Compare four tau estimators per fit: v0 gradient, amplitude-corrected
gradient, profile fit on estimated signed distance, and profile fit on
true signed distance (diagnostic upper bound, never a reported method).

## Inputs
- AGENTS.md, PROJECT_RULES.md, DATA_POLICY.md. Read them first.
- EXP003 RUN_REPORT; src/marginmrf/01_marginmrf_mean_field_model.py, 03_tissue_margin_simulator.py, 02_boundary_score_constructions.py.

## Part A: vectorise the gradient estimator (needed for spacing 50)
1. estimate_gradient in 01_marginmrf_mean_field_model.py currently loops over nodes with a
   boolean mask scan per node; at spacing 50 (3721 nodes) this is too
   slow. Reimplement with aggregated normal equations: for each node,
   accumulate A^T A (2x2) and A^T b over its neighbours using
   np.add.at, solve the 2x2 systems vectorised, fall back to lstsq
   only for singular nodes. Same signature, same mathematics.
2. Tests in tests/93_test_gradient_vectorised.py:
   - Equivalence against a brute-force loop implementation written in
     the test, on random coords/values (max abs diff < 1e-8).
   - Legacy regression: infiltrative/tau=75/seed=0 oracle v0 tau still
     equals 168.985174012356 within 1e-6 relative.
   Run full suite and report. If equivalence fails, stop and report;
   do not proceed with a changed gradient.

## Part B: tau profile estimator module
3. Create src/marginmrf/07_tau_estimators.py:
   - estimate_signed_distance(coords, m_field, spacing_um):
     sign convention s < 0 inside tumor (m_field > 0), s > 0 outside.
     For each node, distance to nearest opposite-sign node via cKDTree;
     s = sign * max(dist - spacing_um/2, 0) with sign = -1 if
     m_field > 0 else +1. Nodes with m_field exactly 0 get s = 0.
     If all nodes share one sign, return None and status
     "single_sign_field".
   - fit_tau_profile(s, values, s_max_um=800): fit
     values = b - a * tanh(s / tau) by scipy.optimize.least_squares
     over nodes with |s| <= s_max_um. Bounds: a in [0.05, 2],
     b in [-0.5, 0.5], tau in [5, 1000]. Initial a = amplitude
     estimate (p98-p2)/2 clipped to bounds, b = median(values),
     tau0 = 100. Return tau, a, b, rmse, n_used, tau_se (from the
     Jacobian covariance approximation; NaN if unavailable), status.
     Fewer than 30 usable nodes or optimiser failure returns NaN tau
     with an explicit status, never an exception swallowed silently.
   - The estimator must not use true signed distance, m_true or W.
     True-s fitting in the runner is a labelled diagnostic only.
4. Tests in tests/99_test_tau_profile.py:
   - Synthetic profile: s grid -1000..1000, values =
     0.1 - 0.8*tanh(s/120) + noise 0.03 (seed fixed); recovered tau
     within 15% of 120, a within 0.1 of 0.8.
   - Sign convention: a synthetic disc field (m>0 inside radius 500)
     gives s negative inside, positive outside, |s| small near rim.
   - Single-sign field returns the explicit status, not a number.

## Part C: EXP004 run
5. configs/EXP004_config_v01.json: spacings [50,100,200], geometries,
   tau values, seeds 0-9, score_mode marker, model anisotropic,
   fixed_loadings true, profile s_max 800, bootstrap as before.
   Note extent stays 1500 um, so node counts are 3721 / 961 / 256.
6. scripts/13_run_tau_profile_estimators.py: config-driven, main-guarded,
   overwrite-refusing, warnings captured/counted, finite assertions.
   Per fit record: geometry, tau_true_um, seed, spacing_um, n_nodes,
   boundary_auc, score_corr_mtrue, n_band, tau_v0_um,
   tau_corrected_um, tau_profile_mfield_um, tau_profile_m0_um,
   tau_profile_true_s_um, profile_a, profile_b, profile_rmse,
   profile_tau_se, profile_status, contour_mae_um (mean |s_est -
   s_true| over nodes with |s_true| <= 500; diagnostic only).
   Profile fits: on m_field with s_est; on m0 with s_est; on m_field
   with true s. m0 and m_field come from the model output dict.
   Metrics: results/metrics/EXP004_tau_profile_metrics.csv (360 rows).
7. Summary results/metrics/EXP004_summary_v01.csv per spacing x tau x
   estimator (v0, corrected, profile_mfield, profile_m0,
   profile_true_s): mean estimate, bias, MAE, RMSE, n_finite/n_total.
   Plus mean boundary AUC and contour MAE per spacing x tau.
   State plainly: at spacing 100, does profile_mfield beat v0 bias at
   tau 25 and 75; does spacing 50 lower the tau floor; how much of the
   remaining error is contour estimation (profile_mfield vs
   profile_true_s gap) versus profile form itself.
8. Figure FigEXP004_tau_estimators_v01 (pdf+png) with source data:
   mean estimated tau vs true tau by estimator, one panel per spacing,
   identity line. Colourblind-safe palette.
9. Append SIM-EXP004 to dataset_registry.csv (append only) and EXP004
   outputs to results/OUTPUT_MANIFEST.csv with verified hashes.
10. Optional git baseline only with explicit user approval, as before.
11. RUN_REPORT.md in experiments/EXP004_tau_profile/: Chinese summary,
    Part A equivalence evidence, test results, headline bias table by
    spacing x tau x estimator, contour MAE, NaN/status counts,
    warnings, files/hashes, deviations, blockers. Report negative
    results plainly; a profile estimator that does not beat v0 is a
    finding, not a failure to hide.

## Forbidden in this task
- Network, downloads, installs, deleting files, computer use, secrets.
- Overwriting EXP001-EXP003 outputs; running
  scripts/10_run_baseline_simulation_check.py.
- Using true signed distance or m_true inside the estimator itself
  (diagnostic columns only, clearly labelled).
- Changing ground truth, score construction, v0 tau formula/threshold,
  or model hyperparameters to improve tau numbers.
- Git commit without explicit approval.

## Acceptance criteria
- Gradient vectorisation equivalence and legacy regression pass;
  full test suite green.
- 360-row metrics with all estimator columns and statuses; summary
  with bias/MAE/RMSE and n_finite/n_total; figure with source data;
  manifest and registry updated.
- Report answers: profile vs v0 bias at spacing 100; spacing effect on
  the tau floor; contour-error share of remaining bias.

## When done
Tell the user: TASK004 done, headline bias by estimator at spacing
100, spacing 50 floor result, and any blocker. Next is EXP005 marker
robustness (panel size, contamination, count noise), in parallel with
HER2ST accession/licence verification by the research lead.
