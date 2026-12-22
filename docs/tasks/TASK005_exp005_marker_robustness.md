# TASK005: EXP005 marker panel robustness

Status: ready
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission: record the actual preset; standing user waiver applies.
No network access is needed or allowed in this task.
Date: 2026-12-20

## Research lead assessment of EXP004
Accepted. Profile estimator beats v0 decisively at tau 25/75
(spacing 100 bias 39.1/16.4 vs 101.9/68.4 um) and spacing 50 halves
the tau floor, but profile bias turns negative at large tau
(-69.1 um at tau 300, spacing 100), and even the true-distance
diagnostic keeps -51.6 um, so profile form and latent-program
contamination, not contour estimation, dominate the remaining error.
Note boundary AUC is not comparable across spacings because
boundary_true is |d| <= spacing. Tau will be reported as apparent
width with spacing-specific calibration; that calibration is a later
task. First, marker robustness, because EXP003 marker performance is
an ideal-panel upper bound.

## Objective
Degrade the marker panel along realistic axes and measure how much
boundary AUC, the anisotropic advantage, score correlation and tau
profile bias deteriorate. Spacing 100 um, fixed loadings,
3 geometries x 4 tau x 10 seeds = 120 scenarios, both models,
8 conditions = 1920 fits. One factor at a time around the EXP003
baseline plus one combined worst case.

## Conditions (pre-registered, do not tune after seeing results)
Baseline panel: top 8 tumor / top 8 stromal genes by W[0]-W[1] as in
EXP003. Conditions:
1. baseline: k=8, contamination 0, extra noise 0.
2. k2: top 2 per side.
3. k4: top 4 per side.
4. contam25: replace 2 of 8 tumor markers with the top 2 genes by
   W[3]-W[0] (immune/outside program genes not already in panel);
   stromal panel unchanged.
5. contam50: replace 4 of 8 tumor markers likewise with top 4.
6. noise035: add Gaussian noise scale 0.35 to X before score and
   model (on top of simulation noise 0.35).
7. noise070: add Gaussian noise scale 0.70 to X.
8. combined: k=4, replace 1 of 4 tumor markers (25%), extra noise 0.35.
Replacement genes are chosen once from fixed W, identical for every
scenario, and must be disjoint from both panels; record the exact
gene indices per condition in the config and report. Extra noise uses
rng seeded 10000+seed per scenario, same noise realisation across
conditions 6/7/8 scaled by the condition's scale (draw unit noise
once, multiply), so comparisons are paired.

## Inputs
- AGENTS.md, PROJECT_RULES.md, DATA_POLICY.md. Read them first.
- EXP003 and EXP004 RUN_REPORTs; src/marginmrf/03_tissue_margin_simulator.py (program
  indices: 0 tumor, 1 stroma, 2/4 margin, 3 immune/outside,
  5-8 domain, 9-11 spatial), 02_boundary_score_constructions.py, 01_marginmrf_mean_field_model.py, 07_tau_estimators.py.

## Steps
1. configs/EXP005_config_v01.json with the 8 conditions fully
   specified, including resolved marker indices per condition.
   Resolve indices in a small setup step from fixed W and write them
   into the config; the runner reads indices from config only.
2. scripts/15_run_marker_noise_robustness.py: config-driven,
   main-guarded, overwrite-refusing, warnings captured/counted,
   finite assertions. Per scenario simulate once; per condition build
   X_condition (X plus scaled unit noise where applicable), marker
   score from condition indices, fit both models. Tau profile
   estimator (profile_mfield) computed for anisotropic fits using
   07_tau_estimators.py; also record v0 tau for reference.
3. Metrics results/metrics/EXP005_robustness_metrics.csv, one row per
   fit (1920): condition, geometry, tau_true_um, seed, model,
   boundary_auc, score_corr_mtrue, n_band, tau_v0_um,
   tau_profile_mfield_um, profile_status, tau_status.
4. Summary results/metrics/EXP005_summary_v01.csv per condition
   (overall, 120 paired scenarios) and per condition x tau:
   mean AUC per model, paired diff mean/median/fraction
   positive/bootstrap 95% CI, mean score correlation, tau profile
   bias/MAE (anisotropic) with n_finite/n_total. Descriptive
   inference caveat as before.
5. Figure FigEXP005_marker_robustness_v01 (pdf+png) with source data:
   mean AUC and paired diff by condition, ordered baseline to
   combined. Colourblind-safe palette.
6. Append SIM-EXP005 to dataset_registry.csv (append only) and EXP005
   outputs to results/OUTPUT_MANIFEST.csv with verified hashes.
   Verify manifest before and after; EXP001-EXP004 hashes unchanged.
7. Tests: full suite green; add a test that condition indices in the
   config are disjoint within each panel pair and contamination genes
   come from program 3 ranking. Run pytest -q and report.
8. Optional git baseline only with explicit user approval, as before.
9. RUN_REPORT.md in experiments/EXP005_marker_robustness/: Chinese
   summary, condition definitions with gene indices, headline table
   by condition, plain statement of which degradation hurts most and
   whether the anisotropic advantage and tau monotonicity survive the
   combined condition, NaN/status counts, warnings, files/hashes,
   deviations, blockers.

## Forbidden in this task
- Network, downloads, installs, deleting files, computer use, secrets.
- Overwriting EXP001-EXP004 outputs; running
  scripts/10_run_baseline_simulation_check.py.
- Changing condition definitions, panel indices or noise scales after
  seeing results; adding conditions to chase a nicer story.
- Using m_true or signed distance anywhere except evaluation metrics.
- Git commit without explicit approval.

## Acceptance criteria
- 1920-row metrics, summary with paired diffs and n_finite/n_total,
  figure with source data, manifest/registry updated, tests green.
- Report answers: AUC and paired-diff loss per degradation axis;
  combined-condition performance; tau profile bias under degradation.

## When done
Tell the user: TASK005 done, AUC by condition, whether advantage
survives combined degradation, tau bias headline, any blocker.
Next is the HER2ST real-data pilot (TASK006), pending user approval
to download count matrices, meta and spot selections only
(about 37.5 MB; not images, not code).
