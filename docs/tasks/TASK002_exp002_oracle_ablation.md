# TASK002: EXP002 oracle-score ablation and tau estimator diagnostics

Status: ready
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission preset: workspace-write, approval on ask preferred.
If the session is again danger-full-access, point it out once; proceed
only if the user explicitly waives it again for this task, and record
the actual preset and the waiver in the run report. No network access
is needed or allowed in this task either way.
Date: 2026-12-19

## Why this task exists (research lead decision)
TASK001 is accepted. The NaN tau estimate is accepted as a valid v0
estimator outcome: do not impute it, do not lower the band threshold to
hide it. EXP001 means stand as reported, with n=8/9 noted.

Two findings must be resolved before any real-data work:
1. Oracle leakage. EXP001 passed malignant_score = m_true + noise into
   the model. That is ground-truth-derived input no real dataset will
   provide. The anisotropic advantage must be shown to survive with a
   score derived from X alone (score_mode=pc1, malignant_score=None).
2. Tau estimator bias. tau_est is biased by about +100 to +122 um at
   every true tau, and the band |m_field|<0.35 can contain fewer than
   10 nodes when the margin is sharp. Before redesigning the estimator,
   record its diagnostics (n_band, gradient, field amplitude) on every
   fit so the bias can be decomposed.

## Objective
Run EXP002: 3 geometries x 4 tau (25/75/150/300 um) x 10 seeds (0-9)
x 2 score modes (oracle, pc1) x 2 models (anisotropic, isotropic)
= 480 fits at spacing 100 um. Report paired anisotropic-minus-isotropic
boundary AUC and tau estimator diagnostics. Plus the housekeeping items
below. Do not overwrite any EXP001 output.

## Inputs
- AGENTS.md, PROJECT_RULES.md, DATA_POLICY.md. Read them first.
- src/marginmrf/01_marginmrf_mean_field_model.py, src/marginmrf/03_tissue_margin_simulator.py,
  scripts/10_run_baseline_simulation_check.py,
  experiments/EXP001_simulation_width_recovery/RUN_REPORT.md.

## Steps
0. Confirm workspace root. State a short plan, wait for user
   confirmation. Record model, permission preset, DSH version.
1. Housekeeping, before running anything:
   - Append .venv/ and .pytest_cache/ to .gitignore if absent.
   - In data/metadata/dataset_registry.csv, add two rows matching the
     existing columns: SIM-EXP001 and SIM-EXP002, cancer_type=simulated,
     platform=in_silico, accession=internal, licence=internal,
     annotation_type=ground_truth_by_construction, notes naming the
     generator src/marginmrf/03_tissue_margin_simulator.py, geometries, tau values,
     spacing and seeds. Do not alter the HER2ST or HEST-1k rows.
2. Extend src/marginmrf/01_marginmrf_mean_field_model.py diagnostics WITHOUT changing any
   existing numeric output. fit_predict additionally returns:
   - n_band: int, nodes with abs(m_field) < 0.35
   - median_gmag_band: float, median gradient magnitude in band,
     NaN if n_band = 0
   - amplitude_est: float, (percentile98 - percentile2) / 2 of m_field
   - tau_est_corrected_um: amplitude_est / median_gmag_band if
     n_band >= 10 else NaN
   - tau_status: "ok" if n_band >= 10 else "insufficient_band"
   The v0 tau_est_um formula and threshold stay exactly as they are.
   Add tests/95_test_model_diagnostics.py covering: diagnostics keys exist,
   tau_status logic, and v0 tau_est unchanged on a fixed simulation
   (infiltrative, tau=75, seed=0, anisotropic, oracle score) compared
   with the EXP001 CSV value 168.985174012356 within 1e-6 relative.
   Run the full test suite and report results.
3. Write configs/EXP002_config_v01.json containing every design
   parameter (geometries, tau values, seeds, spacing, score modes,
   models, bootstrap settings). The runner must read this file; no
   design parameter may be hard-coded only in the script.
4. Write scripts/11_run_oracle_ablation.py. It must:
   - Read the config from step 3.
   - For score_mode=oracle pass sim["malignant_score"]; for pc1 pass
     malignant_score=None. Nothing else differs between modes.
   - Capture warnings with warnings.catch_warnings(record=True) around
     the fit loop; count them by category and message; do not print
     them individually. The known Apple Accelerate matmul
     RuntimeWarnings are expected; any other warning category is a
     finding to report.
   - Assert boundary_prob and m_field are finite on every fit. If any
     assertion fails, stop, preserve the traceback, and report.
   - Write results/metrics/EXP002_ablation_metrics.csv with one row per
     fit and columns: geometry, tau_true_um, seed, spacing_um,
     score_mode, model, boundary_auc, tau_est_um,
     tau_est_corrected_um, n_band, median_gmag_band, amplitude_est,
     tau_status.
   - Write results/metrics/EXP002_summary_v01.csv with, per score_mode
     and tau: mean boundary AUC per model; paired difference
     (anisotropic - isotropic) over the 30 scenarios per tau and 120
     per score mode: mean, median, fraction positive, bootstrap 95% CI
     (10000 resamples over scenarios, RNG seed 0); mean tau bias
     (tau_est - tau_true) and corrected bias per model with
     n_finite/n_total for every mean. No mean may silently drop NaN:
     every aggregated tau value carries its n_finite and n_total.
   - Note in the summary or report that scenarios reuse seeds across
     geometries and tau levels, so CIs and any test are descriptive,
     not confirmatory.
5. Figures, each with source data in results/figures/source_data/:
   - FigEXP002_example_field_v01 (pdf+png): triptych like EXP001 for
     infiltrative, tau=75, seed=0, pc1, anisotropic, WITH a labelled
     500 um scale bar on each panel and colourblind-safe palette.
   - FigEXP002_paired_auc_diff_v01 (pdf+png): paired AUC difference by
     tau and score_mode, points per scenario plus mean.
6. Environment snapshot: experiments/EXP002_oracle_ablation_diagnostics/
   environment_v01.txt with platform, Python version and path, and
   versions of numpy, scipy, pandas, scikit-learn, matplotlib, pytest.
7. Optional, only with explicit user approval in this session:
   git init, show the user the exact file list that would be committed
   (must exclude data/raw/, .venv/, caches), check git identity is
   configured (if not, stop and ask; do not invent one), then one
   baseline commit. If the user declines, record that and move on.
8. Write experiments/EXP002_oracle_ablation_diagnostics/RUN_REPORT.md:
   Chinese summary; model, preset, DSH version; exact commands;
   test results; warnings count by category; headline table (paired
   AUC difference by score_mode and tau, fraction positive, CI);
   tau bias table (v0 and corrected, with n_finite/n_total);
   n_band distribution and NaN count by tau; files created/changed
   with sha256 for metrics and figures; deviations; blockers.
   State plainly whether the anisotropic advantage survives in pc1
   mode. Do not soften a negative result.

## Forbidden in this task
- Network access, data download, package install or upgrade.
- Changing 03_tissue_margin_simulator.py ground truth, the v0 tau formula or its
  threshold, or any EXP001 output file.
- Imputing, dropping or threshold-tuning away NaN tau values.
- Computer use, writing outside the workspace, deleting files.
- Reading or printing API keys, credentials or .env files.
- Git commit or push without the step 7 approval.

## Acceptance criteria
- Tests pass, including the new diagnostics test and the v0 tau
  regression check against EXP001.
- 480-row metrics CSV with all specified columns; summary CSV with
  paired differences, CIs, biases and n_finite/n_total everywhere.
- Both figures exist with scale bar (example field) and source data.
- Registry and .gitignore housekeeping done; HER2ST/HEST rows untouched.
- RUN_REPORT.md answers, with numbers: does the anisotropic advantage
  survive without the oracle score, and how large is the tau bias
  before and after amplitude correction?

## When done
Tell the user: TASK002 done, the pc1 paired AUC difference headline,
the tau bias headline, NaN count, and any blocker. The research lead
reads the report from this folder and issues TASK003 (tau estimator
redesign and spacing sweep, then HER2ST verification).
