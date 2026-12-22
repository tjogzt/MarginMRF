# TASK003: EXP003 score construction, fixed gene loadings, provenance guards

Status: ready
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission: record the actual preset in the run report. The user's
standing waiver is noted; do not stop the task over the preset.
No network access is needed or allowed in this task.
Date: 2026-12-19

## Research lead ruling on the EXP001 overwrite incident
TASK002 is conditionally accepted. The forbidden clause was violated in
letter, but the equivalence evidence is strong: PNG and source-data
hashes identical, group means / correlation / NaN count identical, and
the v0 tau regression value reproduced with relative error 0.0. The
original bytes are lost; that is a provenance failure, not a scientific
invalidation. Do NOT rerun EXP001 to "restore" it. Instead, complete
the incident documentation and guards in Part A below.

## Why this task exists
EXP002 showed the anisotropic advantage survives without the oracle
score (pc1 paired diff +0.0162, 118/120 positive), but absolute
performance is score-limited: mean AUC falls from 0.878 (oracle) to
0.743 (pc1), pc1 n_band reaches 670/961 nodes, and pc1 tau estimates
are non-monotonic in true tau (about 294/380/299/455 um for true
25/75/150/300). The pc1 field is the wrong axis, not merely a biased
one. A tau estimator redesign cannot fix an upstream score failure, so
score construction comes first. Two simulation realism flaws block it:
gene loadings W are redrawn every seed, so gene identity is not
consistent across datasets and no marker panel can exist.

## Objective
EXP003: with fixed gene loadings, compare four score modes (oracle,
pc1, marker, pc_selected) x 2 models over 3 geometries x 4 tau x
10 seeds = 960 fits at spacing 100 um. Plus Part A provenance guards.

## Inputs
- AGENTS.md, PROJECT_RULES.md, DATA_POLICY.md. Read them first.
- EXP002 RUN_REPORT, especially section 11 (incident B1).
- src/marginmrf/03_tissue_margin_simulator.py, src/marginmrf/01_marginmrf_mean_field_model.py,
  scripts/10_run_baseline_simulation_check.py, scripts/11_run_oracle_ablation.py.

## Part A: incident documentation and guards (do first)
1. Create docs/incident_log.md with entry INC-001: date, cause
   (pytest collecting scripts/10_run_baseline_simulation_check.py via the *_test.py
   pattern), the four EXP001 files with original and current sha256
   from EXP002 report section 11, equivalence evidence, mitigation
   (pytest.ini), and this ruling. Also create
   experiments/EXP001_simulation_width_recovery/INCIDENT_ADDENDUM.md
   summarising the same. Do not edit the original EXP001 RUN_REPORT.md.
2. Make scripts/10_run_baseline_simulation_check.py import-safe: wrap its body in
   main() under if __name__ == "__main__":, changing no computation,
   parameter or output path. Verify by recording sha256 of the four
   EXP001 outputs, importing the module via importlib, and confirming
   hashes are unchanged. Do not execute the script itself.
   Apply the same main-guard check to scripts/11_run_oracle_ablation.py;
   refactor only if it lacks one, and record any change.
3. Create results/OUTPUT_MANIFEST.csv with columns: file, sha256,
   experiment, producing_script, config, recorded_date, status.
   Backfill rows for the EXP001 four outputs (status:
   post_incident_regenerated, see INC-001) and the EXP002 metrics and
   figure files listed in its report section 10 (status: original).
   Compute hashes from the current files; do not copy from the report
   without verifying.
4. The EXP003 runner must refuse to overwrite any existing output file:
   check all target paths first and exit with a clear message listing
   collisions. Version bumps are the only way to write new outputs.

## Part B: fixed gene loadings in the simulator
5. Extend simulate_margin with keyword fixed_loadings=False (default
   keeps legacy behaviour bit-identical). When True:
   - W is drawn from a dedicated RNG seeded 20261219, independent of
     the simulation seed, with the same distribution and scaling as
     legacy (normal scale 0.7, first 5 program rows x1.6).
   - All other random draws (spatial fields, noise, malignant score
     noise) still come from the seed RNG in the same order as legacy.
   - Return additionally: "W" (program x gene loadings),
     "tumor_marker_idx" (top 8 genes by W[0]-W[1]),
     "stromal_marker_idx" (top 8 genes by W[1]-W[0]).
   Marker indices are a property of the fixed panel, identical for
   every seed and geometry. They simulate a literature marker panel
   known a priori; they must not be re-selected per dataset.
6. Tests in tests/98_test_simulate_fixed_loadings.py:
   - fixed_loadings=True gives identical W and marker indices across
     seeds and geometries; marker sets are disjoint, size 8 each.
   - Legacy mode unchanged: infiltrative/tau=75/seed=0 oracle v0 tau
     still equals 168.985174012356 within 1e-6 relative.
   Run the full suite (pytest -q, relying on pytest.ini) and report.

## Part C: score construction module
7. Create src/marginmrf/02_boundary_score_constructions.py with:
   - encoder_embedding(X, coords): replicates the model's H exactly
     (standardise X, SVD, top 6 components scaled, two neighbour-mean
     smoothing rounds with k=6 graph). Import graph helpers from
     01_marginmrf_mean_field_model.py rather than duplicating them if cleanly possible.
   - marker_score(X, tumor_idx, stromal_idx): per-gene z-score across
     spots, mean of tumor markers minus mean of stromal markers.
   - select_pc_score(X, coords): among the 6 embedding components,
     standardise each, compute Moran's I on the k=6 neighbour graph
     and the bimodality coefficient BC = (skewness^2 + 1) / kurtosis
     (Pearson kurtosis, not excess). Criterion = Moran's I x BC.
     Return (score, chosen_pc_index, per_pc_diagnostics). Selection
     must use only X and coords, never m_true or signed distance.
   - Tests in tests/96_test_scores.py: marker score correlates positively
     with m_true on a fixed-loadings simulation; select_pc_score
     returns a valid index and finite diagnostics; encoder pc1
     correlates with the model's internal score path (abs corr > 0.999
     against H[:,0] recomputed independently in the test is acceptable
     if direct access is awkward; state what was compared).

## Part D: EXP003 run
8. configs/EXP003_config_v01.json with all design parameters:
   fixed_loadings=true, geometries, tau values, seeds 0-9, spacing
   100, score_modes [oracle, pc1, marker, pc_selected], models,
   marker panel size 8, bootstrap settings as EXP002.
9. scripts/12_run_score_input_modes.py, config-driven, main-guarded,
   overwrite-refusing (Part A.4), warnings captured and counted as in
   EXP002, finite assertions on every fit. Score inputs:
   oracle = sim malignant_score; pc1 = None (model internal);
   marker = marker_score(...); pc_selected = select_pc_score(...)[0].
   For pc1, record score_corr_mtrue using encoder_embedding pc1.
   Metrics: results/metrics/EXP003_score_metrics.csv, one row per fit,
   EXP002 columns plus score_corr_mtrue and chosen_pc (blank unless
   pc_selected). 960 rows expected.
10. Summary: results/metrics/EXP003_summary_v01.csv per score_mode x
    tau: mean AUC per model, paired diff mean/median/fraction
    positive/bootstrap 95% CI, mean score_corr_mtrue, tau bias v0 and
    corrected with n_finite/n_total, mean n_band. Plus an overall
    file as in EXP002. Descriptive inference caveat as before.
11. Figure FigEXP003_score_modes_v01 (pdf+png) with source data:
    mean boundary AUC by tau for the four score modes (anisotropic),
    and paired diff by tau per score mode. Colourblind-safe palette.
12. Append EXP003 outputs to results/OUTPUT_MANIFEST.csv with hashes.
13. Optional, only with explicit user approval in this session:
    git init and baseline commit as described in TASK002 step 7,
    showing the exact file list first. The incident is the reason this
    keeps being offered; if declined, record and move on.
14. RUN_REPORT.md in experiments/EXP003_score_construction/: Chinese
    summary; Part A completion evidence (hashes before/after import
    test, manifest rows); test results; headline table by score mode
    (mean AUC, paired diff, score correlation, tau bias, n_band);
    plain statement of whether marker and/or pc_selected recover
    oracle-level performance; deviations; blockers.

## Forbidden in this task
- Network access, downloads, package install or upgrade.
- Executing scripts/10_run_baseline_simulation_check.py or overwriting any
  EXP001/EXP002 output. Importing it for the guard test is required;
  running it is forbidden.
- Changing legacy simulation behaviour, ground-truth definitions, the
  v0 tau formula or threshold.
- Using m_true, signed distance or W to select the pc_selected
  component or to tune the marker panel per dataset. W defines the
  fixed panel once, by construction, and that is declared.
- Imputing NaN, deleting files, computer use, reading secrets.
- Git commit without the step 13 approval.

## Acceptance criteria
- Incident log, addendum, import-safety verification and output
  manifest complete; EXP001 hashes unchanged by the import test.
- All tests pass, including legacy regression and fixed-loadings tests.
- 960-row metrics, summary with paired diffs and n_finite/n_total,
  figure with source data, manifest updated.
- Report answers with numbers: how much of the oracle-pc1 AUC gap do
  marker and pc_selected scores close, and does tau bias become
  monotonic and smaller under the better score?

## When done
Tell the user: TASK003 done, mean AUC by score mode, paired diff
headline, tau bias headline, and any blocker. Next is TASK004: tau
profile estimator and spacing sweep on the winning score mode, then
HER2ST accession and licence verification before any download.
