# TASK008 — EXP008 boundary-score estimand alignment and factorial decomposition

Status: APPROVED for planning. Per AGENTS.md, state a short plan and wait for research-lead confirmation before executing.
Communication mode: manual relay by the research lead. The bridge mechanism is cancelled and archived as `_bridge_cancelled_20261220/`; do not use it.
Permission: follow AGENTS.md. If the session is danger-full-access rather than workspace-write with approval on ask, stop and ask unless the research lead explicitly overrides in the relayed instruction; record the actual preset either way.

## Why this task exists
EXP007 showed, on HER2ST n=8 descriptive evaluation, that pure edge domain disagreement from anisotropic q (mean boundary AUC 0.6144) was tied/slightly above the current anisotropic boundary_prob (0.6084), while m_field gradient only was 0.5473 and simple marker-gradient baselines were 0.5308 to 0.5927.

That result isolates the m_field contrast multiplier given anisotropic q. It does not isolate:
1. anisotropic versus isotropic q inference;
2. MRF-smoothed q versus the initial prototype/marker-coupled q before MRF iterations;
3. edge-score formula versus edge-to-node aggregation;
4. k=6 directed neighbour aggregation versus the 4-neighbour grid adjacency used to define HER2ST boundary truth;
5. edge-level boundary ranking versus node-level boundary ranking.

TASK008 decomposes those factors. It is not a search for the highest HER2ST cell and must not claim a benchmark win from n=8.

## Objective
Determine whether weak boundary performance is mainly attributable to the edge-score formula, the q source, or edge-to-node aggregation/graph mismatch, using expanded simulations as the primary evidence and HER2ST as a descriptive consistency check under frozen TASK006/TASK007 definitions.

## Frozen definitions
- Coordinates in microns; signed distance negative inside tumor, positive outside; margin width = tau. Tau estimation is not changed or re-evaluated as a redesign target in this task.
- HER2ST spacing 200 um; tau remains apparent width at that spacing.
- HER2ST preprocessing, 12-gene marker panel, labels, evaluation sections, and boundary truth exactly as TASK006/TASK007.
- Model settings unchanged: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6. No hyperparameter tuning.
- No downloads, no package installs, no marker substitution, no label or boundary-truth redefinition, no overwriting EXP001 to EXP007 outputs.

## Q sources
Compute three q sources on identical inputs:
1. `q_aniso`: existing anisotropic MarginMRF q.
2. `q_iso`: existing isotropic MarginMRF q.
3. `q_init`: initial q before MRF message-passing iterations, using the same encoder embedding, KMeans prototypes, distance scaling, marker coupling, and affinity definition as the existing fit.

Implementation note: adding diagnostic return fields such as `q_init` to `src/marginmrf/01_marginmrf_mean_field_model.py` is allowed only if the fit mathematics are unchanged. Regression gates below must pass exactly. Do not silently change encoder, gate, beta, affinity, m_field, or tau code.

For each q source, define `m_field_q = 0.7*m0 + 0.3*(q @ affinity)` using that source's q and the common affinity vector. For q_aniso and q_iso this must match the existing returned m_field.

## Edge scores
For any unordered spot pair (i,j), compute four edge scores in [0,1]:
1. `D_disagreement`: `1 - sum_k q_ik q_jk`.
2. `A_affinity_expected`: `sum_{k,l} q_ik q_jl |affinity_k - affinity_l| / (max(affinity)-min(affinity))`; if affinity range is 0, score is 0 and the case is flagged.
3. `P_tumour_state`: with `w_k = clip((affinity_k+1)/2, 0, 1)` and `p_i = sum_k q_ik w_k`, score `p_i(1-p_j) + (1-p_i)p_j`.
4. `C_current_product`: `D_disagreement * clip(|m_field_q_i - m_field_q_j|/0.5, 0, 1)`, the current construction.

No additional thresholds, exponents, weights, or score variants may be introduced after seeing results.

## Node aggregations
From each edge score, compute node scores by:
1. `mean_k6`: mean over outgoing k=6 neighbours, exactly the current aggregation.
2. `max_k6`: maximum over outgoing k=6 neighbours.
3. `or_k6`: `1 - prod_j (1 - e_ij)` over outgoing k=6 neighbours.
4. `mean_grid4`: mean over 4-neighbour grid-adjacent fitted spots.
5. `or_grid4`: `1 - prod_j (1 - e_ij)` over 4-neighbour grid-adjacent fitted spots.

Grid4 aggregation uses fitted spots and coordinates only, never pathologist labels. If a fitted spot has no grid4 neighbour, node score is 0 and the count of such spots is reported. HER2ST evaluation remains restricted to the same labelled evaluation spots as TASK006/TASK007.

## Simulation design (primary evidence)
Reuse the EXP001 simulation protocol to isolate boundary-score construction:
- geometries: compact, infiltrative, multifocal;
- tau_true_um: 25, 75, 150, 300;
- seeds: 0 to 9 inclusive;
- spacing_um 100, extent_um 1500, n_genes 60, noise 0.35;
- input malignant_score exactly as EXP001 (`simulate_margin` returned malignant_score);
- MarginMRF seed equals simulation seed for paired aniso/iso fits, as EXP001.

This gives 120 simulated datasets. All q sources, edge scores, and aggregations are paired within dataset.

Simulation evaluation:
- Edge level, primary: all unordered grid4 edges; truth is signed-distance sign change between endpoints. Report edge AUC, AUPRC, edge count, and positive-edge prevalence.
- Node adjacency level, secondary: node truth is any grid4 neighbour with opposite signed-distance sign. Report AUC/AUPRC for each aggregation.
- Node band level, secondary and distinct estimand: existing EXP001 `boundary_true = abs(signed_distance) <= spacing_um`. Report AUC/AUPRC for each aggregation. Do not mix band and adjacency conclusions.

## HER2ST evaluation (descriptive consistency check)
Use the already downloaded HER2ST data and frozen TASK006/TASK007 pipeline. No new data.
- Edge level: unordered grid4 edges with both endpoints in the evaluation set; truth is primary label difference, and separately sensitivity label difference. Report per-section AUC, AUPRC, edge count, and positive-edge prevalence for the 8 annotated sections.
- Node level: existing TASK006/TASK007 boundary truth for primary and sensitivity labels. Report per-section AUC/AUPRC and boundary prevalence.
- Descriptive only: no p values, no bootstrap, no benchmark claim from n=8.

## Pre-specified primary contrasts
Report paired differences for these contrasts only as primary; all factorial cells may be tabulated, but the maximum cell must not be presented as the finding.
1. Multiplier effect: `D_disagreement - C_current_product` within q_aniso at edge level. Secondary: same contrast within q_iso and q_init.
2. Affinity weighting: `A_affinity_expected - D_disagreement` and `P_tumour_state - D_disagreement` within q_aniso at edge level.
3. Q-source effect: `q_aniso - q_iso`, `q_aniso - q_init`, and `q_iso - q_init` within D_disagreement and within A_affinity_expected at edge level.
4. Aggregation effect: `or_k6 - mean_k6`, `max_k6 - mean_k6`, and `or_grid4 - mean_k6` within D_disagreement, A_affinity_expected, and C_current_product for node adjacency truth.

For simulations, report each primary contrast overall and stratified by tau and geometry: mean paired difference, median, fraction positive. A percentile bootstrap over the 120 simulated datasets may be reported for overall primary contrasts with fixed seed 0 and 10000 resamples; report intervals, not p values. For HER2ST, report mean, median, and fraction positive over 8 sections only.

## Advancement gate for any redesign candidate
A boundary-score redesign may be proposed for the next model version only if all of the following hold:
- simulation edge-level mean AUC improves over `C_current_product` with q_aniso by at least 0.01 overall;
- no tau stratum is worse than that comparator by more than 0.01 mean AUC;
- HER2ST descriptive edge-level and node-level mean AUC are not worse than the corresponding current construction by more than 0.01;
- the candidate is one of the pre-specified scores/aggregations above, not a post-hoc variant.

If no candidate passes, report that plainly. The conclusion may be that HER2ST label geometry/resolution, domain definition, or encoder/q quality is the limiting factor rather than the multiplier alone.

## Regression gates
- HER2ST node-level `q_aniso + C_current_product + mean_k6` reproduces EXP006/EXP007 anisotropic boundary AUCs exactly within rounding, per section and mean 0.60838569566.
- HER2ST node-level `q_aniso + D_disagreement + mean_k6` reproduces EXP007 pure edge domain-disagreement mean 0.6144 within rounding.
- HER2ST isotropic current construction reproduces mean 0.59944871206425 within rounding.
- EXP001 seeds 0 to 2 current-construction boundary AUCs reproduce the existing EXP001 metrics within rounding if model code is touched.
- Identical evaluation spots/edges across compared methods within each dataset/section; labels used for evaluation only, never fitting or aggregation.
- Full test suite green; add tests for D/A/P/C formulas, OR aggregation, grid4 edge construction, and q_init row sums.
- OUTPUT_MANIFEST.csv appended only; prior rows byte-identical; hashes verify.

## Deliverables
- configs/EXP008_config_v01.json
- scripts/19_run_boundary_score_factorial.py
- experiments/EXP008_boundary_score_factorial/RUN_REPORT.md
- results/metrics/EXP008_simulation_metrics.csv
- results/metrics/EXP008_her2st_metrics.csv
- results/metrics/EXP008_primary_contrasts.csv
- results/figures/main/FigEXP008_boundary_score_factorial_v01.pdf
- results/figures/main/FigEXP008_boundary_score_factorial_v01.png
- results/figures/source_data/FigEXP008_boundary_score_factorial_v01_source_data.csv
- Updated results/OUTPUT_MANIFEST.csv with prior rows unchanged.

RUN_REPORT must include Chinese summary, commands, environment, model used, permission preset, DSH version if visible, seeds, artifact paths and SHA256, regression-gate results, warnings/blockers, primary-contrast table, advancement-gate decision, and suggested next step.

## Forbidden
- Tuning beta0, kappa, lambda_couple, n_domains, marker panel, clip threshold 0.5, aggregation choice, or score formula based on HER2ST results.
- Adding score variants after seeing factorial results.
- Claiming anisotropic advantage, boundary-score superiority, or benchmark win from HER2ST n=8.
- Using pathologist labels for fitting, q construction, affinity estimation, or aggregation.
- Downloads, network access, package installs, deleting prior outputs, or git commit/push without explicit research-lead approval.
