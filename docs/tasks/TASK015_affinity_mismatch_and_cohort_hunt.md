# TASK015 — affinity-mismatch simulation + confirmation-cohort metadata hunt

- Date: 2026-12-21 (Asia/Shanghai)
- Source: lead instruction following TASK014 acceptance.
- Status: simulation factor scan + metadata hunt; no external 22-patient re-check.

## A. Mismatch-factor simulation (reuse EXP014 framework)

- tau and score SNR fixed at medium; geometry retained (3 levels); 10 seeds.
- Split the malignant region into core domain (high score) and edge domain (score shifted toward stroma by delta score SD); delta in {0, 0.5, 1.0, 1.5}; edge share of malignant region in {0.2, 0.4}.
- Synchronize expression generation: marker expression in the edge domain is attenuated by delta; other genes remain domain-specific (domain structure detectable by D, only score ordering wrong).
- Report truth-sign labels only; no band variants this round.
- Prespecified reading: P−D decreases monotonically with delta and crosses zero; D absolute AUC largely unchanged by delta; A intermediate. If all three hold, mismatch mechanism is confirmed within simulation.
- Label-free proxy candidates (must not use truth): affinity range, affinity-vector entropy, corr(p, marker score), p-distribution bimodality. Evaluate each proxy's AUC for predicting P−D<0 across cells; select best, freeze threshold using simulation only; do not check 22 external patients this round; await confirmation cohort.
- If mismatch does not flip P−D: stop; conclusion fixed to "external heterogeneity is real, C never best, aniso helps D/A, P failure mode not reproduced by simulation"; move to writing.

## B. Confirmation-cohort metadata hunt (query-only, no download)

- Berglund prostate ST, HCC, lung adenocarcinoma, PDAC, ovarian cancer, and similar public Visium/ST cohorts: for each, record spot-level pathology annotation availability, patient count, annotation vocabulary, access path.
- Goal: one untouched, pathologist-labelled cohort usable as a frozen-proxy test field.

## C. Post-hoc descriptive affinity range

- Summarise existing calibration affinity range by cohort (OSCC / CRC / breast medians), purely descriptive, labelled post-hoc, no test.

## Operational notes of this execution

- Fixed tau=150 um (middle of the four EXP014 levels; no outcome-based choice); quality_lambda=1.2 (EXP014 medium). Model = same K=4 q_aniso MarginMRF settings as EXP014; no iso; Delaunay truth-sign edge graph (same as EXP014 truth_sign).
- Edge = top round(edge_fraction * n_tumour) tumour spots by signed distance d (closest to boundary); core = remaining tumour spots; stroma split by x sign (two domains).
- Non-marker genes: replace with a fixed domain-code (rng seed 424242; 4 x 44 N(0,1) code) plus seed-specific N(0,.35) noise. Marker genes remain the EXP014 marker-score expression; edge marker expression is shifted by a scalar c solved by bisection so that the mean core−edge score gap increases by delta * SD(score0), where SD is of the observed baseline score (quality noise included). This realizes delta in observed-score SD units.
- Prespecified gate: (i) pooled cell-mean P−D strictly decreases over delta 0→.5→1→1.5 and is <0 at 1.5; (ii) |mean D(1.5) − mean D(0)| ≤ 0.03; (iii) pooled mean D < A < P at all delta. Report also geometry x edge-fraction cell means descriptively.
- Proxy AUC at cell level (24 cell means); if gate fails, no threshold/proxy freeze and no external use.
