# TASK014 — simulation causal moderator scan (EXP014)

- Date: 2026-12-21 (Asia/Shanghai)
- Prerequisite: TASK013 complete; accepted EXP011/EXP013 outputs.
- Source: transcription of the lead's TASK014 instruction (local task-file write not available at delivery).
- Status: simulation factorial scan + prespecified proxy freeze / one post-hoc external check; no winner selection.

## Specification

- Reuse the EXP009 simulate_margin framework (simulate_exp009 continuous fixed-loading simulations).
- Factors:
  - transition width tau in {25, 75, 150, 300} um
  - score signal-to-noise: 3 levels
  - geometry in {compact, infiltrative, multifocal}
  - 10 seeds per combination
- Fit q_aniso only (q_init comes from the same fit); do NOT fit iso. Control compute.
- Label variants per dataset: true sign boundary edges; exclude |signed distance| < 100 um mixed band; exclude |signed distance| < 200 um (simulating CRC/breast mixed exclusion). This tests whether P advantage is manufactured by mixed-band exclusion.
- Record: D/A/P/C plus both baselines edge AUC, score tumour AUC, gradient AUC, affinity range, boundary prevalence.
- Prespecified reading: report P-D and D-C sign-flip surfaces over tau and score SNR. If tau is the main flip factor, candidate proxy = gradient AUC / score AUC (steepness); derive proxy and threshold from simulation ONLY, freeze, then apply once to the 22 patients as an explicitly post-hoc check.
- Deliverables: factorial metrics CSV, sign-flip surface figure + source data, proxy freeze record, RUN_REPORT; tests for label-variant edge counts and sign-flip summaries; manifest append; no winner language.
- Parallel metadata line: search for melanoma (Thrane) annotation source (original supplement, author repository, third-party reused annotation), query-only, no data-file download. If a frozen proxy exists, melanoma is a candidate confirmation field.

## Operational design decisions (recorded before outcomes)

- Score SNR levels use EXP009 quality_lambda values 0.6 (high), 1.2 (medium), 2.0 (low): score Q = zscore(marker score) + lambda*N(0,1). Empirical score tumour AUC is reported.
- Continuous EXP009 simulator: fixed loadings (seed 20261219), extent 1500 um, spacing 100 um, n_genes 60, noise 0.35, marker score mode, domain_mode current, seeds 0-9; model seed equals simulation seed.
- Literal grid4 adjacency after excluding |d| < 100 or 200 um has zero sign-change edges (measured), so all three label variants use a Delaunay boundary graph of the evaluable spaced spots (recomputed after exclusion); this is a graph adaptation to make band exclusion evaluable and is recorded.
- No iso fits. q_aniso metrics are primary; q_init is available from same fit only if needed.
- External 22-patient check uses only the frozen simulation-derived proxy/threshold and is reported as post-hoc, not confirmation.
