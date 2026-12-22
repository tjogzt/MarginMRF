# TASK018 — prespecified published-method benchmark (stage-gated)

- Date: 2026-12-21 (Asia/Shanghai)
- Source: lead decision following TASK017 acceptance.
- Rationale: TASK017 found BayesSpace 1.18.4, SpaGCN 1.2.2 and GraphST 1.1.1
  already installed locally. The absence of a published-method benchmark is
  the largest remediable evidence gap. This task narrowly unfreezes analysis
  for that benchmark only.

## Stage gate (mandatory)

Stage A only in the first DSH session:

1. Write the frozen protocol below into
   `experiments/EXP016_published_benchmark/PROTOCOL_v01.md`, resolving every
   implementation detail from official documentation/source without looking
   at benchmark outcomes.
2. Run a one-section smoke test per method (HER2ST A1) to verify inputs,
   outputs, runtime, memory, seed control and failure modes.
3. Report smoke-test success/failure and projected full runtime.
4. STOP. Do not run the full benchmark until lead approval of the protocol
   and smoke report.

No package installation, no downloads, no histology acquisition, no tuning.

## Frozen benchmark design

### Methods

- BayesSpace (R/Bioconductor, installed version recorded).
- SpaGCN (Python, installed version recorded), without histology.
- GraphST (Python, installed version recorded).
- Existing comparators from frozen results: MarginMRF D/A/P/C under q_aniso,
  marker gradient, m_field gradient. Do not refit MarginMRF.

Cottrazm/TUSCAN are excluded: no local H&E images and packages not installed.
Synora/SPIAT are excluded: cell-level inputs not available. State these
exclusions; do not imply a comprehensive benchmark.

### Cohorts and units

- HER2ST: 8 annotated sections, section unit, primary labels.
- External: OSCC primary (10 patients), CRC primary (6), breast S2 (6),
  patient unit with patient-first aggregation.
- Sensitivity label sets are not benchmarked. CRC S1 remains a MarginMRF
  sensitivity result only.

### Matched inputs

Primary analysis uses matched inputs per section:

- Same fit spots as the frozen MarginMRF evaluation for that section.
- Same selected genes (top-2,000 HVG with marker retention) and same
  log-normalised expression matrix, adapted only where a package requires a
  documented input format (for example counts versus log-normalised values).
  Every adaptation must be recorded in the protocol before outcomes are seen.
- Same coordinates.
- Labels never enter fitting, domain-number selection, seed selection or
  failure handling.

If a method cannot accept matched inputs without undocumented modification,
record it as infeasible for the primary analysis rather than improvising.
A native-preprocessing sensitivity analysis may be proposed in Stage A but
requires separate lead approval.

### Domain number and seeds

- Primary: K=4 domains for every method, matching MarginMRF.
- Sensitivity: K=2, reported separately, no selection between K values.
- One prespecified seed per method/section (seed 0 where supported).
  Record methods without seed control. No seed shopping.
- No outcome-based hyperparameter tuning. Package defaults unless the
  protocol gives a documented, outcome-blind reason.

### Domain-to-boundary estimand

Primary boundary score for each published method:

- Hard-label edge disagreement: 1 if endpoint domain labels differ, else 0.
- Evaluated as edge-level ROC-AUC against the same annotation-derived
  label-change edges used for MarginMRF.

Secondary, only if a method natively returns calibrated or uncalibrated
soft domain assignments without extra modelling:

- Soft disagreement D = 1 - sum_k q_ik q_jk.
- Do not fabricate soft assignments from embeddings or distances.

Also report domain-recovery ARI against the binary pathology label as a
secondary descriptive measure, clearly separated from the boundary estimand.
ARI with K=4 versus binary labels must not be interpreted as tumour
segmentation accuracy.

### Comparisons and uncertainty

- HER2ST: section-level AUCs, means/medians, paired differences versus
  MarginMRF D and versus the best frozen gradient baseline; descriptive,
  n=8, no p values.
- External: patient-mean AUC per cohort; paired patient bootstrap
  (10,000 resamples, seed 0) for benchmark-minus-MarginMRF-D and
  benchmark-minus-best-gradient differences. Cohorts with n<8 remain
  descriptive; intervals are shown without winner language.
- Report every method x cohort x K cell, including failures. A failed
  section is missing with reason, never imputed or replaced.
- No pooling across cohorts, no ranking table with a declared winner, no
  multiplicity-adjusted confirmatory claim.

### Outputs after lead approval (Stage B)

- `experiments/EXP016_published_benchmark/RUN_REPORT.md`
- Section-level and patient-level metrics CSVs with method, version, K,
  seed, runtime, status and failure reason.
- Source-data CSV for a new Fig. 4 panel or Supplementary Fig. 4; lead
  decides placement after seeing results.
- Claim-ledger addendum `claim_evidence_ledger_addendum_v01.csv` with new
  BASE claim IDs; do not edit the TASK016 ledger.
- Tests, manifest append, hash verification.

## Draft v01 corrections to carry into TASK019 (not this task)

Recorded here so they are not lost; do not edit the draft in TASK018.

1. Abstract opening "often treated as if interchangeable" is unsupported;
   delete or evidence it.
2. Define q_aniso and D/A/C briefly in the abstract; P alone is defined.
3. "Every primary-label cross-cohort range" rests on OSCC + CRC only
   (breast primary n=1 excluded); say so.
4. Foreground that simulation supplied a noisy version of the true field as
   the score, whereas cohorts used a marker score; simulation-to-cohort
   transport therefore mixes score-input change with construction change.
5. Remove internal task/experiment codes and local paths from manuscript
   prose (TASK016/TASK017, EXP003/009/013/014/015, docs/, configs/,
   results/, scripts/).
6. Methods encoder formula must match code: H = U[:, :6] * S[:6], columns
   scaled by standard deviation; X orientation is spots x genes in code.
7. Move the 12-group/16-row alias-inclusive summaries out of main Results
   or label them supplementary; main text keeps patient-level analyses.
8. Discussion (490 words) is underdeveloped relative to its 1,200-word cap;
   expand interpretation, practical reporting recommendations and limits.
9. Bibliography page fields currently give first page only; complete page
   ranges/article numbers where the primary record provides them.

## Acceptance criteria for Stage A

- Protocol resolves input format, K, seed, defaults and failure handling for
  all three methods without reference to outcomes.
- Smoke test on HER2ST A1 reports status, runtime and output shape per method.
- No full-benchmark outcome is computed or inspected.
- Projected runtime and any infeasibility are stated plainly.
