# TASK019 — manuscript v02 integrating benchmark + editorial corrections

- Date: 2026-12-22 (Asia/Shanghai)
- Inputs: manuscript_draft_v01.md, TASK018 Stage B RUN_REPORT,
  claim_evidence_ledger_addendum_v01.csv (BASE-05…BASE-11),
  TASK018 correction list (items 1–9).
- No new analysis. Writing, claim-map update and figure/table source
  assembly only.

## Lead interpretation of the benchmark (binding)

The headline is **not** "MarginMRF D beats published methods". Three
asymmetries forbid that reading and must be stated wherever the benchmark
is reported:

1. **Soft versus hard score.** MarginMRF D is a continuous disagreement
   score; the benchmark primary score is binary hard-label disagreement,
   whose AUC is tie-limited. The prespecified SpaGCN soft-D secondary
   result shows the construction effect directly: HER2ST K=4 hard 0.5914
   → soft 0.6233 (above D 0.6105); CRC K=4 hard 0.6496 → soft 0.6888
   (above D 0.6031); breast S2 K=4 hard 0.5362 → soft 0.5721 (≈ D
   0.5735); OSCC K=4 hard 0.5596 → soft 0.5953 (still below D 0.6565).
   Within one published posterior, changing only the edge-score
   construction moved the ranking materially. That is evidence *for* the
   paper's thesis, and it must be reported in main text, not buried as a
   secondary range (BASE-10 as written loses this; extract exact values
   into the v02 claim map).
2. **Marker-informed versus unsupervised.** MarginMRF q is coupled to a
   tumour/stroma marker score; BayesSpace/SpaGCN/GraphST received
   expression and coordinates only. Any D advantage is confounded by this
   extra prior information.
3. **Matched-input, fixed-K.** Adaptations (BayesSpace all-gene PCA,
   SpaGCN k-means init and no histology, GraphST scaling) mean this is not
   a native-pipeline comparison. Exclusions (Cottrazm/TUSCAN/Synora/SPIAT)
   remain stated.

Allowed summary: hard partitions from three domain methods induced edge
rankings below soft D in 23/24 method×cohort×K cells (sole exception
SpaGCN CRC K=4, +0.0464, CI spans zero); gradient baselines exceeded all
three methods in CRC and breast S2; SpaGCN soft D closed or reversed the
gap in HER2ST/CRC. No winner, no superiority claim.

Note: user relay quoted CI upper +0.1137; RUN_REPORT and BASE-07 give
+0.1037. Use +0.1037 and flag the discrepancy in the task report.

## Placement decision

- **Main text:** new Results subsection within section 3 (external cohorts)
  or a short section 4 before candidate explanations; lead preference is
  inside section 3 so Fig. 4 carries it.
- **Fig. 4 new panel:** K=4 benchmark means by cohort with MarginMRF D and
  best-gradient reference markers, plus SpaGCN soft-D as a distinct marker.
  Patient/section points where source data allow.
- **Supplementary:** K=2 cells, ARI, full 24-cell table, undefined-AUC
  failure detail (BayesSpace K=2 CRC 690:1 partition).
- Abstract: one benchmark sentence with the soft/hard caveat compressed.
- Limitations: delete "no published-method benchmark"; replace with
  matched-input/fixed-K/three-method scope and the three asymmetries.

## v02 editorial corrections (from TASK018 list, all mandatory)

1. Delete unsupported abstract opener "often treated as if interchangeable".
2. Define q_aniso and D/A/C briefly in abstract.
3. State primary-label cross-cohort ranges rest on OSCC + CRC only.
4. Foreground simulation score input: noisy true field in simulation versus
   marker score in cohorts; transport mixes score-input and construction
   change. Abstract, Results 1, Discussion.
5. Remove all internal codes/paths from prose: TASK016/017/018, EXP003/
   006/007/008/009/011/013/014/015/016, docs/, configs/, results/,
   scripts/. Replace with descriptive names.
6. Methods encoder matches code: X is spots × genes; H = U[:, :6] * S[:6];
   columns scaled by standard deviation.
7. Alias-inclusive 12-group/16-row summaries move to supplement.
8. Discussion expanded to 900–1,200 words: interpretation, reporting
   recommendations (name posterior + construction + cohort + label set),
   benchmark asymmetries, what would change the conclusion.
9. Bibliography page ranges/article numbers completed from primary records.

## Additional v02 requirements

- Results 4 (candidate explanations) shortened; eta-squared and regime
  detail to supplement, main text keeps verdicts.
- Benchmark Methods subsection: methods/versions, matched inputs, K,
  seeds, hard-label estimand, SpaGCN soft D, ARI secondary, exclusions,
  comparator selection timing.
- Claim map v02 covering every numeric claim in v02, including exact
  SpaGCN soft-D values per cohort/K from EXP016_softd_summary_v01.csv.
- Figure/table callouts updated for Fig. 4 benchmark panel; Supplementary
  Fig. 4 = K=2/ARI/failure.
- Data/code availability placeholders remain explicit; do not assert
  availability.
- Word counts per section reported; abstract ≤ 300 words unless target
  journal requires otherwise (journal not yet chosen; do not invent one).

## Deliverables

- manuscript/main/manuscript_draft_v02.md
- manuscript/main/manuscript_claim_map_v02.csv
- manuscript/main/references_v02.bib
- docs/tasks/TASK019_REPORT.md (corrections checklist, word counts,
  CI discrepancy note, unresolved placeholders)
- Tests/manifest/hash verification as usual. Draft v01 untouched.

## Out of scope

Figure rendering (separate task after v02 text approval), journal
selection/formatting, code/data deposition, any new analysis.
