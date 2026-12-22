# TASK020 — figures, tables, legends and manuscript v03 micro-edits

- Date: 2026-12-22 (Asia/Shanghai)
- Basis: manuscript_draft_v02.md approved as the text basis.
- No new analysis. Rendering from existing source data/metrics only.
  Any number in a figure/table/legend must match the v02 claim map or
  the benchmark source data; discrepancies stop the task and are reported.

## v03 micro-edits (text only, no claim changes)

1. Renumber Results: 3 external cohorts, 4 benchmark (was 3B),
   5 candidate explanations (was 4). Update all cross-references.
2. Renumber Discussion paragraph anchors sequentially (P-DISC-06/07 gap).
3. Clarify the three HER2ST D-like numbers in one place: anisotropic
   boundary score 0.6084, benchmark comparator D (q_aniso edge) 0.6105,
   pure q_aniso disagreement 0.6144 — state exactly how each is defined
   (score, aggregation, edge set) so a reviewer cannot conflate them.
   If two are the same estimand computed differently, say so explicitly.
4. Trim Discussion benchmark repetition: soft-D exact values appear in
   Results and once in Discussion; the hard-vs-soft mechanism paragraph
   keeps at most two illustrative pairs. Use freed words for a reporting
   checklist (posterior, construction, score input, label set, unit)
   and what evidence would change the conclusion.
5. Compress P-R1-05 supplementary simulation detail to two sentences;
   detail lives in supplement captions.
6. Abstract benchmark sentence: "ranked below MarginMRF soft D" for
   precision.
7. Methods: replace "accepted evidence base" with descriptive wording.

## Figures to render (main)

Style for all: colourblind-safe palette, consistent D/A/P/C colours across
Figs 2–4, panel labels A/B/C…, axis labels with units, n stated in panel
or legend, no winner highlighting, no truncated AUC axes (start ≤0.4 or
full 0–1 where honest), vector PDF + 300 dpi PNG, fonts ≥7 pt at final size.

- **Fig. 1** Conceptual: A schematic spots → posterior source
  (q_init/q_iso/q_aniso) → construction (D/A/P/C formulas) → edge ranking;
  B illustrative simulated field with spot/edge/dataset units labelled.
  Must not imply calibrated probabilities or a trainable network.
- **Fig. 2** Simulation factorial: A edge AUC D/A/P/C by q source;
  B prespecified contrasts with bootstrap CIs; C aggregation effects.
  (HER2ST context panel from old plan moves to Fig. 3; regime panel
  cited as Fig. 2C in v02 must be reconciled — either render it here as
  panel D or fix callout to Fig. 5. Lead preference: regime landscape
  belongs with candidate explanations, Fig. 5D; fix v03 callout.)
- **Fig. 3** HER2ST: A paired aniso vs iso per section (n=8, points +
  connecting lines, no CI); B baselines vs MarginMRF; C D−C and P−D
  sign reversal simulation vs HER2ST; D prevalence heterogeneity
  (mark H1).
- **Fig. 4** External + benchmark: A patient-mean D/A/P/C by cohort with
  patient points; B prespecified contrasts + cross-cohort ranges;
  C aniso−iso by score; D gradient baselines vs constructions;
  E benchmark K=4: BayesSpace/SpaGCN/GraphST hard-label means,
  MarginMRF D and best-gradient reference markers, SpaGCN soft-D as
  distinct open marker with hard→soft connector. Legend must state
  matched-input/fixed-K and the soft/hard asymmetry.
- **Fig. 5** Candidate explanations: A moderator scatter (22 patients,
  post hoc label); B truth-sign/SNR summary; C affinity-mismatch dose
  response with gate-failure annotation; D 13-regime landscape.

## Supplementary figures/tables

- Supp. Fig. 1 tau bias; Supp. Fig. 2 marker/noise robustness;
  Supp. Fig. 3 score-input modes; Supp. Fig. 4 benchmark K=2 cells,
  ARI, undefined-AUC annotation (690:1 partition, n=5/6).
- Table 1 cohorts; Table 2 external absolute AUCs + contrasts.
- Supp. Tables 1–5 per figure_table_plan_v01.csv; Supp. Table 6 full
  24-cell benchmark + ARI/soft-D summaries.
- Tables as CSV + Markdown; no bolding of maxima.

## Legends

One legend file (manuscript/main/figure_legends_v01.md): each legend
states estimand, unit, n, uncertainty shown, and scope limit in ≤120
words. Benchmark legend states the three asymmetries in one sentence.

## Deliverables

- results/figures/main/Fig1…Fig5 (PDF+PNG), supplementary equivalents
- manuscript/main/tables/ (Table1, Table2, SuppTables1–6; CSV+MD)
- manuscript/main/figure_legends_v01.md
- manuscript/main/manuscript_draft_v03.md + claim map v03 (micro-edits only)
- docs/tasks/TASK020_REPORT.md with per-figure source-data mapping,
  callout reconciliation list, and any number discrepancy found
- Tests/manifest/hash verification. v02 untouched.

## Out of scope

Journal selection/formatting, deposition, new analysis, re-rendering
with altered data. If a planned panel lacks source data, report it;
do not fabricate or recompute outcomes.
