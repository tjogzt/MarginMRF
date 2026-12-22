# TASK016 — writing transition: claim-evidence audit and manuscript architecture

- Date: 2026-12-21 (Asia/Shanghai)
- Source: lead decision following TASK015 acceptance.
- Status: analysis freeze. This task compiles and audits existing evidence only.

## Lead decision entering this task

TASK015 is accepted. The prespecified affinity-mismatch gate failed because
P-D decreased only from 0.1959 to 0.1678 and never crossed zero. No proxy is
frozen, the 22 external patients are not rechecked, delta is not extended, and
no confirmation cohort is downloaded.

The project therefore moves to writing under the fixed conclusion:

> External heterogeneity is real; C was never the best construction in the
> HER2ST/external evaluations; anisotropic coupling mainly helps D/A; and the
> P failure mode was not reproduced by the TASK015 simulation.

The old manuscript outline is superseded. In particular, do not carry forward
claims of conserved boundary width, immune permeability, clinical association,
pan-cancer generalisation, a learnable GNN, or calibrated margin probability
unless the audit finds direct evidence for them.

Working title for audit purposes:

> Boundary-score construction determines the transportability of spatial
> tumour-margin inference

Working thesis to test against the evidence, not assume:

> MarginMRF decomposes tumour-margin inference into domain posterior source
> (q_init/q_iso/q_aniso) and boundary-score construction (D/A/P/C).
> Anisotropic coupling gives the most consistent improvement for
> disagreement-based scores, whereas affinity-state and product constructions
> that dominate aligned simulations do not transport uniformly across
> pathology-labelled cohorts. No single construction is universally optimal.

## Hard boundaries

- No model refits.
- No new outcome analyses, subgroup searches, moderator searches, thresholds,
  score variants, hyperparameter changes, or cohort downloads.
- Arithmetic needed only to transcribe or reconcile already reported values is
  allowed; every number must trace to an existing report or metrics file.
- Do not select a winner, rank redesign candidates, or claim Nature Methods
  readiness.
- Keep patient, section, dataset, and edge units distinct. Breast primary/S1
  (n=1 patient) and S3 (n=2) must not be presented as cohort-level evidence.
- Label post-hoc descriptive results as post-hoc wherever they appear.

## Deliverable 1 — claim-evidence ledger

Create `manuscript/main/claim_evidence_ledger_v01.csv` with columns:

`claim_id, claim, claim_type, status, evidence_exp, source_file, estimand,
n_units, unit_type, effect, uncertainty, scope, allowed_wording,
forbidden_wording, figure_or_table`

`status` must be one of: `supported`, `descriptive_only`, `unsupported`,
`killed`.

Audit at least these claim families:

1. Anisotropic versus isotropic coupling for D, A, P, and C separately, in
   simulation, HER2ST, and each external cohort/label set.
2. D/A/P/C absolute performance and prespecified contrasts by cohort.
3. The scoped claim that C was never best in HER2ST/external evaluations.
4. Comparisons with marker-gradient and m-field-gradient baselines, including
   where baselines beat all D/A/P/C constructions.
5. HER2ST pilot and baseline results, with section/patient units explicit.
6. Simulation factorial results: q source, score construction, aggregation,
   and estimand dependence.
7. Tau estimation/recovery and any boundary-width claim.
8. Score-input construction: oracle, marker, PC1, and selected-PC results.
9. Marker-panel robustness and HER2ST panel sensitivity, including ERBB2.
10. EXP009 transportability regimes, especially domain alignment/independence.
11. EXP013 moderator results and the failed score-AUC moderator hypothesis.
12. EXP014 tau/SNR/label-variant findings, including the ceiling limitation of
    band-exclusion variants.
13. EXP015 affinity-mismatch dose response and failed gate.
14. Post-hoc affinity-range cohort summaries.
15. q_init behaviour and aggregation choice.
16. Any use of the words probabilistic, calibrated, GNN, pan-cancer,
    conserved, permeability, clinical, generalisation, or state of the art.

For every supported or descriptive claim, give exact source file and scope.
For unsupported/killed claims, state what evidence is missing or contrary.

## Deliverable 2 — manuscript architecture

Create `manuscript/main/manuscript_architecture_v01.md` containing:

- Working title and one-sentence thesis, revised if the ledger requires it.
- Abstract skeleton: problem, decomposition, data, principal findings,
  limitation. Numbers only from the ledger.
- Introduction logic: boundary estimand problem, domain inference versus
  boundary-score construction, and the specific gap MarginMRF addresses.
- Four or five Results subsections. For each: question, evidence, figure/table,
  allowed conclusion, and explicit non-claim.
- Discussion structure: interpretation, failure modes, label-geometry limits,
  simulation-to-real gap, and what would be required for confirmation.
- Methods checklist mapped to source files/configs.
- A short positioning paragraph distinguishing writing to a high standard
  from claiming readiness for any named journal.

Do not draft the full manuscript in this task.

## Deliverable 3 — figure and table plan

Create `manuscript/main/figure_table_plan_v01.csv` with columns:

`item_id, main_or_supplementary, question, panels, source_data_files,
existing_figure_files, new_plot_needed, unit_type, claim_ids, risk_or_limit`

Plan at most five main figures. Reuse existing figures/source data where they
match the final claims. Mark any panel that would require new outcome analysis
as out of scope rather than silently assuming it.

## Deliverable 4 — reviewer-attack audit

Create `manuscript/main/reviewer_attack_audit_v01.md`. Address at least:

- No benchmark against published spatial-domain methods.
- Fixed smoothing encoder/KMeans prototype versus HMRF-GNN wording.
- K=4 and fixed hyperparameters: provenance and sensitivity evidence.
- Marker-panel dependence and cancer-specific biology.
- Heterogeneous pathology labels and multiple label sets.
- Small patient numbers and section-versus-patient inference.
- Edge AUC/AUPRC estimand and boundary prevalence.
- Absence of probability calibration.
- Tau bias and width interpretation.
- Simulation realism and the unreproduced P failure mode.
- No wet-lab, clinical-outcome, or prospective validation.
- Code, data, licence, and reproducibility availability.

For each attack: severity, existing defence, missing evidence, and whether it
is a writing fix, supplementary-analysis candidate for lead approval, or a
hard limitation to state.

## Deliverable 5 — methods provenance checklist

Create `manuscript/main/methods_provenance_checklist_v01.csv` with columns:

`item, source_file, status, missing_information, manuscript_section`

Cover model equations/implementation, encoder, graph construction,
anisotropic weights, affinity definition, D/A/P/C formulas, aggregation,
preprocessing, marker panels, cohorts, patient/section counts, label
crosswalks, evaluation edges, statistics/uncertainty, multiplicity, seeds,
software versions, data accessions/licences, and code availability.

## Report and verification

- Create `reports/writing_audit_v01/RUN_REPORT.md` with Chinese summary,
  files changed, claim-status counts, principal killed claims, unresolved
  provenance gaps, and exact commands used.
- Append new deliverables to `results/OUTPUT_MANIFEST.csv`; do not alter old
  rows. Verify SHA-256 values.
- Run the existing test suite even though no scientific code should change.
- Do not modify prior experiment outputs, manuscript outline, or reviewer
  attack log in this task; superseding documents are the deliverables above.

## Acceptance criteria

- Every manuscript-level claim in the architecture maps to ledger claim IDs.
- No unsupported claim is used in the title, thesis, abstract skeleton, or
  Results conclusions.
- All numbers trace to existing files; units and label sets are explicit.
- The audit states plainly which high-tier method claims are not currently
  supported.
