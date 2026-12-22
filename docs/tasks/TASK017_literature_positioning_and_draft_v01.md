# TASK017 — literature positioning audit and manuscript draft v01

- Date: 2026-12-21 (Asia/Shanghai)
- Source: lead decision following TASK016 acceptance with corrections.
- Status: writing only. Analysis remains frozen.

## Lead acceptance and corrections to TASK016

TASK016 is accepted. The claim ledger, killed-claim list, reviewer audit, and
provenance checklist become the controlling evidence documents.

Apply these corrections in all drafting:

1. **Title:** replace causal-sounding "determines" with:
   > Transportability of spatial tumour-margin scores depends on
   > boundary-score construction
2. **Score definitions:** D = domain disagreement; A = affinity-weighted
   disagreement; P = tumour-state disagreement; C = D multiplied by the
   absolute marker-field difference. Do not call P a product score.
3. **Anisotropy wording:** the consistent external pattern is for scores
   retaining a domain-disagreement factor (D/A/C), not P. Do not imply that
   only D/A benefit.
4. **Non-independent rows:** the 16 external cohort x label x panel rows
   include aliases and n=1/n=2 rows. They must not be used in the abstract as
   if they were 16 independent confirmations. Lead with OSCC primary,
   CRC primary, and breast S2 patient-level analyses.
5. **Introduction gap:** TASK016 did not audit primary literature. The claim
   that existing work lacks a systematic boundary-score transportability
   evaluation is unverified until Deliverable 1 below is complete.
6. **Results structure:** merge the old Results 4 synthesis into Results 3 or
   keep it as a short synthesis subsection; do not repeat the same evidence
   at full length. Fig2 must not duplicate the HER2ST panel assigned to Fig3.
7. **Abstract:** do not reproduce the limitation laundry list. State the two
   limitations that change interpretation: small/heterogeneous pathology
   cohorts and no published-method benchmark or calibrated probability.
8. **HER2ST units:** say 8 annotated sections. Do not call them 8 patients
   unless the section-to-patient mapping is verified from a primary source.
9. **Ranking language:** several ledger rows marked supported are observed
   descriptive rankings without uncertainty for the ranking itself. Draft
   with "was highest in these patient-mean analyses", not proof language.

## Hard boundaries

- No refits, new outcome analyses, new moderator searches, threshold/proxy
  work, cohort downloads, or package installation.
- No benchmark implementation in this task. Literature audit may assess
  feasibility only.
- Every empirical number in the draft must cite a ledger claim ID in an
  accompanying claim map. Literature statements must cite primary sources in
  the bibliography; reviews may orient but not substitute for method papers.
- Do not invent author names, affiliations, funding, ethics statements, code
  DOI, or data licences. Use explicit placeholders.
- Do not use killed language: learnable GNN/HMRF-GNN, calibrated or
  probabilistic boundary score, pan-cancer generalisation, conserved width,
  immune permeability, clinical association, state of the art, winner.

## Deliverable 1 — primary-literature positioning audit

Create `docs/literature/related_work_audit_v01.csv` and
`docs/literature/related_work_audit_v01.md`.

Cover, at minimum, these families and verify each from the primary paper or
official documentation:

- Tumour-boundary-specific spatial transcriptomics methods, including
  Cottrazm BoundaryDefine and any directly comparable boundary/margin tools
  found by a documented search.
- Representative spatial-domain methods across model families:
  BayesSpace or another MRF/Bayesian method; SpaGCN; STAGATE; GraphST;
  BANKSY or UTAG; one recent neighbourhood/domain method if directly relevant.
- Published spatial-domain benchmark papers, including their estimands
  (ARI/NMI/domain recovery versus edge-boundary ranking).
- Source papers for HER2ST, OSCC, CRC, and breast cohorts.
- MRF/mean-field and anisotropic coupling references needed for Methods.

CSV columns:

`citation_key, authors, year, title, venue, doi_or_url, method_family,
inputs, output, boundary_estimand, evaluation_labels, evaluation_metric,
cohorts, code_availability, licence, benchmark_feasibility,
relation_to_marginmrf, verified_from_primary_source`

The markdown audit must answer:

1. Which prior methods output a boundary/margin score rather than domains?
2. Which evaluate against pathology-derived boundary edges?
3. Which vary score construction while holding the domain posterior fixed?
4. What exact gap remains, stated without "first" unless the search supports
   it and the search strategy is reported?
5. Which published methods could be benchmarked later using only existing
   local data, what inputs they require, and what installation/licence
   blockers exist? Feasibility only; do not run them.

Record search date, databases/sources searched, and query strings.

## Deliverable 2 — manuscript draft v01

Create `manuscript/main/manuscript_draft_v01.md` with:

- Revised title.
- Abstract, maximum 220 words.
- Introduction, maximum 900 words, using only audited literature claims.
- Results in four main subsections:
  1. Factorial decomposition in aligned simulation.
  2. Simulation ordering does not transport to HER2ST.
  3. External cohorts: cohort-dependent rankings, baselines, and the
     D/A/C-versus-P anisotropy pattern.
  4. Candidate explanations tested and not confirmed.
- Discussion, maximum 1,200 words.
- Methods covering simulator, fixed encoder, KMeans initialization,
  affinity, mean-field MRF, anisotropic weights, D/A/P/C formulas, graphs,
  preprocessing, panels, cohorts, labels, evaluation, statistics, and
  reproducibility. Equations must match code/configs.
- Data/code availability and limitations with placeholders where unresolved.
- Figure/table callouts using TASK016 plan, corrected so Fig2 contains
  simulation only and Fig3 contains HER2ST.

Create `manuscript/main/manuscript_claim_map_v01.csv` with columns:

`draft_section, sentence_or_paragraph_id, claim_ids, literature_keys,
exact_numbers_used, source_files`

Every empirical paragraph must appear in the claim map. Paragraph IDs must be
inserted as HTML comments in the draft so lead review can trace them without
polluting the prose.

Create `manuscript/main/references_v01.bib` containing only verified
references used in the draft. No fabricated DOI, volume, pages, or licence.

## Deliverable 3 — draft self-audit

Create `reports/manuscript_draft_v01/RUN_REPORT.md` reporting:

- Word counts by section.
- Claim-map coverage and any unmapped empirical paragraph.
- Literature search strategy and unresolved bibliographic items.
- Search of the draft for killed terms and unscoped C claims.
- Remaining placeholders and provenance gaps.
- Files changed, tests run, manifest append and hash verification.

Append new files to `results/OUTPUT_MANIFEST.csv` without altering old rows.
Run the full test suite. Do not modify TASK016 deliverables; corrections are
implemented in the new draft and noted in the report.

## Acceptance criteria

- Introduction gap claim is supported by the literature audit or weakened.
- Abstract leads with independent patient-level cohorts, not alias rows.
- No empirical number lacks a ledger claim ID.
- No literature claim lacks a verified primary source.
- Methods equations and graph definitions match implementation.
- The draft reads as a transportability audit, not a winner/mechanism paper.
