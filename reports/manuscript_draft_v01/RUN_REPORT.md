# TASK017 RUN REPORT — literature positioning audit and manuscript draft v01

- **Date:** 2026-12-21 (Asia/Shanghai)
- **Task:** `docs/tasks/TASK017_literature_positioning_and_draft_v01.md`
- **Stage:** writing-only; accepted TASK016 evidence is controlling; analysis remains frozen.
- **Model / harness:** DeepSeek Flash (session model), DSH 0.3.0-rc.4, permission preset danger-full-access.

## What was done

1. Completed a targeted primary-literature positioning audit in `docs/literature/related_work_audit_v01.csv` (25 verified records) and `related_work_audit_v01.md`; the full search-dated query/provenance log is `related_work_search_log_v01.csv` (62 rows).
2. Wrote `manuscript/main/manuscript_draft_v01.md` under the accepted corrections, with 58 paragraph anchors, four Results subsections and corrected Fig. 2 / Fig. 3 callouts.
3. Wrote `manuscript/main/manuscript_claim_map_v01.csv` (58 rows, one per paragraph), `references_v01.bib` (25 references), `reference_metadata_v01.json`, and `validation_summary_v01.json`.
4. Appended TASK017 outputs to `results/OUTPUT_MANIFEST.csv` (211 → 228 rows; old 211-row prefix preserved, prefix SHA-256 `ee97f414a92f2f129920b099d479c98c311aa79a0dfcc8f810a408248b02d506`).

No refits, new outcome analyses, new moderator searches, threshold/proxy work, cohort downloads, benchmark implementation or package installations were performed.

## Word counts (prose words; HTML comments and headings excluded)

| Section | Words | Cap |
|---|---:|---:|
| Abstract | 194 | 220 |
| Introduction | 606 | 900 |
| Results (all four subsections) | 1891 | — |
| Discussion | 490 | 1200 |
| Methods | 1986 | — |
| Data and code availability | 107 | — |
| Limitations | 180 | — |

Margins to the three caps: Abstract 26 words; Introduction 294; Discussion 710. The counting rule removes headings and HTML comments and strips Markdown emphasis before whitespace tokenization; it retains in-text citations and numbers. `validation_summary_v01.json` records the same counts and the deterministic draft SHA-256.

## Claim-map coverage and empirical traceability

- **Coverage:** 58 draft paragraph IDs / 58 claim-map rows, 1:1 and in draft order; 0 unmapped paragraphs. Every paragraph is present in `manuscript_claim_map_v01.csv` with `claim_ids`, `literature_keys`, `exact_numbers_used` and `source_files`.
- **Ledger coverage:** 76 of 91 ledger claim IDs are cited in the draft; the 15 not cited remain in the ledger (ABS-04, ABS-08, CBEST-03, POSTHOC-01–03, QINIT-04, SIM-02, SIM-07, TAU-02, WORD-03–06, WORD-08). No unknown claim ID or unknown literature key occurs.
- **Empirical numbers:** 51 paragraphs contain numeric tokens and every numeric token is reproduced in `exact_numbers_used`. There is no empirical numeric paragraph without a ledger claim ID. One Discussion paragraph (P-DISC-02) contains numeric citation years only; it is literature-only and has 8 resolved literature keys (`numeric_without_claim_empirical = []`, recorded in `validation_summary_v01.json`).
- **Wording traceability:** no claim IDs leaked into prose; the prose is linked to evidence through paragraph HTML comments plus the claim map. Every reference in the map resolves to one of the 25 entries in `references_v01.bib`; every bib key is used in the map.
- **Design constants** (for example spacing, k, seeds, model hyperparameters) are mapped to the relevant config/source files in the map column; they are method settings, not empirical outcome numbers. They are taken from `configs/EXP008–EXP015` and source code.

## Literature search strategy and unresolved items

- **Search date:** 2026-12-21. Sources: Europe PMC REST/NCBI PMC full-text BioC JSON; OpenAlex Works API; Crossref DOI metadata; Nature Portfolio and PLOS pages; bioRxiv/Europe PMC preprints; official Bioconductor documentation and official GitHub repositories. `web_search` was used only for candidate discovery and was followed by primary-source checking.
- **Log:** 62 rows in `related_work_search_log_v01.csv` (46 discovery queries plus 16 source/verification rows), including query strings and outcomes. The search was targeted, not a PRISMA/PRISMA-style systematic review.
- **Audit set:** 25 records. Verification: 7 `yes_fulltext`, 12 `yes_abstract`, 6 `yes_metadata`. Boundary/margin work includes Cottrazm BoundaryDefine, TUSCAN, Synora, SPIAT and stLVG; domain methods include BayesSpace, SpaGCN, STAGATE, GraphST, BANKSY, CellCharter and NicheCompass; benchmarks include Kang 2025, Hu 2024 and the 2026 Descoeudres preprint; cohort sources and MRF/mean-field references are included.
- **Gap statement:** the audit supports only the narrow sentence that, within these sources and queries, we did not identify a study that fixes a domain posterior, systematically varies an edge-level boundary-score construction, and evaluates transportability across aligned simulation and pathology-labelled cohorts. It explicitly rejects 'prior work ignores boundaries' and makes no priority/'first' claim.
- **Unresolved bibliographic items:** Synora is a preprint verified at abstract level with no code repository located; Descoeudres is a preprint verified at abstract level; Hu 2024 code availability was not extracted; article licences were not verified for BayesSpace, CellCharter, Wu et al. and the historical MRF references. All are recorded as unverified rather than guessed in the CSV/audit.
- **Search limits:** no Scopus/Web of Science/Embase or systematic hand-search; English-dominant search; alternative terminology (e.g. tumour–stroma interface, invasive front) could surface additional work. No benchmark result is claimed from this audit.

## Killed-term and C-scope scan

- Zero hits in the draft for: `learnable GNN`, `HMRF-GNN`, `probabilistic boundary score`, `calibrated boundary score`, `pan-cancer`, `conserved width`, `conserved boundary width`, `immune permeability`, `clinical association`, `state of the art`, `winner`, `determines`, `C was never`, `never best`.
- `calibrated`/`calibration` occurs only in negative limitation statements (no probability calibration was done; boundary scores are heuristic rankings), never as a positive property claim. `immune` occurs only in the limitation phrase 'immune-cell measurements' (no immune measurement analysed). The word `first` is used only for 'first five factors' and 'patient-first' and an enumerated limitation; no priority-first claim is made.
- Unscoped C statements are absent. The scoped statements are present: C was not the highest-scoring construction in the three main patient-level analyses, and CRC S1 is the explicit exception where C was highest among D/A/P/C (while baselines remained higher).
- Corrections were applied in the new draft, not by altering TASK016 deliverables: title; P as tumour-state disagreement and C as D×clipped marker-field difference; D/A/C-versus-P anisotropy wording; 16-row alias/n=1/n=2 caveat with OSCC-primary/CRC-primary/breast-S2 as main evidence; narrow gap; four Results; simulation-only Fig. 2 with HER2ST in Fig. 3; two Abstract limitations; 8 annotated HER2ST sections (no 8-patient statement); highest-in-these-analyses ranking language.

## Placeholders and remaining provenance gaps

- `[PLACEHOLDER: processed-data archive DOI, exact data licence for the OSCC Figshare record, and a reusable public repository remain unresolved.]`
- `[PLACEHOLDER: public repository URL, archived DOI and code licence must be supplied before submission; do not assert availability until deposited.]`
- Inherited from TASK016: no published-method benchmark, no boundary-probability calibration, no boundary-width ground truth, no formal multiplicity correction for exploratory moderator p values, no independent patient-level HER2ST section→patient mapping re-audit.
- The draft explicitly states that HER2ST is reported as 8 annotated sections and that the sign convention/labels are annotation-derived spot-label changes, not independent pathologist boundary line annotations.

## Files changed and manifest

New files: `docs/literature/related_work_audit_v01.csv`, `related_work_audit_v01.md`, `related_work_search_log_v01.csv`; `manuscript/main/manuscript_draft_v01.md`, `manuscript_claim_map_v01.csv`, `references_v01.bib`; `reports/manuscript_draft_v01/RUN_REPORT.md`, `validation_summary_v01.json`, `reference_metadata_v01.json`; scripts `44_build_literature_audit_tables.py` through `48_append_manifest_draft_v01.py`; test file `tests/90_test_literature_draft_v01.py`; pytest stdout/stderr logs. Only `results/OUTPUT_MANIFEST.csv` was appended.

After append: manifest 228 rows; 17 TASK017 rows; all manifest SHA-256 hashes verify; pre-append 211-row prefix byte-identical (SHA-256 as above). TASK016 ledger/architecture/figure plan/reviewer audit/provenance checklist and the protected old outline/reviewer log hashes are unchanged.

## Tests and exact commands

Commands run (from repository root):

```
python3 scripts/44_build_literature_audit_tables.py
python3 scripts/45_build_claim_map_v01.py
python3 scripts/46_build_references_v01.py
python3 scripts/47_audit_draft_v01.py
python3 -m pytest -q
python3 scripts/48_append_manifest_draft_v01.py
python3 -m pytest -q
```

Full suite after manifest append: **73 passed, 111 warnings** (64 pre-existing + 9 TASK017 tests). TASK017 checks: audit schema/coverage, five audit answers, draft structure and word caps, claim-map/numeric traceability, corrections/killed language, Methods equations, bibliography/metadata, report/protected hashes and manifest hashes. Pytest stdout is in `pytest_stdout_v01.txt`; stderr is empty.

## Deviations and blockers

- Local histology images are absent and no relevant method packages beyond the pre-installed ones were used; benchmark feasibility is documented without running any benchmark.
- Internet use was confined to public literature metadata/pages and official documentation explicitly approved for TASK017; no datasets were downloaded and no software installed.
- No blocking condition prevents the writing/audit deliverables. The placeholders above are unresolved submission provenance, not hidden assumptions.
