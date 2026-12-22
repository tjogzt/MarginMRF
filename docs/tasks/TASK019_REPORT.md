# TASK019 — manuscript v02 integrating the published-method benchmark and editorial corrections (RUN_REPORT)

- Date: 2026-12-22 (Asia/Shanghai)
- Task: `docs/tasks/TASK019_manuscript_v02.md`
- Status: **completed**; writing, claim-map update, bibliography completion and verification only. No new analysis, no figure rendering (separate task after v02 text approval).
- Model / harness: session switched models during execution (DeepSeek Flash, DeepSeek V4 Pro, balanced-model, Hy4Flash); DSH 0.3.0-rc.4; permission preset danger-full-access (standing prior waiver).
- Git: workspace is not a git repository (`fatal: not a git repository`); no commit or push was attempted.

## 中文摘要

按 TASK019 完成 manuscript v02：将 TASK018 Stage B 的 matched-input, fixed-K benchmark 以新 Results 3B 小节整合进第 3 部分内部，Fig. 4 新增 K=4 benchmark panel 规格与调用，K=2、ARI、完整 24-cell 表及 690:1 分区导致的唯一 undefined AUC 细节归入补充；同时落实 9 项编辑修正。叙事遵循三处不对称（soft vs hard、marker-informed vs unsupervised、matched-input fixed-K），把 SpaGCN 同一 posterior 的精确 soft-D 数值写入主文，并明确不作任何方法优劣宣言。数字纠正已落实：SpaGCN CRC K=4 对 D 的 95% bootstrap CI 上限按 RUN_REPORT 与 BASE-07 取 **+0.1037**（转述的 +0.1137 为误记，v02 全文不含 +0.1137）。全文 65 段与 claim map 1:1 对应，55 个含数值段落的每个数字均可追溯；93 项 pytest 全部通过。

## 1. Deliverables

| File | Content |
|---|---|
| `manuscript/main/manuscript_draft_v02.md` | v02 manuscript (65 paragraph anchors) |
| `manuscript/main/manuscript_claim_map_v02.csv` | 65 rows, 1:1 paragraph coverage; every numeric token reproduced |
| `manuscript/main/references_v02.bib` | 25 entries; 11 page ranges completed from Crossref primary records |
| `docs/tasks/TASK019_REPORT.md` | this report |
| `reports/TASK019_manuscript_v02/v02_edits.json` | audited paragraph-level edit manifest used to derive v02 from v01 |
| `reports/TASK019_manuscript_v02/crossref_query_log_v01.csv` | 11 DOI metadata queries (HTTP 200) |
| `reports/TASK019_manuscript_v02/validation_summary_v02.json` | deterministic validation receipt |
| `reports/TASK019_manuscript_v02/pytest_stdout_v01.txt` / `pytest_stderr_v01.txt` | full suite output (stderr empty) |
| `scripts/64_build_draft_v02.py` … `scripts/68_append_manifest_draft_v02.py` | reproducible generation, bibliography, claim map, audit, manifest append |
| `tests/91_test_manuscript_v02.py` | 9 v02 acceptance tests |

Protected v01 draft SHA-256 unchanged: `65824c7fb8b6d314a3ad2855135b50da102baef121d024ea4b6b40fa926970df`. All seven TASK016 protected files remain byte-identical.

## 2. Corrections checklist (items 1–9, all mandatory)

| # | Required correction | Status | Evidence in v02 |
|---|---|---|---|
| 1 | Delete unsupported abstract opener "often treated as if interchangeable" | done | `P-ABS-01` opens with the posterior/score mapping definition |
| 2 | Define q_aniso and D/A/C briefly in abstract | done | `P-ABS-01`: "q_aniso (mean-field Markov random field with anisotropic neighbour coupling)"; D, A, P, C defined in one sentence |
| 3 | State primary-label cross-cohort ranges rest on OSCC + CRC only | done | `P-ABS-01`, `P-R3-03`, `P-R3-05`, `P-DISC-01` all state OSCC primary and CRC primary only (breast primary n=1 excluded) |
| 4 | Foreground noisy true field in simulation vs marker score in cohorts | done | `P-ABS-01`, `P-R1-01`, `P-R2-01`, `P-DISC-01`, `P-METH-02`, `P-METH-10`; explicitly states transport mixes score-input and construction changes |
| 5 | Remove internal codes/paths from prose | done | audit finds 0 hits for `TASKxxx`, `EXPxxx`, `docs/`, `configs/`, `results/`, `scripts/` in prose |
| 6 | Methods encoder matches code | done | `P-METH-09`: X is spots × genes; standardized columns; `H=U[:, :6] * S[:6]`; each column divided by its standard deviation |
| 7 | Move alias-inclusive 12-group/16-row summaries to supplement | done | `P-R3-01`, `P-R3-04`, `P-DISC-03`; main Results keeps the three patient-level analyses |
| 8 | Discussion expanded to 900–1,200 words | done | 1,185 words (from 490 in v01); adds benchmark asymmetries, hard-vs-soft mechanism, marker coupling, reporting recommendations and what would change the conclusion |
| 9 | Bibliography page ranges/article numbers completed from primary records | done | 11 Crossref DOI records (HTTP 200), all with `start-end` page ranges; among the 25 entries, the remaining 10 are preprints or already carry complete article numbers |

## 3. Benchmark integration and narrative discipline

- Placement: new Results subsection `3B` inside section 3, so Fig. 4 carries the new panel; Fig. 4E callout added in `P-R3B-02`, Fig. 4 panel spec in `P-METH-22`; `Supplementary Fig. 4` = K=2 cells, ARI and undefined-AUC failure detail; full 24-cell table and ARI summary in Supplementary Table 6.
- Three asymmetries stated explicitly in `P-R3B-01`, `P-DISC-05`, `P-DISC-09`, `P-DISC-10` and `P-LIM-02`: soft vs hard score (tie-limited hard-label AUC), marker-informed q vs unsupervised benchmark methods, matched-input fixed-K adaptations (not native pipelines).
- Exact SpaGCN soft-D values in main text (`P-R3B-03`, `P-DISC-05`), from `results/metrics/EXP016_softd_summary_v01.csv`: HER2ST K=4 hard 0.5914 → soft 0.6233 (D 0.6105); CRC K=4 hard 0.6496 → soft 0.6888 (D 0.6031); breast S2 K=4 hard 0.5362 → soft 0.5721 (D 0.5735); OSCC K=4 hard 0.5596 → soft 0.5953 (D 0.6565). K=2 soft values 0.5305 / 0.6037 / 0.5025 / 0.6457 appear in `P-R3B-03` with full K=2 cells in the supplement.
- Allowed summary only: 23/24 hard-partition cells below soft D (sole positive point estimate SpaGCN CRC K=4 +0.0464 [−0.0109, +0.1037]); frozen best-gradient baselines higher in CRC and breast S2; SpaGCN soft D narrowed or reversed the gap in HER2ST and CRC. No superiority or winner claim appears anywhere in v02 (0 literal occurrences).
- One undefined AUC (BayesSpace K=2 CRC 690:1 partition) reported without imputation in `P-R3B-01`, `P-DISC-05`, `P-LIM-02`.
- Abstract carries one compressed benchmark sentence with the soft/hard caveat; Limitations deletes "no published-method benchmark" and replaces it with the matched-input/fixed-K/three-method scope and asymmetries.

## 4. CI discrepancy note (lead correction)

The lead relay quoted the SpaGCN CRC K=4 bootstrap CI upper bound as **+0.1137**. `experiments/EXP016_published_benchmark/RUN_REPORT.md` (section 4 K=4 table, prose lines 15 and 117) and `manuscript/main/claim_evidence_ledger_addendum_v01.csv` (BASE-07) both give **+0.1037** (full interval −0.0109 to +0.1037). The v02 manuscript uses **+0.1037** exclusively and the audit asserts `+0.1037` present / `+0.1137` absent. The discrepancy is recorded here as requested.

## 5. Word counts

Counting rule: HTML comments and Markdown headings removed, emphasis stripped, whitespace tokenization; in-text citations and numbers retained.

| Section | v02 words | Cap / target |
|---|---:|---|
| Abstract | 262 | ≤ 300 (applied; journal not yet chosen) |
| Introduction | 615 | ≤ 900 |
| Results (all subsections) | 2,306 | — |
| Discussion | 1,185 | 900–1,200 (mandatory) |
| Methods | 2,291 | — |
| Data and code availability | 107 | — |
| Limitations | 242 | — |

## 6. Crossref query log (correction 9)

User approved read-only Crossref bibliographic metadata queries on 2026-12-22. Direct `web_fetch` / `web_search` / `curl` timed out (no route to api.crossref.org); the system-configured local HTTP proxy `127.0.0.1:10808` was used for the same approved read-only endpoint. All 11 queries returned HTTP 200; URL, timestamp, status and returned page range are in `reports/TASK019_manuscript_v02/crossref_query_log_v01.csv`. No datasets were downloaded and no packages were installed.

## 7. Tests, manifest and hash verification

- `python3 scripts/64_build_draft_v02.py` → 65 paragraphs.
- `python3 scripts/65_build_references_v02.py` → 11 page ranges updated, query log copied.
- `python3 scripts/66_build_claim_map_v02.py` → 65 claim-map rows, 25 literature keys.
- `python3 scripts/67_audit_draft_v02.py` → validation receipt written; all assertions passed (65/65 paragraph and numeric-token match, 83 claim IDs resolved against the 98 combined ledger claims, 0 banned terms, 0 internal codes/paths).
- `python3 -m pytest -q` → **93 passed, 111 warnings** (pre-existing warnings only; stderr empty).
- `python3 scripts/68_append_manifest_draft_v02.py` → appended TASK019 rows to `results/OUTPUT_MANIFEST.csv` without rewriting the 358-row prefix.
- Deterministic hashes (see `validation_summary_v02.json`): draft v02 `2f8277904d086c7324d25ad147b9fcbd385e613e277da862952e48a2cf0bf506`; claim map v02 `e5c33cfb588da9c1796549c38d4254278dacb7a96e4a60f0e0ae6cfa2c7c93b9`; references v02 `a69449094ef1b8075482b0f6bb43786091d45b46ff83849636066bcb1c6f13d4`.

## 8. Unresolved placeholders and deviations

- Explicit `[PLACEHOLDER: ...]` tokens remain in `P-AVAIL-01` and `P-AVAIL-02` for processed-data archive DOI, OSCC Figshare licence, public repository URL/archived DOI and code licence; no availability is asserted.
- Target journal is not chosen; abstract cap of 300 words was applied per TASK019 rather than a journal-specific limit.
- Figure rendering, journal selection/formatting, code/data deposition and any new analysis are out of scope and were not performed.
- No blocking condition prevents v02 text review.
