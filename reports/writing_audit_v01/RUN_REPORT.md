# TASK016 writing claim–evidence audit — RUN REPORT

- Date: 2026-12-21 (Asia/Shanghai)
- Task: docs/tasks/TASK016_writing_claim_evidence_audit.md
- Status: COMPLETE — evidence audit + manuscript architecture; no refits, no new outcome analyses, no new moderator search, no cohort downloads.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5. Permission preset: danger-full-access (standing waiver). Python 3.12.7; pandas 2.3.3.
- Git: workspace is not a git repository; no commit/push.
- Inputs: existing accepted reports, metrics, configs, protocols and dataset registry only. No result files were recomputed or overwritten.

## 0. 中文摘要

TASK016 完成，只做证据审计，不做新分析。交付 5 份写作审计文档：claim-evidence ledger 91 条 claim（supported 41 / descriptive_only 31 / killed 17 / unsupported 2），manuscript architecture（标题、thesis、abstract skeleton、5 个 Results 小节、Discussion、Methods 检查表、期刊 readiness 定位段），figure/table plan（5 个 main figures、2 个 main tables、3 个 supplementary figures、5 个 supplementary tables），reviewer-attack audit（12 项强制攻击，1 Critical、9 High、2 Medium），以及 42 行 methods provenance checklist（documented 25、partial 8、missing 5、documented_code_only 4）。

**审计结论：** 新标题 **Boundary-score construction determines the transportability of spatial tumour-margin inference** 可成立，但只能写成带范围的 transportability audit，不能写成 winner / mechanism / validation 论文。Ledger 明确杀掉的旧主张包括：probabilistic/calibrated boundary score [WORD-02]、learnable HMRF-GNN [WORD-01]、pan-cancer generalisation [WORD-03]、conserved boundary width [WORD-04; TAU-06]、immune permeability [WORD-05]、clinical association [WORD-06]、state of the art [WORD-07]，以及不受限的“C never best across all external analyses” [CBEST-02]；C 只在 primary/S2 external 主分析与 HER2ST means 的限定范围下 not top [CBEST-01]，CRC S1 是明确例外 [ABS-06]。

**主要未解决 provenance gap：** 无 multiplicity correction、无 probability calibration [WORD-02]、无 boundary-width ground truth、无 published spatial-domain method benchmark [WORD-07]、无 public code repository/licence（本地 workspace、无 git、requirements 未 pin）。另外 partial gaps：model 内 k6 与外部 hex evaluation graph 的区别需说明、HER2ST 8 annotated section→patient mapping 未独立重审、OSCC Figshare data licence UNVERIFIED、human ethics/consent 未独立重审。以上都写入 reviewer attack audit，不得在 writing 中掩盖。

**Boundary compliance：** no refit、no new outcome、no new moderator search、no new downloads；旧 outline 和旧 reviewer attack log 未改（their hashes re-verified）；所有 manuscript-level claim 可映射到 ledger claim IDs。不建议把当前证据写成任何 named journal readiness，尤其是 Nature Methods readiness。

## 1. Files created / changed

Created (all new):
- manuscript/main/claim_evidence_ledger_v01.csv (91 claims)
- manuscript/main/manuscript_architecture_v01.md
- manuscript/main/figure_table_plan_v01.csv (15 items: 5 main figs, 2 main tables, 3 supp figs, 5 supp tables)
- manuscript/main/reviewer_attack_audit_v01.md
- manuscript/main/methods_provenance_checklist_v01.csv (42 rows)
- reports/writing_audit_v01/RUN_REPORT.md (this report)
- scripts/41_build_benchmark_claim_ledger.py (ledger builder, existing evidence only)
- scripts/42_build_benchmark_figure_table_plan.py (figure/table plan builder)
- scripts/43_build_benchmark_methods_provenance.py (methods checklist builder)
- tests/89_test_writing_claim_audit.py (audit-integrity tests)
- reports/writing_audit_v01/pytest_stdout_v01.txt; reports/writing_audit_v01/pytest_stderr_v01.txt

The only modified existing file is an append-only update of results/OUTPUT_MANIFEST.csv (new deliverable rows only; original 198 rows preserved). No old manuscript outline, reviewer attack log, experiment output, config, or metrics file was edited.

## 2. Claim ledger summary

Status counts: supported 41; descriptive_only 31; killed 17; unsupported 2. Claim-type counts: aniso_vs_iso 10; simulation_factorial 9; absolute_performance 9; killed_language 8; simulation_moderator 7; affinity_mismatch 6; tau_estimation 5; moderator 5; q_source 5; her2st_pilot 4; baseline_comparison 4; panel_robustness 4; transportability 4; scope_claim 3; posthoc_descriptive 3; score_input_construction 3; width_claim 2.

Principal killed claims (full wording and source in ledger):
- WORD-01: learnable GNN / HMRF-GNN — 01_marginmrf_mean_field_model.py is fixed SVD6 + k6 smoothing + KMeans4 + mean-field messages; no trainable weights.
- WORD-02: probabilistic/calibrated boundary probability — boundary_prob/Boundary scores are heuristic rankings; no calibration analysis.
- WORD-03: pan-cancer generalisation — 3 external cohorts, 22 patients + 8 HER2ST sections; all primary-label contrast ranges span zero.
- WORD-04 / TAU-06: conserved boundary width — tau estimators biased/spacing-dependent, no width ground truth.
- WORD-05: immune permeability — not measured.
- WORD-06: clinical association — no clinical endpoint analysed.
- WORD-07: state of the art — no published spatial-domain method benchmark.
- WORD-08: winner/causal mechanism/clinical translation.
- CBEST-02: unrestricted claim that C was never best in external evaluations — CRC S1 C 0.6874 is top among D/A/P/C (though gradient baselines 0.7391/0.7412 still higher).
- EXP14-06: structural mixed-band-exclusion mechanism — band variants show AUC ceiling (206/360 band100 and 357/360 band200 datasets with any D/P/A/C AUC=1; 180 band200 P−D ties at 0).
- EXP15-06: affinity mismatch confirmed — EXP014 truth-sign P−D mean +0.231 with 350/360 positive; EXP015 P−D 0.1959→0.1678 but 0/24 cell means negative and gate failed.
- MOD-05: score-AUC moderator — pooled rho −0.072 (p=.751) vs P−D; −0.313 (p=.156) vs D−C.
- PANEL-04: ERBB2-driven claim — ERBB2-only comparison not run; sensitivity effects small/numerical.
- QINIT-05: universal q_aniso posterior source — q_init higher for CRC primary C/P.
- SCORE-03: external score-input transportability — external used marker scores only; no external oracle/pc1/pc_selected comparison.
- TAU-07: calibrated physical boundary-width estimate — no independent width gold standard.

Supported/descriptive highlights used by architecture (all with ledger IDs):
- Simulation edge-level q_aniso ordering P .9593 > C .8268 > A .7796 > D .6948; aniso−iso D +.0985, A +.0252, P −.0024, C +.0357 [SIM-01; ANISO-01–04].
- Simulation ordering does not transport to HER2ST (D .6105, A .6155, P .5638, C .5890; D−C +.0215 vs −.1320; P−D −.0467 vs +.2646) [ANISO-06; SIM-05].
- External primary OSCC: A .6597/D .6565 > C .6271 > P .5735; CRC primary P .7055 > C .6820; breast S2 P .6501; all primary-label cross-cohort contrast ranges span zero [ABS-01–03; ABS-05; ABS-09].
- External q_aniso−q_iso positive for D/A/C in all three primary-label cohorts; P near zero/mixed [ANISO-07; ANISO-08]; q_aniso highest average D/A/P/C in all 16 external rows [QINIT-01].
- Simple gradient baselines beat all D/A/P/C in three CRC epithelial-primary rows [BASE-03].
- No moderation, tau/SNR, or affinity-mismatch mechanism was confirmed [MOD-01–05; EXP14-02–06; EXP15-01–06].

## 3. Architecture and figure/table plan

Architecture: 5 Results subsections map to ledger IDs:
1. Factorial decomposition of domain-posterior source and boundary-score construction (Fig2).
2. Aligned-simulation ordering does not transport to HER2ST (Fig3).
3. External cohort heterogeneity and absence of a universal construction; scoped C statement (Fig4; Table2).
4. What transports: anisotropic coupling helps disagreement-type scores most consistently, not P (Fig4B).
5. Candidate P-failure explanations did not survive prespecified tests (Fig5; SuppFig1).

Each subsection has question, evidence/claim IDs, figure/table, allowed conclusion, explicit non-claim. Abstract and thesis only cite ledger-linked claims. No title/thesis sentence uses a killed claim.

Figure/table plan: exactly 5 main figures plus 2 main tables; 3 supplementary figures, 5 supplementary tables. Fig1 is a new conceptual schematic (no new outcome analysis); Fig4 is a new plot from existing EXP013/EXP011 tables; other figures reuse existing EXP006/007/008/011/014/015 or EXP003/004/005 figures. All plan claim_ids exist in ledger; all referenced source files exist.

## 4. Reviewer attack audit — summary

12 mandatory attacks: 1 Critical (A02 fixed encoder vs HMRF-GNN), 9 High (A01, A03, A04, A05, A06, A08, A09, A10, A11), 2 Medium (A07, A12). Each has severity, existing defence with claim IDs, missing evidence, and disposition (writing fix / supplementary-analysis candidate for lead approval / hard limitation). No new analysis was run to address any attack; all S dispositions are only candidates.

## 5. Methods provenance — unresolved gaps

Checklist: 42 items; statuses documented 25, documented_code_only 4, partial 8, missing 5.
- MISSING: multiplicity correction; probability calibration analysis; boundary-width ground truth; published-method benchmark; public code availability (no archive DOI, no git, no code LICENSE).
- PARTIAL: fitted k6 graph vs external hex evaluation graph distinction; HER2ST annotated-to-patient mapping; software version pinning (requirements.txt unpinned); data licence completeness (OSCC Figshare data licence UNVERIFIED); raw data availability; simulation module mapping; new schematic/source data; human ethics/consent statements.
- These gaps are in the reviewer audit and must remain in the manuscript limitations; do not use them as confirmatory claims.

## 6. Verification and commands

- Pre-TASK016 protected hashes: manuscript/main/manuscript_outline.md da1bb786... and docs/reviewer_attack_log.md 523dd48d...; re-verified unchanged after deliverables.
- Ledger 91 rows; all referenced source files exist; all claim-ID references in architecture / reviewer audit / figure plan resolve to ledger IDs.
- Figure plan: 5 main figures; all claim IDs known; all source paths exist.
- Methods provenance: 42 rows; required items covered; all source paths exist.
- Tests: python3 -m pytest -q — see reports/writing_audit_v01/pytest_stdout_v01.txt; 64 passed, 111 warnings (8 new TASK016 tests + 56 pre-existing); stderr empty.
- Commands used:
    python3 scripts/41_build_benchmark_claim_ledger.py
    python3 scripts/42_build_benchmark_figure_table_plan.py
    python3 scripts/43_build_benchmark_methods_provenance.py
    python3 -m pytest -q tests/89_test_writing_claim_audit.py
    python3 -m pytest -q
  The architecture and reviewer-audit markdown were authored as documents; no computation or new outcome analysis was run for them.
- OUTPUT_MANIFEST.csv: appended TASK016 deliverable/script/test/log rows (append-only; hashes verified); original 198 rows preserved.

## 7. Not done / out of scope (must stay out)

- No model refit; no new outcome analysis; no new threshold/proxy; no moderator search; no cohort download; no new external data; no new analysis code relative to accepted experiments.
- No new benchmark of published spatial-domain methods; no probability calibration; no width calibration; no prospective/clinical validation. Those are listed as missing evidence or supplementary-analysis candidates for lead approval, not as results.

## 8. Readiness statement

Written to a high evidence-discipline standard, but not ready for a named journal (including Nature Methods) without the missing benchmark, calibration, independent validation and wider patient evidence. The ledger and architecture explicitly say so.
