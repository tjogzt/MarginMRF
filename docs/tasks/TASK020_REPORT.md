# TASK020 — figures, tables, legends and manuscript v03 micro-edits (RUN_REPORT)

- Date: 2026-12-22 (Asia/Shanghai)
- Task: `docs/tasks/TASK020_figures_tables.md`
- Basis: `manuscript/main/manuscript_draft_v02.md` approved as text basis; v02 untouched (SHA-256 `2f8277904d086c7324d25ad147b9fcbd385e613e277da862952e48a2cf0bf506`).
- Status: **completed**. No new analysis, no outcome recomputation, no journal selection or deposition.
- Model / harness: session models switched (DeepSeek Flash, DeepSeek V4 Pro, balanced-model, Hy4Flash); DSH 0.3.0-rc.4; permission preset danger-full-access (standing prior waiver).
- Git: workspace is not a git repository; no commit or push attempted.

## 中文摘要

按 TASK020 完成 v03 微修正与全部图表渲染。Results 重编为 3 external / 4 benchmark / 5 candidate explanations，Discussion 锚点补齐为 P-DISC-01…10 连续序列；一处讲清 HER2ST 三个 D 类数字（0.6084 节点级 C、0.6105 边级 D、0.6144 节点均值 D）的 score/aggregation/edge-set 定义，并明说 0.6105 与 0.6144 同源公式但非同一 estimand；Discussion 去重后为 1,169 词，腾出篇幅写入五要素 reporting checklist 与改变结论的证据。Fig. 2C 调用统一改为 Fig. 5D。渲染 5 张主图 + 4 张补充图（PDF + 300 dpi PNG）、8 套表格（CSV + Markdown）、9 条 ≤120 词图例；全部数字取自既有 source data/metrics，无新增分析。103 项 pytest 通过。

## 1. v03 micro-edits checklist

| # | Required edit | Status | Evidence |
|---|---|---|---|
| 1 | Renumber Results 3 external, 4 benchmark (was 3B), 5 candidate explanations (was 4) | done | `### 3.`, `### 4. Matched-input`, `### 5. Candidate explanations`; anchors P-R4-01…03, P-R5-01…06 |
| 2 | Sequential Discussion anchors | done | P-DISC-01…10, gap 05→08 closed by new P-DISC-06/07 |
| 3 | Clarify three HER2ST D-like numbers in one place | done | `P-R2-03` defines 0.6084 (node-mean k6 of C, node-adjacency truth), 0.6105 (edge-level q_aniso D, grid4 edge truth; exact frozen benchmark comparator), 0.6144 (same D edge formula aggregated to node-mean k6, node-adjacency truth); states 0.6105/0.6144 are not the same estimand |
| 4 | Trim Discussion benchmark repetition; add reporting checklist and what would change the conclusion | done | soft-D exact pairs appear in Results `P-R4-03` and once in Discussion `P-DISC-09` (two illustrative pairs: HER2ST, CRC); `P-DISC-05` has no exact soft-D values; `P-DISC-06` five-element checklist (posterior, construction, score input, label set, unit); `P-DISC-07` what would change conclusion |
| 5 | Compress `P-R1-05` to two sentences | done | two sentences; detail in Supplementary Tables 3–4 / Figs 2–3 |
| 6 | Abstract benchmark phrasing | done | `ranked below MarginMRF soft D` in `P-ABS-01` |
| 7 | Replace "accepted evidence base" in Methods | done | `P-METH-01` uses "frozen analysis plan and dataset registry" |
| + | Reconcile Fig. 2C regime callout | done | changed to Fig. 5D in `P-R5-01`; zero `Fig. 2C` occurrences in v03 |

Word counts (v03): Abstract 263 (≤300); Introduction 615 (≤900); Results 2,408; Discussion 1,169 (900–1,200); Methods 2,291; Limitations 242. 67 paragraph anchors, 67 claim-map rows, every numeric token reproduced 1:1.

## 2. Per-figure source-data mapping

| Figure | Panels | Source files (existing only) |
|---|---|---|
| `Fig1_conceptual_v01.pdf/.png` | A schematic; B simulated field | `results/figures/source_data/FigEXP002_example_field_v01_source_data.csv` (infiltrative, τ=75 µm, marker/anisotropic); schematic from Methods definitions |
| `Fig2_simulation_factorial_v01.pdf/.png` | A edge AUC by q source; B prespecified contrasts; C aggregation effects | `FigEXP008_boundary_score_factorial_v01_source_data.csv`; `results/metrics/EXP008_primary_contrasts.csv` |
| `Fig3_her2st_v01.pdf/.png` | A paired aniso/iso; B nine-method baselines; C D−C/P−D reversal; D prevalence | `FigEXP006_her2st_paired_v01_source_data.csv`; `results/metrics/EXP007_her2st_baselines_summary.csv`; `EXP008_primary_contrasts.csv`; `FigEXP007_her2st_baselines_v01_source_data.csv` |
| `Fig4_external_benchmark_v01.pdf/.png` | A patient-mean D/A/P/C; B contrasts/ranges; C aniso−iso; D gradients; E K=4 benchmark with hard→soft connector | `results/metrics/EXP013_absolute_values_v01.csv`; `EXP011_patient_metrics_v01.csv`; `EXP011_contrasts_v01.csv`; `EXP011_cross_cohort_ranges_v01.csv`; `EXP013_q_source_summary_v01.csv`; `results/figures/source_data/EXP016_Fig4_primary_source_data_v01.csv`; `results/metrics/EXP016_softd_summary_v01.csv` |
| `Fig5_candidate_explanations_v01.pdf/.png` | A moderator scatter; B truth-sign/SNR; C affinity dose response; D 13-regime landscape | `FigEXP011_moderator_v01_source_data.csv`; `FigEXP014_flip_surface_v01_source_data.csv`; `FigEXP015_mismatch_dose_response_v01_source_data.csv`; `FigEXP009_simulation_transportability_v01_source_data.csv` |
| `SuppFig1_tau_bias_v01.pdf/.png` | A v0/corrected bias; B profile bias; C HER2ST apparent τ | `FigEXP004_tau_estimators_v01_source_data.csv`; `results/metrics/EXP006_her2st_pilot_metrics.csv` |
| `SuppFig2_marker_noise_v01.pdf/.png` | A mean AUC; B paired difference | `FigEXP005_marker_robustness_v01_source_data.csv` |
| `SuppFig3_score_modes_v01.pdf/.png` | A score-mode AUC; B paired difference | `FigEXP003_score_modes_v01_source_data.csv` |
| `SuppFig4_benchmark_k2_ari_v01.pdf/.png` | A K=2 cells + n=5/6 undefined-AUC note; B ARI; C SpaGCN hard→soft K=2 | `EXP016_Fig4_primary_source_data_v01.csv`; `results/metrics/EXP016_ari_summary_v01.csv`; `results/metrics/EXP016_softd_summary_v01.csv` |

## 3. Callout reconciliation list

1. **Regime landscape:** v02 `P-R4-01` cited `Fig. 2C`, while the original figure plan put simulation factorial in Fig. 2 and regime landscape in Fig. 5D. Per lead decision, v03 cites `Fig. 5D` and Fig. 5D renders the 13-regime landscape; Fig. 2 contains simulation factorial panels A–C only.
2. **HER2ST context panel:** old figure plan had Fig. 2 panel D for HER2ST context; v03 keeps HER2ST in Fig. 3 and Fig. 2 has no HER2ST panel.
3. **Results numbering:** v02 `3B` → v03 `4.`, v02 `4. Candidate explanations` → v03 `5.`; `P-R2-03` cross-reference updated to `Results section 4`.
4. **Discussion anchors:** v02 had P-DISC-05 → 08 gap; v03 has P-DISC-01…10 with P-DISC-06 reporting checklist and P-DISC-07 what would change the conclusion.
5. **Benchmark panel:** v02 `Fig. 4E` callout retained; Fig. 4E now includes SpaGCN hard→soft connector and a legend stating matched-input/fixed-K and the soft/hard asymmetry; `Supplementary Fig. 4` carries K=2/ARI/undefined-AUC detail.

## 4. Number-discrepancy check

No numeric discrepancy was found between rendered figures/tables/legends, the v03 claim map and the benchmark source data. All plot and table values are read directly from the listed source files; no outcome was recomputed. Two provenance notes:
- `EXP008_primary_contrasts.csv` has no frozen `q_aniso_minus_q_iso__C_current_product` summary row, so Fig. 2B displays the five available prespecified contrasts rather than inventing a sixth; the C aniso−iso gain remains reported in the text from its documented source.
- The SpaGCN CRC K=4 bootstrap CI upper bound remains `+0.1037` (RUN_REPORT / BASE-07), not the earlier relayed `+0.1137`; v03 and Supp. Table 6 both use `+0.1037`.

## 5. Tables and legends

- `manuscript/main/tables/`: `Table1_cohorts_v01`, `Table2_external_auc_contrasts_v01`, `SuppTable1_simulation_v01` … `SuppTable6_benchmark_v01`, each as CSV + Markdown; no bolding of maxima; each Markdown table carries its scope/limit note.
- `manuscript/main/figure_legends_v01.md`: 9 legends, each ≤120 words (98, 65, 85, 120, 84, 63, 41, 42, 93), stating estimand, unit, n, uncertainty shown and scope limit; Fig. 4 legend states the three asymmetries in one sentence.
- Style: Okabe-Ito colourblind-safe palette with D/A/P/C colours fixed across Figs 2–4; panel labels A/B/C…; axis units stated; AUC axes start at 0.4 (or 0 for contrasts/prevalence); vector PDF + 300 dpi PNG; no winner highlighting.

## 6. Tests, manifest and hash verification

- `scripts/69_build_draft_v03.py`, `scripts/70_build_claim_map_v03.py`, `scripts/77_figure_style_helpers.py`, `scripts/71_render_main_figures.py`, `scripts/72_render_supplementary_figures.py`, `scripts/73_build_publication_tables.py`, `scripts/74_audit_figures_and_tables.py`, `scripts/75_append_manifest_figures_v01.py`.
- `python3 scripts/74_audit_figures_and_tables.py` → `reports/TASK020_figures_tables/validation_summary_v01.json`; all assertions passed.
- `python3 -m pytest -q` → **103 passed, 111 warnings** (pre-existing warnings only; stderr empty).
- `python3 scripts/75_append_manifest_figures_v01.py` → appended TASK020 rows to `results/OUTPUT_MANIFEST.csv` without rewriting the 373-row prefix; all manifest hashes verify.
- v03 draft SHA-256 `5845a47d7339dce9b1947e6c1f8bf40a390355be17f7b9e12e49c86f653963e8`; claim map v03 `a4fad8eb136dc1a24d2b5e4550db8f800a9d721f8f401cd76341289925a59618`; legends `6497626df7298192af1ff03a04e65bfc40c7cf27fc3b8685c689ecfee07928cb`; v02 unchanged.

## 7. Out of scope and unresolved items

Journal selection/formatting, deposition, new analysis and re-rendering with altered data were not performed. Data and code availability placeholders remain explicit in v03 (`P-AVAIL-01`, `P-AVAIL-02`).
