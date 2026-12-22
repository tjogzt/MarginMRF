# EXP008 — boundary-score estimand alignment and factorial decomposition

- Status: COMPLETE
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK008_exp008_boundary_score_factorial.md
- Communication: manual relay via the research lead; the archived bridge was not used.
- Model used: DeepSeek Flash (deepseek-flash); no V4 Pro debugging session.
- Actual permission preset: danger-full-access (recorded as-is; approval prompts disabled in this session).
- DSH version: 0.2.1-rc.5
- Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scikit-learn 1.6.1; scipy 1.13.1; matplotlib 3.9.3
- Seeds: simulation seeds 0-9; MarginMRF seed equals simulation seed for paired aniso/iso fits; HER2ST seed 0; bootstrap seed 0, 10000 resamples. GMM/KMeans not used in EXP008.
- Git: workspace is not a git repository; no commit or push was made.

## 0. 中文摘要

本任务按 TASK008 的预注册 3 q 来源 × 4 边分数 × 5 节点聚合因子设计完成，未做任何调参、新增 score 变体、HER2ST 选优或 benchmark claim。主证据为 120 个 EXP001 协议仿真数据集（3 几何 × 4 tau × 10 seeds），HER2ST 仅作 8 个标注切片的描述性一致性检查。

结果：仿真 edge-level 上，q_aniso 的 C_current_product 平均 AUC 0.8268，而 D_disagreement 0.6948（D−C = −0.1320, 95% CI −0.1386 到 −0.1252）；A_affinity_expected 0.7796（A−D = +0.0849），P_tumour_state 0.9593（P−D = +0.2646）。所以仿真的“去掉 current multiplier / 换 affinity 状态分数”效应显著，但该方向的改善在 HER2ST n=8 上并未一致：HER2ST edge-level 的 q_aniso C 为 0.5890，D 为 0.6105，A 为 0.6155，P 为 0.5638；node-level current (C + mean_k6) 为 0.6084，D 0.6144，A 0.6229，P 0.5609。q_init 的 A 在仿真 edge 为 0.8497（q_aniso A 为 0.7796），但在 HER2ST edge 为 0.5881，且 tau 层最差差 −0.0392。聚合方式在仿真中一般只带来 ≤0.03 的移动。

**Advancement gate：0/60 个候选通过。** 25 个候选的 simulation edge-level mean AUC 比 current 高 ≥0.01；其中 20 个也通过 tau 层门槛，但 0 个同时通过 HER2ST edge-level 门槛；故本任务不推进任何 redesign candidate。没有给出“最佳 cell”作为发现。结论应落在：仿真收益依赖 estimand/q 来源，且不能同时通过 HER2ST 一致性门槛；提示边界评价的 estimand（band vs adjacent-sign-change）与数据 resolution/label geometry 可能是更重要的限制，而非单一 multiplier。

## 1. Definitions and design (frozen; no tuning)

- 120 simulated datasets: geometries compact/infiltrative/multifocal; tau_true_um 25/75/150/300; seeds 0-9; spacing_um 100, extent_um 1500, n_genes 60, noise 0.35; input exactly EXP001 simulate_margin() malignant_score. MarginMRF seed = simulation seed; paired aniso/iso fits.
- HER2ST: exactly TASK006/TASK007 preprocessing, 12-gene panel, labels, 8 annotated sections, boundary truth; spacing 200 um; only already downloaded data; no new data.
- Model settings unchanged: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6.
- Q sources: q_aniso (existing anisotropic q), q_iso (existing isotropic q), q_init (initial q before MRF message passing; diagnostic field added to 01_marginmrf_mean_field_model.py with fit mathematics untouched). m_field_q = 0.7*m0 + 0.3*(q @ affinity) for each q source; q_aniso and q_iso match fitted m_field to <1e-12 and q_init/iso return the same initial q.
- Edge scores (all in [0,1]): D = 1 − sum_k q_ik q_jk; A = sum_kl q_ik q_jl |aff_k − aff_l| / (max aff − min aff), zero+flag if range zero; P = w-weighted tumour state with w=clip((aff+1)/2,0,1), p_i=sum_k q_ik w_k, score p_i(1−p_j)+(1−p_i)p_j; C = D × clip(|m_field_q_i − m_field_q_j|/0.5, 0, 1).
- Aggregations: mean_k6, max_k6, or_k6 (1−prod(1−e) over outgoing k=6), mean_grid4, or_grid4 (over 4-neighbour grid-adjacent fitted spots; isolated gets 0 and count reported). grid4 uses coordinates only.
- Simulation truth: edge primary = all unordered grid4 edges where inside/outside sign changes (d<0 vs d>=0; exact d=0 treated on nonnegative side); node adjacency = any grid4 neighbour with opposite inside/outside state; node band = EXP001 boundary_true = abs(d) <= spacing_um. These are reported separately and never mixed.
- HER2ST truth: edge = primary or sensitivity label difference across grid4 edges in the evaluation set; node = existing TASK006/TASK007 boundary truth. All methods within a dataset/section use identical spots/edges. Labels are evaluation-only and never used for fitting, q construction, affinity estimation, or aggregation.

## 2. Commands, validation, and regression gates

    python3 scripts/19_run_boundary_score_factorial.py --dry-run
    python3 scripts/19_run_boundary_score_factorial.py > experiments/EXP008_boundary_score_factorial/EXP008_run_stdout_v01.txt 2> experiments/EXP008_boundary_score_factorial/EXP008_run_stderr_v01.txt
    python3 -m pytest -q > experiments/EXP008_boundary_score_factorial/EXP008_pytest_stdout_v01.txt 2> experiments/EXP008_boundary_score_factorial/EXP008_pytest_stderr_v01.txt

- HER2ST node q_aniso + C_current_product + mean_k6: mean 0.608385695660 vs reference 0.608385695661; max per-section abs diff 4.68e-13.
- HER2ST node q_aniso + D_disagreement + mean_k6: mean 0.614394863027 vs EXP007 reference 0.614394863027; max per-section abs diff 4.96e-13.
- HER2ST node q_iso + C_current_product + mean_k6: mean 0.599448712064 vs reference 0.599448712064; max per-section abs diff 3.3e-13.
- EXP001 seeds 0-2 current construction: n=36 anisotropic and n=36 isotropic rows compared; max abs AUC diff 1.11e-16 and 1.11e-16.

- Rows: simulation 15,840 = 120 datasets × 3 q sources × (4 edge cells + 20 node-level cells × 2 node truths); HER2ST 1,152 = 8 sections × 3 q sources × (4 edge cells × 2 label sets + 20 node-level cells × 2 label sets). Every dataset/section cell count validated (132 simulation cells; 144 HER2ST cells).
- All AUC/AUPRC finite; no missing cells; every compared method uses the same evaluation units. grid4 isolated fitted spots: simulation 0; HER2ST max 1 per section (score assigned 0 as specified).
- Full test suite: 23 passed, 90 warnings in 1.27s. New tests: tests/80_test_boundary_score_factorial.py covers D/A/P/C formulas, zero-affinity-range flag, OR aggregation, grid4 edge construction, and q_init row sums.
- q_init diagnostic: row sums 1 and non-negative; q_init identical for aniso and iso; m_field_q for q_aniso/q_iso equals fitted m_field (<1e-12); model fit mathematics untouched.
- Warnings: 8268 stderr lines, all RuntimeWarning from sklearn/Accelerate matmul (divide-by-zero/overflow/invalid) plus normal mean-of-empty-slice warnings; no traceback; exit code 0. These are the known matmul warnings (not failures).
- No EXP001-EXP007 outputs were modified. OUTPUT_MANIFEST.csv appended from 54 to 66 data rows (12 EXP008 rows), prior 54 rows byte-identical.

## 3. Simulation results (primary evidence)

Simulation edge-level mean AUC over 120 datasets (all pairing within dataset):

| q_source | D_disagreement | A_affinity_expected | P_tumour_state | C_current_product |
|---|---:|---:|---:|---:|
| q_aniso | 0.6948 | 0.7796 | 0.9593 | 0.8268 |
| q_iso | 0.5963 | 0.7544 | 0.9618 | 0.7911 |
| q_init | 0.3757 | 0.8497 | 0.9672 | 0.8662 |

Interpretation of primary contrasts (AUC; full CIs, medians, positive fractions and tau/geometry strata in results/metrics/EXP008_primary_contrasts.csv):

- Multiplier effect (D − C): within q_aniso at edge level, mean −0.1320 (95% bootstrap CI −0.1386 to −0.1252), median −0.1377, 0% positive; q_iso −0.1948 (−0.2024, −0.1874); q_init −0.4905 (−0.5061, −0.4754). On this simulation estimand, the current C multiplier adds substantial edge discrimination over D.
- Affinity weighting: A − D mean +0.0849 (0.0810 to 0.0890), P − D +0.2646 (0.2478 to 0.2815), both 100% positive at edge level.
- Q-source effect (edge level): within D, q_aniso − q_iso +0.0985 (0.0906 to 0.1067), q_aniso − q_init +0.3190 (0.3084 to 0.3294), q_iso − q_init +0.2205 (0.2126 to 0.2286). Within A, q_aniso − q_iso +0.0252 (0.0220 to 0.0284), q_aniso − q_init −0.0701 (−0.0755 to −0.0648), q_iso − q_init −0.0954 (−0.0991 to −0.0917). The best q source is score-dependent: q_aniso for D/C but q_init for A; q_init D is very weak (0.376).
- Aggregation effect (node adjacency truth): max_k6 − mean_k6 = +0.0263 for D, +0.0193 for A, +0.0001 for C; or_k6 − mean_k6 = +0.0030 / +0.0025 / +0.0006; or_grid4 − mean_k6 = −0.0059 / −0.0070 / −0.0105. Thus max/or k6 can improve D/A modestly, while grid4 OR does not rescue and the current C score is already insensitive to k6 vs grid4 aggregation.

| aggregation | D_disagreement | A_affinity_expected | P_tumour_state | C_current_product |
|---|---:|---:|---:|---:|
| mean_k6 | 0.7651 | 0.8434 | 0.9909 | 0.8712 |
| max_k6 | 0.7914 | 0.8627 | 0.9617 | 0.8713 |
| or_k6 | 0.7682 | 0.8459 | 0.9910 | 0.8717 |
| mean_grid4 | 0.7547 | 0.8345 | 0.9916 | 0.8595 |
| or_grid4 | 0.7592 | 0.8364 | 0.9918 | 0.8607 |

Node band is a separate estimand (EXP001 abs-distance band), not mixed with node adjacency; its full results are in the simulation metrics CSV. Its mean AUCs are higher overall, confirming that the choice of node boundary estimand matters greatly.

## 4. HER2ST descriptive consistency check (n=8 sections)

HER2ST edge-level mean AUC (primary labels; sensitivity labels in the metrics CSV):

| q_source | D_disagreement | A_affinity_expected | P_tumour_state | C_current_product |
|---|---:|---:|---:|---:|
| q_aniso | 0.6105 | 0.6155 | 0.5638 | 0.5890 |
| q_iso | 0.5901 | 0.6024 | 0.5552 | 0.5805 |
| q_init | 0.5850 | 0.5881 | 0.5593 | 0.5523 |

HER2ST node-level mean AUC for q_aniso (existing boundary truth; primary labels):

| aggregation | D_disagreement | A_affinity_expected | P_tumour_state | C_current_product |
|---|---:|---:|---:|---:|
| mean_k6 | 0.6144 | 0.6229 | 0.5609 | 0.6084 |
| max_k6 | 0.6285 | 0.6268 | 0.5917 | 0.6153 |
| or_k6 | 0.6215 | 0.6246 | 0.5606 | 0.6134 |
| mean_grid4 | 0.6140 | 0.6230 | 0.5562 | 0.6022 |
| or_grid4 | 0.6274 | 0.6333 | 0.5849 | 0.6137 |

- Current q_aniso C + mean_k6 node AUC is 0.6084; D + mean_k6 is 0.6144; A + mean_k6 is 0.6227; P + mean_k6 is 0.5610. These are descriptive n=8 values; no claim of superiority.
- On HER2ST primary edge-level, D−C q_aniso is +0.0215 (median +0.0210, 7/8 positive) — the opposite sign to the simulation edge-level multiplier contrast −0.1320. P−D q_aniso is −0.0467 on HER2ST edge but +0.2646 in simulation. This estimand/label-geometry dependence is the main result; it is not a licence to pick a best cell.
- HER2ST node and edge results are not used to tune any parameter or score formula. The evaluator/lead declared no benchmark win from n=8.

### Pre-specified primary contrasts — overall simulation AUC and HER2ST descriptive differences

The table reports all 20 pre-specified contrasts for AUC. Simulation entries are paired differences over 120 datasets with 95% percentile bootstrap CI (seed 0, 10000 resamples); median and fraction positive are shown. HER2ST columns are mean paired differences over 8 sections (descriptive; no CI or p). Full tau/geometry strata and AUPRC are in results/metrics/EXP008_primary_contrasts.csv.

| family | contrast | sim AUC diff [95% CI] | median | frac>0 | HER2ST primary diff | HER2ST sensitivity diff |
|---|---|---|---:|---:|---:|---:|
| multiplier | D_minus_C__q_aniso | -0.1320 [-0.1386, -0.1252] | -0.1377 | 0.000 | +0.0215 | +0.0291 |
| multiplier | D_minus_C__q_iso | -0.1948 [-0.2024, -0.1874] | -0.1947 | 0.000 | +0.0096 | +0.0202 |
| multiplier | D_minus_C__q_init | -0.4905 [-0.5061, -0.4754] | -0.4870 | 0.000 | +0.0328 | +0.0494 |
| affinity | A_minus_D__q_aniso | +0.0849 [+0.0810, +0.0890] | +0.0824 | 1.000 | +0.0050 | +0.0117 |
| affinity | P_minus_D__q_aniso | +0.2646 [+0.2478, +0.2815] | +0.2413 | 1.000 | -0.0467 | -0.0623 |
| q_source | q_aniso_minus_q_iso__D_disagreement | +0.0985 [+0.0906, +0.1067] | +0.0858 | 1.000 | +0.0204 | +0.0235 |
| q_source | q_aniso_minus_q_init__D_disagreement | +0.3190 [+0.3084, +0.3294] | +0.3161 | 1.000 | +0.0255 | +0.0354 |
| q_source | q_iso_minus_q_init__D_disagreement | +0.2205 [+0.2126, +0.2286] | +0.2204 | 1.000 | +0.0051 | +0.0120 |
| q_source | q_aniso_minus_q_iso__A_affinity_expected | +0.0252 [+0.0220, +0.0284] | +0.0276 | 0.892 | +0.0131 | +0.0162 |
| q_source | q_aniso_minus_q_init__A_affinity_expected | -0.0701 [-0.0755, -0.0648] | -0.0643 | 0.000 | +0.0274 | +0.0336 |
| q_source | q_iso_minus_q_init__A_affinity_expected | -0.0954 [-0.0991, -0.0917] | -0.0915 | 0.000 | +0.0143 | +0.0174 |
| aggregation | or_k6_minus_mean_k6__D_disagreement | +0.0030 [+0.0017, +0.0043] | +0.0038 | 0.683 | +0.0071 | +0.0076 |
| aggregation | max_k6_minus_mean_k6__D_disagreement | +0.0263 [+0.0221, +0.0303] | +0.0300 | 0.867 | +0.0141 | +0.0185 |
| aggregation | or_grid4_minus_mean_k6__D_disagreement | -0.0059 [-0.0067, -0.0051] | -0.0060 | 0.083 | +0.0130 | +0.0135 |
| aggregation | or_k6_minus_mean_k6__A_affinity_expected | +0.0025 [+0.0022, +0.0028] | +0.0023 | 0.950 | +0.0017 | +0.0019 |
| aggregation | max_k6_minus_mean_k6__A_affinity_expected | +0.0193 [+0.0170, +0.0215] | +0.0180 | 0.942 | +0.0039 | +0.0076 |
| aggregation | or_grid4_minus_mean_k6__A_affinity_expected | -0.0070 [-0.0075, -0.0065] | -0.0066 | 0.000 | +0.0104 | +0.0084 |
| aggregation | or_k6_minus_mean_k6__C_current_product | +0.0006 [-0.0002, +0.0013] | -0.0004 | 0.475 | +0.0050 | +0.0063 |
| aggregation | max_k6_minus_mean_k6__C_current_product | +0.0001 [-0.0027, +0.0030] | -0.0029 | 0.458 | +0.0069 | +0.0101 |
| aggregation | or_grid4_minus_mean_k6__C_current_product | -0.0105 [-0.0117, -0.0092] | -0.0101 | 0.058 | +0.0053 | +0.0042 |

## 5. Advancement gate decision

Comparator: q_aniso + C_current_product + mean_k6. All 60 pre-specified (q_source × edge_score × aggregation) combinations were tested against the frozen gate; full table in experiments/EXP008_boundary_score_factorial/EXP008_advancement_gate_v01.csv.

- 25/60 candidates improved simulation edge-level mean AUC by at least 0.01 over the comparator (threshold = 0.01).
- 20/60 also met the tau-stratum gate (no tau stratum worse than comparator by >0.01).
- Of those 25, 20 passed the tau gate; none of the 60 candidates passed all four gates (0/60 advancement_pass).
- Two patterns explain the failure: simulation gains from P_tumour_state (and q_init C) do not transfer to HER2ST edge-level (drops of 0.03-0.06); q_init A_affinity_expected improves simulation by 0.023 and has HER2ST edge near current, but its worst tau stratum is −0.0392 and fails the tau gate.
- Decision: no redesign candidate passes; report no advancement. Do not tune or select a best HER2ST cell.

## 6. Limitations, deviations, blockers

- Frozen definitions: no changes; no hyperparameter tuning, no marker substitution, no new score variant, no post-hoc threshold/weight/exponent, no labels for fitting/aggregation.
- The only source change was adding the q_init diagnostic return field to src/marginmrf/01_marginmrf_mean_field_model.py; regression gates confirm mathematics unchanged.
- Simulation truth convention: exact signed-distance zeros are treated as nonnegative (outside) when defining inside/outside sign change; this is fixed in config and not altered after seeing results. There are a few zero-distance points in compact/multifocal simulations, so this convention is explicit.
- Agent-defined interpretation choices fixed before results: GMM not used here; q_init is same for aniso/iso; max_k6 is defined as max outgoing edge score; OR forms are 1−prod(1−e); tie cells are not special-cased.
- n=8 HER2ST is descriptive only; simulation has 120 synthetic datasets under EXP001 protocol and should not be overgeneralised. Full tau/geometry strata are in the contrast CSV; no p values.
- Warnings: known sklearn/Accelerate matmul RuntimeWarnings; no failure. Unresolved blockers: none.

## 7. Suggested next step

Do not advance a redesign candidate on these results. Given that C vs D flips sign between simulation edge estimand and HER2ST n=8, and band vs adjacency estimands differ, the next step should be a pre-registered alignment of the estimand and independent validation of boundary labels/resolution (e.g. higher-resolution spatial data or an external labelled cohort) before another factorial model change. If a new task is opened, it should treat the present 60-cell factorial as fixed evidence and not reuse HER2ST n=8 for selection.

## 8. Artifacts and SHA256

All SHA256 below are of final files after the run/report inputs (RUN_REPORT.md itself is excluded). Manifest is appended-only; prior rows were verified byte-identical.

| path | sha256 | role |
|---|---|---|
| configs/EXP008_config_v01.json | 8bc829f58e723f83f1c007d86f5c75b14984cb9669073a597cbc4f692a22b7fc | EXP008 frozen config |
| scripts/19_run_boundary_score_factorial.py | 616df0a0e8b524d607cc6d5e0dffc84b81fed0b277ddac394b67b662d78a1c0e | EXP008 analysis script |
| src/marginmrf/01_marginmrf_mean_field_model.py | b21076ada4808c09d7b702266d0436c348df2841700b041585b9e470e127ff81 | q_init diagnostic added; fit math unchanged |
| tests/80_test_boundary_score_factorial.py | 829aab37fb63bc61e186d8307bb66a4ea63fdba4a322626bec0101d9332a9568 | new formula/invariant tests |
| results/metrics/EXP008_simulation_metrics.csv | 5e10eb2b6c1b9bc04e17991d9cd2ac1fee61f9d94518e08f57f6d365c3990ff4 | 15,840 simulation rows (120 datasets x 132 cells) |
| results/metrics/EXP008_her2st_metrics.csv | d9fb2115c513e859a99663e5e180933cc423cd3584abdda40f85410b08fcdfe3 | 1,152 HER2ST rows (8 sections x 144 cells) |
| results/metrics/EXP008_primary_contrasts.csv | f731d7c49cc70f2004c30d37feacbc5f52e651f7075ec0d946246d833af8a7aa | 400 pre-specified contrast rows (overall/strata + HER2ST) |
| results/figures/main/FigEXP008_boundary_score_factorial_v01.pdf | fe223e202784467a641ee77a81caa50c8611c59b17af4d7dcfca46b74e2b9004 | 4-panel figure (PDF) |
| results/figures/main/FigEXP008_boundary_score_factorial_v01.png | d91161b1e5e28da4e141b9c8fdcbe3f3b92a3bf3c8405a1d209f52f2aba13757 | 4-panel figure (PNG 300 dpi) |
| results/figures/source_data/FigEXP008_boundary_score_factorial_v01_source_data.csv | e10d1b39c96fbbf8a0dd83c489d541513b34bacc557b6fd6ef2c1caf1e20f5aa | figure source data |
| experiments/EXP008_boundary_score_factorial/EXP008_advancement_gate_v01.csv | 26ebcdd95c56693adb75b84b1d932b01e54e3c192532d42e424ecd670981ef98 | all 60 candidate gate checks |
| experiments/EXP008_boundary_score_factorial/EXP008_regression_gates_v01.json | 5f292e8db132dcb0ee93057fc696cd4ef8917dbac5a357f13255ffcc1eb84599 | regression gate results |
| experiments/EXP008_boundary_score_factorial/EXP008_run_stdout_v01.txt | 53bd991884499abba275761c6f50a3bf2730fa993a292abf19c2618472709eb0 | full-run stdout |
| experiments/EXP008_boundary_score_factorial/EXP008_run_stderr_v01.txt | 0064d4f930a5e9eeaabe843ca9625a5528b9e8e8a7b9f80beb925cb3e841aedc | full-run stderr warnings |
| experiments/EXP008_boundary_score_factorial/EXP008_pytest_stdout_v01.txt | d0b362ec8e6c02a81d33a666067ce759f0e5bfaf5c8b7953ba81bc1bf8ee8873 | full pytest stdout |
| experiments/EXP008_boundary_score_factorial/EXP008_pytest_stderr_v01.txt | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 | pytest stderr |
| results/OUTPUT_MANIFEST.csv | 3c4d1ff9f33a2a78b9d9587b66700b4c0fd2db29e6201d6eff5e0a1308453877 | manifest appended (66 data rows; prior 54 byte-identical) |
| configs/EXP006_config_v01.json | 5745f49d3e4746b789a15863f0da273a4e41c1cb22d3ebb44476084cce12d422 | input, unchanged |
| scripts/17_run_her2st_pilot.py | 968b5ea8f652cd5ec5f6e3c8416782a976beea77fa527c0f679a1769e4810f83 | input, unchanged |
| results/metrics/EXP006_her2st_pilot_metrics.csv | e12f26346ee20a2ab8170b3a10f3d7d3ac1f8f52316b1a28153f915609e7ecb8 | EXP006 reference, unchanged |
| results/metrics/EXP007_her2st_baselines_metrics.csv | ffb17d8dfca2c4f840b1d56c417f48390118f4bb54baeafa029e252ac75065fe | EXP007 reference, unchanged |
| results/metrics/EXP001_simulation_metrics.csv | ec2fcc44c98894df4f9775be78bb612ae190b82231cfc0f7ce9f73cbef255a0f | EXP001 reference, unchanged |

## 9. Acceptance checklist

- [x] HER2ST node q_aniso C mean_k6 reproduced EXP006/EXP007 (0.60838569566, max per-section difference 4.68e-13).
- [x] HER2ST q_aniso D mean_k6 reproduced EXP007 edge-domain mean 0.6144 (max per-section difference 4.96e-13).
- [x] HER2ST isotropic current construction reproduced mean 0.59944871206425 (max difference 3.30e-13).
- [x] EXP001 seeds 0-2 current construction reproduced (n=36 per model; max abs diff 1.11e-16).
- [x] Identical evaluation spots/edges within each dataset/section; labels evaluation-only.
- [x] Full test suite green; new D/A/P/C, OR, grid4 and q_init tests included.
- [x] OUTPUT_MANIFEST.csv appended only; prior rows byte-identical; hashes verify.
- [x] No tuning, no new score variants, no HER2ST best-cell selection, no benchmark win claim.
- [x] No downloads, no package installs, no deletion of prior outputs, no git commit/push.
