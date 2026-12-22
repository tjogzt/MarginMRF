# RUN_REPORT — TASK003 / EXP003 score construction, fixed gene loadings, provenance guards

- Date: 2026-12-20 (Asia/Shanghai)
- Task file: docs/tasks/TASK003_exp003_score_construction.md
- Status: completed; no unresolved execution blocker (deviations and caveats in §11)
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4 (app bundle Version and Build)
- Permission preset actual: danger-full-access; approval prompts disabled; standing user waiver applies
- Platform: macOS 27.2.1 (26B131), arm64
- Python: 3.12.7 at /opt/anaconda3/bin/python3 (CPython)
- Packages: numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, scikit-learn 1.6.1, matplotlib 3.9.3, pytest 8.3.5

## 1. 中文摘要

EXP003 已完成：固定 gene loadings 后，3 geometries x 4 tau x 10 seeds x 4 score modes x 2 models = 960 fits，spacing 100 um，config 驱动。960 行 metrics、16 行 per-tau summary、4 行 overall summary、图、source data 与 manifest 均已生成；完整 pytest 为 9 passed。

**四种 score mode 的 overall mean boundary AUC（anisotropic / isotropic）**：

| score_mode | mean AUC anisotropic | mean AUC isotropic |
| --- | ---: | ---: |
| oracle | 0.8979 | 0.8823 |
| pc1 | 0.7635 | 0.7459 |
| marker | **0.9356** | **0.9232** |
| pc_selected | 0.7840 | 0.7687 |

**配对 AUC 差（anisotropic - isotropic，120 个配对场景；mean [95% bootstrap CI]，fraction positive）**：

- oracle: 0.0155 [0.0139, 0.0170], 93.3%
- pc1: 0.0176 [0.0157, 0.0195], 99.2%
- marker: 0.0124 [0.0115, 0.0133], 98.3%
- pc_selected: 0.0153 [0.0137, 0.0170], 100.0%

四种 score mode 的 paired difference CI 均大于 0；描述性（seeds 跨 geometry/tau 复用，非独立场景），无 p 值、无 multiple-testing correction。

**Oracle-pc1 AUC gap 的闭合（overall anisotropic；gap = 0.8979 - 0.7635 = 0.1344）**：

- **marker: 128.1%**（AUC 0.9356，高于 oracle 0.0377，超过 100%）。
- **pc_selected: 15.3%**（AUC 0.7840，仍低于 oracle 0.1139）。
- isotropic 同向：marker 129.9%，pc_selected 16.7%。
- pc_selected 只在 tau=300 改善（0.6161 -> 0.6981，闭合该 tau 的 51.7% gap）；tau=25/75/150 时选到与 pc1 相同的 component，AUC 与 pc1 完全相同。120 个 scenario 的 chosen_pc 为 0:102、1:10、2:8；tau=300 时才出现 1 和 2。

**Tau bias（anisotropic mean tau_est - tau_true，um；overall 120/120 finite）**：

| score_mode | v0 bias | amplitude-corrected bias |
| --- | ---: | ---: |
| oracle | 100.95 | 83.30 |
| pc1 | 140.33 | 114.83 |
| marker | 53.59 | 41.64 |
| pc_selected | 134.20 | 111.16 |

**最佳 score（marker）使 tau 估计更小且单调。** marker mean tau_est 为 126.9 / 143.4 / 184.7 / 309.4（严格单调增），v0 bias 为 101.9 / 68.4 / 34.7 / 9.4（严格单调减），corrected bias 为 91.0 / 58.4 / 26.2 / -9.1。仍有偏（overall 53.59），不是无偏估计。pc_selected 也得到单调 mean tau_est（221.5/243.2/251.9/370.2），但 overall bias 134.20 只比 pc1 的 140.33 略小，三个较低 tau 无改善。

**NaN：5 / 960。** 全部是 infiltrative / tau=25 / oracle：anisotropic seeds 3,7（n_band 9,8）与 isotropic seeds 3,5,7（n_band 9,9,9），tau_status=insufficient_band。tau_est_um 与 tau_est_corrected_um 同 5 行 NaN。其余 955 行 ok；pc1、marker、pc_selected 无 NaN。未填补、未丢弃、未改 threshold。

**Warnings：147240 条，全部 RuntimeWarning**；三个 matmul 消息各 49080 条，无其它 category。实际运行 exit 0，所有 boundary_prob / m_field finite assertions 通过。先跑 --dry-run 完整 960 fits 内存验证（不写文件），再实际写入；实际运行 39.3 s。

**Part A 已完成：** INC-001 文档、EXP001 addendum、01 main guard 与 importlib-only 验证（四份 EXP001 及全部 14 份旧输出 hash 前后不变）、22 行 OUTPUT_MANIFEST.csv 均已完成；未运行 01 脚本、未覆盖 EXP001/EXP002 输出。

## 2. 输入、权限、执行约束

- 已读 AGENTS.md、docs/tasks/TASK003_exp003_score_construction.md、PROJECT_RULES.md、DATA_POLICY.md、EXP002 RUN_REPORT（尤其 §11/INC-001）、src/marginmrf/03_tissue_margin_simulator.py、src/marginmrf/01_marginmrf_mean_field_model.py、scripts/10_run_baseline_simulation_check.py、scripts/11_run_oracle_ablation.py。
- 权限：实际 danger-full-access / approval prompts disabled；按用户 standing waiver 继续，未 escalation。
- 无网络、下载、安装/升级、删除、computer use、git init/commit；开始与结束 git status 均 not a git repository。TASK003 的 optional git 步骤未做（未获本次明确批准）。
- 没有执行 scripts/10_run_baseline_simulation_check.py，只通过 importlib 导入模块且未调用 main。
- 未改 EXP001 RUN_REPORT.md，只新增 INCIDENT_ADDENDUM.md。

## 3. Part A — INC-001、import safety、manifest、overwrite guard

### 3.1 事故记录

新建 docs/incident_log.md（INC-001）：日期 2026-12-19（documented 2026-12-20）、原因（pytest 默认收集 *_test.py，即 scripts/10_run_baseline_simulation_check.py，并执行 top-level EXP001 代码）、四个受影响文件 original/current sha256、等价性证据、pytest.ini 修复、TASK002 conditional acceptance ruling。新建 experiments/EXP001_simulation_width_recovery/INCIDENT_ADDENDUM.md，摘要相同。没有编辑原 EXP001 RUN_REPORT.md。

### 3.2 01 script main guard 与 import safety

- scripts/10_run_baseline_simulation_check.py 的 top-level loop/plotting 已缩进到 main()；第 14 行 def main()，第 59-60 行 if __name__ == "__main__": main()。未改计算、参数、输出路径或打印/绘图内容。
- 只用 importlib.util.spec_from_file_location 导入模块（module name exp001_import_check，不是 __main__），确认 callable(main) 但未调用它。对 EXP001 四输出与 EXP002 十输出在 import 前后分别算 sha256。
- 结果 14/14 hashes 前后完全一致。完整输出在 experiments/EXP003_score_construction/partA_import_safety_v01.txt。

四份 EXP001 输出（import 前后相同）：

| File | sha256 |
| --- | --- |
| results/metrics/EXP001_simulation_metrics.csv | ec2fcc44c98894df4f9775be78bb612ae190b82231cfc0f7ce9f73cbef255a0f |
| results/figures/main/FigEXP001_simulation_margin_field_v01.pdf | abbe9eb12e0d8f671a765f6da271f9ace5244583e3c02312fd170162513952a6 |
| results/figures/main/FigEXP001_simulation_margin_field_v01.png | b3601c086810fa8dac5a7941a306faef083fdc794c3be073f1bacb8050c9311e |
| results/figures/source_data/FigEXP001_source_data.csv | 035e0f6ec52009b880892406349adc430e7aba042264079405ccef3b2440688a |

- scripts/11_run_oracle_ablation.py 已有 __main__ guard，未改内容；同样 import 确认 callable(main) 且 14 个 hash 不变。
- py_compile 通过；没有运行 01 CLI。

### 3.3 OUTPUT_MANIFEST.csv

新增 results/OUTPUT_MANIFEST.csv，列：file, sha256, experiment, producing_script, config, recorded_date, status。22 行：

- 4 行 EXP001：status = post_incident_regenerated, see INC-001；experiment=EXP001_simulation_width_recovery；producing_script=scripts/10_run_baseline_simulation_check.py；config=experiments/EXP001_simulation_width_recovery/config_EXP001_v01.yaml；recorded_date=2026-12-20。
- 10 行 EXP002：4 个 metrics、4 个 figures、2 个 source data；status=original；producing_script=scripts/11_run_oracle_ablation.py；config=configs/EXP002_config_v01.json。
- 8 行 EXP003：4 个 metrics、图 PDF/PNG、source data、EXP003_warnings_v01.csv；status=original；producing_script=scripts/12_run_score_input_modes.py；config=configs/EXP003_config_v01.json。
- 所有 sha256 由当前文件重新计算。pytest 前后 manifest 22 行全部匹配（mismatch 0）。manifest sha256 = 09d9a47029a0d520affd80a9a1d0cbb70e32082bb3c47c44b59d20ba55c78167（写本报告前）。

### 3.4 覆盖保护

scripts/12_run_score_input_modes.py 的 _guard_targets 在 main 最前检查 8 个目标 output path 是否存在；若存在，打印 REFUSING to overwrite existing EXP003 output paths、逐个 COLLISION，并 SystemExit(2)。本次开跑前均不存在；没有覆盖。只有 version bump 才能写新路径。

### 3.5 Registry

data/metadata/dataset_registry.csv 追加 SIM-EXP003（只 append；HER2ST/HEST-1k/SIM-EXP001/SIM-EXP002 未改）。14 字段一致：cancer_type=simulated，platform=in_silico，accession=internal，licence=internal，annotation_type=ground_truth_by_construction；notes 记 generator、fixed_loadings=true、loading_rng_seed=20261219、geometries、tau、spacing=100、seeds 0-9、四 score_modes、marker_panel_size=8、n_fits=960。

## 4. Part B — fixed gene loadings

- src/marginmrf/03_tissue_margin_simulator.py 新增 fixed_loadings=False keyword、FIXED_LOADINGS_SEED=20261219、FIXED_MARKER_PANEL_SIZE=8。
- fixed_loadings=True 时 W 用独立 np.random.default_rng(20261219)，normal scale 0.7，W[:5] *= 1.6；不消耗 seed rng 的 W draw。spatial field、X noise、malignant_score noise 仍由原 seed rng 按 legacy 顺序产生。
- True 时额外返回 W (12 x 60)、tumor_marker_idx、stromal_marker_idx（各 8；top by W[0]-W[1] 和 W[1]-W[0]）；False 时无这些 keys。
- tests/98_test_simulate_fixed_loadings.py 两项：
  - fixed W 与 marker indices 在 3 geometries x seeds 0-9 完全一致；W shape (12,60)；marker sets 各 8 且 disjoint；索引为 argsort 的 top 8。
  - legacy mode 的 infiltrative/tau=75/seed=0/anisotropic/oracle v0 tau = 168.985174012356，rel error 0.0；无额外 W keys。

## 5. Part C — src/marginmrf/02_boundary_score_constructions.py

- encoder_embedding(X, coords)：复制 model H：per-gene standardise X -> SVD top 6 * singular values -> column std standardise -> 2 rounds k=6 neighbour-mean；从 01_marginmrf_mean_field_model.py import build_knn_graph、neighbour_mean。
- marker_score(X, tumor_idx, stromal_idx)：per-gene z-score（mean/std+1e-8），tumor 均值减 stromal 均值。
- select_pc_score(X, coords)：只用 X、coords。六个 embedding component 各 standardise；Moran's I 用 k=6 neighbour graph（row-standardised，n/sum(w) 归一化）；BC=(skewness^2+1)/Pearson kurtosis（scipy.stats.skew；scipy.stats.kurtosis(..., fisher=False)）；criterion=Moran x BC；返回 chosen standardised score、0-based chosen index、dict diagnostics（pc_index/moran_i/bimodality_coefficient/criterion）。不使用 m_true、signed_distance 或 W。
- tests/96_test_scores.py 3 项：marker score 与 m_true r>0.5（≈0.988）；select_pc_score index 合法且 score/diagnostics finite；encoder_embedding 与独立重算 H corr>0.999、np.allclose。未用 ground truth 选择 component。

## 6. Part D — config、runner、规模

- configs/EXP003_config_v01.json：fixed_loadings=true, fixed_loadings_seed=20261219, marker_panel_size=8, geometries=3, tau=[25,75,150,300], seeds=0-9, spacing=100, score_modes=[oracle,pc1,marker,pc_selected], models=[anisotropic,isotropic], simulation/model params 同 EXP002；bootstrap=10000 resamples, rng_seed=0, 95% percentile, fresh default_rng(0) per score_mode x tau and overall group；n_fits=960；inferential_status=descriptive_not_confirmatory。
- scripts/12_run_score_input_modes.py：config-driven、main guarded、overwrite-refusing。score：oracle=sim malignant_score；pc1=None（model 内部 H[:,0]）；marker=marker_score(...)；pc_selected=select_pc_score(...)[0]。score_corr_mtrue 对每个 score_mode 用实际 score 与 sim m_true 的 Pearson r（pc1 用 encoder_embedding H[:,0]）。chosen_pc 只有 pc_selected 行有值（0-based），其余空白。
- Metrics columns：geometry, tau_true_um, seed, spacing_um, score_mode, model, boundary_auc, tau_est_um, tau_est_corrected_um, n_band, median_gmag_band, amplitude_est, tau_status, score_corr_mtrue, chosen_pc。960 行、无重复 key、boundary_auc 全部有限。
- 每次 geometry x tau x seed 只生成一次 simulation，4 个 score mode 共用；每 score mode 2 models。simulate_margin(fixed_loadings=True, seed=seed)。
- summary：16 行 per score_mode x tau + 4 行 overall；summaries 中每个 mean 带 n_finite/n_total（AUC 与 score_corr per tau=30/30、overall=120/120；n_band n_total=240 overall；bias counts 见 §8）。
- 先运行 --dry-run：960 行验证、assertions 通过、不写文件；之后才执行真实命令。

## 7. Tests 与运行命令

### 7.1 Tests

~~~
$ python3 -m pytest -q
9 passed, 72 warnings in 1.15s
~~~

exit code 0。9 tests = 97_test_simulate.py 1 + 95_test_model_diagnostics.py 3 + 98_test_simulate_fixed_loadings.py 2 + 96_test_scores.py 3。日志：experiments/EXP003_score_construction/EXP003_pytest_v01.txt。跑前跑后 manifest 22 行全部 hash 相符、mismatch 0。无失败。

### 7.2 主要命令

~~~
$ python3 -m py_compile src/marginmrf/03_tissue_margin_simulator.py src/marginmrf/02_boundary_score_constructions.py scripts/12_run_score_input_modes.py
$ python3 scripts/12_run_score_input_modes.py --dry-run
...
validated metrics rows: 960
NaN tau_est_um: 5 NaN tau_est_corrected_um: 5
n_band<10 rows: 5
selected pc distribution: {0.0: 102, 1.0: 10, 2.0: 8}
DRY-RUN complete; no files written; rows 960 summary rows 16 chosen rows 30

$ python3 scripts/12_run_score_input_modes.py > experiments/EXP003_score_construction/EXP003_run_stdout_v01.txt 2> experiments/EXP003_score_construction/EXP003_run_stderr_v01.txt
...
warnings captured: 147240 total
validated metrics rows: 960
elapsed_seconds: 39.304
EXP003 complete
~~~

stderr 0 bytes；stdout 全文 899 bytes，在 EXP003_run_stdout_v01.txt。importlib 命令与完整输出在 partA_import_safety_v01.txt；manifest 由 Python csv 追加；文件 hashes 在 OUTPUT_MANIFEST.csv。真实运行的完整 stdout 行数见文件。

## 8. Headline tables

### 8.1 Overall per score_mode（120 paired scenarios）

| score_mode | AUC aniso | AUC iso | paired diff mean | median | frac positive | 95% CI | score corr | v0 bias aniso | corrected bias aniso | mean n_band |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| oracle | 0.8979 | 0.8823 | 0.0155 | 0.0169 | 0.9333 | [0.0139, 0.0170] | 0.9761 | 100.95 (118/120) | 83.30 (118/120) | 79.09 |
| pc1 | 0.7635 | 0.7459 | 0.0176 | 0.0152 | 0.9917 | [0.0157, 0.0195] | -0.1593 | 140.33 (120/120) | 114.83 (120/120) | 112.07 |
| marker | 0.9356 | 0.9232 | 0.0124 | 0.0118 | 0.9833 | [0.0115, 0.0133] | 0.9846 | 53.59 (120/120) | 41.64 (120/120) | 57.75 |
| pc_selected | 0.7840 | 0.7687 | 0.0153 | 0.0134 | 1.0000 | [0.0137, 0.0170] | -0.2069 | 134.20 (120/120) | 111.16 (120/120) | 111.90 |

Isotropic bias v0/corrected: oracle 104.14 (117/120) / 86.43；pc1 137.29 / 112.34；marker 55.44 / 43.47；pc_selected 135.67 / 112.71。所有 AUC mean 与 score_corr 的 n_finite/n_total =120/120；mean n_band 的 n_total=240（both models）。

### 8.2 Per tau（anisotropic AUC、paired diff、score corr、bias、n_band）

| score_mode | tau | AUC aniso | AUC iso | paired diff | 95% CI | frac+ | corr | v0 bias aniso | corr bias aniso | n_band mean |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| oracle | 25 | 0.9726 | 0.9518 | 0.0208 | [0.0197, 0.0219] | 1.000 | 0.9807 | 113.4 | 103.1 | 19.2 |
| oracle | 75 | 0.9539 | 0.9370 | 0.0170 | [0.0154, 0.0185] | 1.000 | 0.9789 | 90.9 | 79.5 | 47.4 |
| oracle | 150 | 0.8902 | 0.8788 | 0.0114 | [0.0088, 0.0138] | 0.867 | 0.9759 | 102.8 | 85.6 | 90.7 |
| oracle | 300 | 0.7747 | 0.7618 | 0.0129 | [0.0082, 0.0173] | 0.867 | 0.9689 | 97.6 | 66.2 | 159.1 |
| pc1 | 25 | 0.9038 | 0.8917 | 0.0121 | [0.0107, 0.0134] | 1.000 | -0.5523 | 196.5 | 184.1 | 82.2 |
| pc1 | 75 | 0.8247 | 0.8130 | 0.0117 | [0.0104, 0.0129] | 1.000 | -0.4019 | 168.2 | 147.1 | 95.0 |
| pc1 | 150 | 0.7093 | 0.6917 | 0.0176 | [0.0154, 0.0196] | 1.000 | -0.1656 | 101.9 | 75.3 | 103.9 |
| pc1 | 300 | 0.6161 | 0.5871 | 0.0290 | [0.0237, 0.0337] | 0.967 | 0.4825 | 94.7 | 52.8 | 167.1 |
| marker | 25 | 0.9797 | 0.9680 | 0.0118 | [0.0111, 0.0124] | 1.000 | 0.9872 | 101.9 | 91.0 | 27.3 |
| marker | 75 | 0.9723 | 0.9626 | 0.0097 | [0.0089, 0.0104] | 1.000 | 0.9881 | 68.4 | 58.4 | 43.5 |
| marker | 150 | 0.9377 | 0.9264 | 0.0113 | [0.0096, 0.0130] | 0.967 | 0.9855 | 34.7 | 26.2 | 62.7 |
| marker | 300 | 0.8527 | 0.8358 | 0.0169 | [0.0144, 0.0192] | 0.967 | 0.9776 | 9.4 | -9.1 | 97.5 |
| pc_selected | 25 | 0.9038 | 0.8917 | 0.0121 | [0.0107, 0.0134] | 1.000 | -0.5523 | 196.5 | 184.1 | 82.2 |
| pc_selected | 75 | 0.8247 | 0.8130 | 0.0117 | [0.0104, 0.0129] | 1.000 | -0.4019 | 168.2 | 147.1 | 95.0 |
| pc_selected | 150 | 0.7093 | 0.6917 | 0.0176 | [0.0154, 0.0196] | 1.000 | -0.1656 | 101.9 | 75.3 | 103.9 |
| pc_selected | 300 | 0.6981 | 0.6783 | 0.0198 | [0.0148, 0.0253] | 1.000 | 0.2923 | 70.2 | 38.1 | 166.4 |

n_finite counts：除 oracle tau=25 的 v0/corrected bias 为 anisotropic 28/30、isotropic 27/30 外，每个 per-tau bias 均 30/30；所有 per-tau AUC 是 30/30（每 model）。n_band 无缺失，每个 group n=60 across both models。overall oracle 的 aniso bias 118/120、iso 117/120（见 §8.1）。

### 8.3 任务问题的直接回答

- **marker / pc_selected 是否 recover oracle-level performance？** marker 达到并略超过 oracle（overall aniso 0.9356 vs 0.8979；4 个 tau 均更高；gap closure 128.1% aniso / 129.9% iso）。pc_selected 只 closing 15.3% aniso / 16.7% iso；25/75/150 与 pc1 完全相同，只 300 有提升。因此是 marker、不是 pc_selected 达到 oracle-level。
- **tau bias 是否更小且单调（better score=marker）？** 是。marker aniso mean tau_est 126.9/143.4/184.7/309.4 monotonic increasing；v0 bias 101.9/68.4/34.7/9.4 monotonic decreasing；corrected 91.0/58.4/26.2/-9.1。仍非无偏（overall 53.59）。这是均值序列的描述，不是每个 scenario 的断言。
- **chosen_pc**: overall 0:102, 1:10, 2:8；tau25/75/150 各 30/30 为 PC0；tau300 为 0:12,1:10,2:8。0-based index。
- **score corr**: overall mean score_corr_mtrue oracle .9761、pc1 -.1593、marker .9846、pc_selected -.2069。pc1 的 PC1 与 m_true 常负相关（tau25/75/150 = -.552/-.402/-.166，tau300 +.483）；marker ≈.98。
- **n_band**（both models，n=60 per score_mode x tau）mean：oracle 19.2/47.4/90.6/159.1；pc1 82.2/95.0/103.9/167.1；marker 27.3/43.5/62.7/97.4；pc_selected 82.2/95.0/103.9/166.4。5 个 n_band<10 与 NaN 同一组（oracle tau25）。
- overall mean n_band：oracle 79.09、pc1 112.07、marker 57.75、pc_selected 111.90（n_total=240）。

## 9. Warnings

| category | message | count |
| --- | --- | ---: |
| RuntimeWarning | divide by zero encountered in matmul | 49080 |
| RuntimeWarning | invalid value encountered in matmul | 49080 |
| RuntimeWarning | overflow encountered in matmul | 49080 |

总 147240；唯一 category RuntimeWarning；无其它 warning category；所有 fits finite assertions pass；stderr 0 bytes（全部 catch，aggregate only）。

## 10. 产物、hashes、manifest

| File | bytes | sha256 |
| --- | ---: | --- |
| results/metrics/EXP003_score_metrics.csv | 130652 | 9aaf9c380237b2cdcfd079e6d16ee78337af00f50f2ba15fea157082654c2946 |
| results/metrics/EXP003_summary_v01.csv | 5670 | f06ffbf3d43931d58f030ba0cd685a2c81e789eac2692cd3b62c4131dcf08140 |
| results/metrics/EXP003_summary_overall_v01.csv | 2235 | c1651369b9864d031d5d29612e7543f5592997df685be702387449a9352c12c7 |
| results/metrics/EXP003_chosen_pc_v01.csv | 769 | 7aadd0c4211dbe12b57333384df2d1a13466e2e68907b86fa7eb228b3a8d90b8 |
| results/figures/main/FigEXP003_score_modes_v01.pdf | 22790 | 14e21dd10b592907d65e0f19cca045ea31de3e58863ea201f46865d7da1a5609 |
| results/figures/main/FigEXP003_score_modes_v01.png | 365043 | b3264c042c1010e4438719522aa67238e0cfa48e9fb51e8a7457892ee9067d8d |
| results/figures/source_data/FigEXP003_score_modes_v01_source_data.csv | 1506 | b4e14a12c609eb5cdbf0b6025d746005c86025c128c3422d81d651a0c9b26d3e |
| experiments/EXP003_score_construction/EXP003_warnings_v01.csv | 190 | 1b373310a6712612c2cc93c39a0dbc7cb3b3811fd523ffd0d2ccf392a4009964 |

新增与改动：

- 新 docs/incident_log.md、experiments/EXP001_simulation_width_recovery/INCIDENT_ADDENDUM.md。
- 改 scripts/10_run_baseline_simulation_check.py（仅 main guard）；scripts/11_run_oracle_ablation.py 未改（已有 guard）。
- 新 results/OUTPUT_MANIFEST.csv；改 data/metadata/dataset_registry.csv（append SIM-EXP003）。
- 改 src/marginmrf/03_tissue_margin_simulator.py；新 src/marginmrf/02_boundary_score_constructions.py。
- 新 tests/98_test_simulate_fixed_loadings.py、tests/96_test_scores.py；新 configs/EXP003_config_v01.json、scripts/12_run_score_input_modes.py。
- 新 experiments/EXP003_score_construction/ partA_import_safety_v01.txt、EXP003_run_stdout_v01.txt、EXP003_run_stderr_v01.txt (0 bytes)、EXP003_pytest_v01.txt、EXP003_warnings_v01.csv、RUN_REPORT.md；新 4 metrics CSV、FigEXP003 pdf/png/source data。
- 自动缓存 src/marginmrf/__pycache__、tests/__pycache__、scripts/__pycache__、.pytest_cache（重生成）。
- 未改 EXP001 RUN_REPORT.md；未改 01_marginmrf_mean_field_model.py 的 v0 公式/阈值；未改 03_tissue_margin_simulator.py legacy 表达式。

manifest 总 22 行 = 4 EXP001 + 10 EXP002 + 8 EXP003；文件全部 current hash 匹配。manifest sha256 = 09d9a47029a0d520affd80a9a1d0cbb70e32082bb3c47c44b59d20ba55c78167（写本报告前）。

## 11. Deviations, caveats, blockers

- 无新的执行 blocker。没有网络/安装/删除/git commit；没有运行 01；没有覆盖 EXP001/EXP002；manifest 校验证明。
- optional git init/commit 未执行（未另获批准；仍 not a git repository）。
- 额外增加了任务未逐条列出的辅助输出：EXP003_chosen_pc_v01.csv、EXP003_warnings_v01.csv、run logs、import-safety log（合理补充，已记录）。
- 统计：paired difference bootstrap = 10000 percentile、seed 0、每个 score_mode x tau group fresh default_rng(0)；scenario 非独立（seeds 跨 geometry/tau 复用）；无 p 值，无 multiple-testing correction；描述性。
- pc_selected mean score_corr_mtrue 为负（-0.2069）是重要负面结果：Moran x BC selection 只在 tau300 改变 component，其余复现 pc1；不是 oracle-level。
- INC-001 原始字节不可恢复仍未改变；事故已在 TASK002 记录并获 lead conditional acceptance（不重跑 EXP001）。
- 另外：mean n_band 与 score_corr 等汇总的 n_finite/n_total 已写入 summary CSV；报告中的文字如与 CSV 小数位不同，以 CSV 数值为准。
