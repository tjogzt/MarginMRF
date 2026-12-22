# RUN_REPORT — TASK004 / EXP004 tau profile estimator and spacing sweep

- Date: 2026-12-20 (Asia/Shanghai)
- Task file: docs/tasks/TASK004_exp004_tau_profile.md
- Status: completed; no unresolved execution blocker (caveats in §10)
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4
- Permission preset actual: danger-full-access; approval prompts disabled; standing user waiver applies
- Platform: macOS 27.2.1 (26B131), arm64
- Python 3.12.7 at /opt/anaconda3/bin/python3; numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, scikit-learn 1.6.1, matplotlib 3.9.3, pytest 8.3.5

## 1. 中文摘要

TASK004 已完成：固定 loadings、marker score、anisotropic model 下，3 spacings (50/100/200 um) x 3 geometries x 4 tau (25/75/150/300 um) x 10 seeds = 360 fits。每 fit 计算 v0、corrected、profile_mfield、profile_m0、profile_true_s 五个 tau estimate。metrics、summary、figure、source data、registry 与 manifest 已生成；完整 pytest 为 15 passed。

**spacing 100 下的 bias（um；bias = mean(estimate - tau_true)）**：

| tau_true_um | v0 | corrected | profile_mfield | profile_m0 | profile_true_s (diagnostic) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 101.93 | 91.00 | **39.08** | 27.41 | 28.61 |
| 75 | 68.38 | 58.45 | **16.41** | 7.97 | 13.81 |
| 150 | 34.69 | 26.18 | -11.74 | -16.22 | -7.14 |
| 300 | 9.37 | -9.09 | -69.08 | -74.46 | -51.59 |

**答案：** spacing 100 下 profile_mfield 在 tau=25 和 tau=75 的 |bias| 都明显小于 v0（25: 39.08 vs 101.93，bias 绝对误差下降约 61.7%；75: 16.41 vs 68.38，下降约 76.0%）。但它不是全局更好：tau=150 的 signed bias 为 -11.74（比 v0 的 +34.69 的绝对值小，但 MAE 13.06 小于 v0 34.69），tau=300 的 |bias| 为 69.08，差于 v0 的 9.37。全 120 个 spacing-100 fits 的 signed mean bias 为 v0 53.59、corrected 41.64、profile_mfield -6.33、profile_m0 -13.83、profile_true_s -4.08；符号会互相抵消，必须看 per-tau 表。

**spacing 50 的 tau 地板（这里按 TASK004 的最低 tau=25 读数）：** spacing 50 把最低 tau 的 bias 明显压低：v0 49.60（spacing 100 为 101.93）、corrected 42.74（91.00）、profile_mfield 17.59（39.08）、profile_m0 8.90（27.41）、profile_true_s 17.27（28.61）。spacing-50 tau=25 的 95% bootstrap CI（bias）分别是 v0 [48.17, 51.11]，profile_mfield [16.22, 19.04]。也就是说 floor 的 bias 约减半，但仍为正且不为零；同时不是所有 tau 都改善（例如 tau=300 profile_mfield bias -83.10 vs spacing-100 -69.08）；tau=25 的 mean boundary AUC 为 0.967，低于 spacing-100 的 0.980。spacing 50 的所有 estimator 在 tau=25 都 finite（与 spacing 200 的 v0/corrected 全部 NaN 不同）。

**Contour error vs profile form（spacing 100）：** 用 across-tau 的 MAE（每 tau 等 n=30，平均）比较，profile_mfield MAE=34.41 um，profile_true_s（给 estimator 真正 signed distance、只作 diagnostic 上界）MAE=25.83 um。差 8.58 um。按这个口径，剩余误差中 contour estimation 占 24.9%，profile form itself（即使给出 true s 仍剩下的部分）占 75.1%。per-tau contour share 为 26.8% / 15.9% / 28.8% / 25.3%（tau 25/75/150/300）。因此 profile 的主要误差不主要来自 contour estimation；它自身的形式/采样误差仍大。其它 spacing 的同一口径 share：50 = 28.3%，200 = 32.3%。

**NaN 与 status：** v0 和 corrected 各有 36/360 NaN；全部在 spacing 200（tau=25: 30/30 NaN；tau=75: 6/30 NaN），原因是 n_band<10（tau_status=insufficient_band）——未填补、未改 threshold。三种 profile estimator（mfield、m0、true_s）0/360 NaN。profile_status、profile_m0_status、profile_true_s_status、s_est_status 全部 360/360 为 ok。n_band 的 spacing×tau mean 见 §7.4。
**Warnings：** 52560 条，全部 RuntimeWarning（三 message 各 17520）；无其它 category。最终 exit 0，stderr 0 bytes，所有 boundary_prob / m_field / m0 finite assertions pass。

**Part A：** vectorised estimate_gradient 与 test 内 brute-force 的最大绝对差为 7.105e-15（<1e-8）；singular-line 测试和无量纲 legacy tau 回归 168.985174012356（rel error <1e-6）通过。与 EXP003 的 spacing-100 marker/anisotropic 120 fits 对照：boundary_auc、tau_v0、tau_corrected、n_band 的 max abs diff 均为 0.0，说明梯度向量化没有改变数值结果。未运行 scripts/10_run_baseline_simulation_check.py，未覆盖 EXP001–EXP003 输出（28 行 manifest 全部 hash 校验通过）。

## 2. 环境、权限、约束

- 已读 AGENTS.md、docs/tasks/TASK004_exp004_tau_profile.md、PROJECT_RULES.md、DATA_POLICY.md、EXP003 RUN_REPORT、src/marginmrf/01_marginmrf_mean_field_model.py、03_tissue_margin_simulator.py、02_boundary_score_constructions.py。
- 权限：actual danger-full-access / approval prompts disabled；standing user waiver。无 escalation。
- 无网络、无下载、无安装/升级、无删除、无 computer use、无 git init/commit。（optional git 步骤未获本次明确批准。）开始和结束 git status 均为 not a git repository。
- 没有运行 scripts/10_run_baseline_simulation_check.py；没有覆盖 EXP001–EXP003 输出。开始前 manifest 22 行 valid；最后 manifest 28 行 valid（含 6 个 EXP004 output）。
- 所有代码由 config 驱动；没有改 ground truth、v0 tau 公式/threshold、score construction 或 model hyperparameters。

## 3. Part A — gradient 向量化与等价性

- 01_marginmrf_mean_field_model.py estimate_gradient 重写为 aggregated normal equations：对 i 用 np.add.at 累加每个节点的 2x2 A^T A（a11,a12,a22）和 A^T b（b1,b2）；非 singular 节点用 2x2 闭式解；det 非 finite、trace<=0 或 abs(det)<=1e-12*trace^2 判为 singular，只对这些节点回退 np.linalg.lstsq 的 brute-force loop。签名不变，数学定义不变。
- tests/93_test_gradient_vectorised.py：三项全过。
  - random coords/values 250 nodes，vectorised vs test 内 brute-force 的 max abs diff = 7.105427357601002e-15（要求 <1e-8）；
  - collinear line（rank-1/singular）也做 brute-force 对照通过；
  - legacy regression: infiltrative/tau=75/seed=0/anisotropic/oracle v0 tau 仍为 168.985174012356，rel error<1e-6。
- 对照 EXP003（marker/anisotropic）在 spacing100 的 120 行：boundary_auc、tau_v0、tau_corrected、n_band 的 max abs diff 全 0.0，表明数值完全一致。 
- 没有改模型超参数。

## 4. Part B — 07_tau_estimators.py 实现

- estimate_signed_distance(coords, m_field, spacing_um) 返回 (s, status)：m_field>0 → sign -1（inside），<0 → +1；用 cKDTree 分别找正/负节点的最近异号点，s = sign * max(dist - spacing/2, 0)；m_field==0 → s=0；只有一种符号时返回 (None, "single_sign_field")。本实验 s_est_status 360/360 ok。
- fit_tau_profile(s, values, s_max_um=800)：用 |s|<=800 的 finite nodes，scipy.optimize.least_squares 拟合 values = b - a*tanh(s/tau)；bounds a [0.05,2]、b [-0.5,0.5]、tau [5,1000]；初始 a=clip((p98-p2)/2 to bounds)、b=clip(median(values) to bounds)、tau0=100。返回 dict：tau,a,b,rmse,n_used,tau_se,status。
  - tau_se：res.jac 的协方差近似 inv(J^T J)*sum(res.fun^2)/dof，取 tau 方差平方根；不可用则 NaN。
  - n_used<30 → "insufficient_nodes"，None s → "no_signed_distance"，optimiser failure → 明确的 "optimiser_failure:..." 状态，tau=NaN；不静默吞异常。
  - 该 estimator 不使用 true s / m_true / W。runner 里 true-s profile 明确只作 diagnostic。
- tests/99_test_tau_profile.py 3 项全过：合成 tanh profile（s -1000..1000、noise 0.03 seed 0）恢复 tau=121.121（120 的 0.9% 内）、a=0.7998；圆盘 sign convention 通过（内部负、外部正、rim |s| 小）；single-sign 返回 None + "single_sign_field"。
- 开发中一次 pytest 曾因测试错误地把 n_used 期待为 2001（忽略规定的 800um window，实际 n_used=1601）而失败；仅改测试断言，estimator/实现未改，重跑 3 passed。不是科学失败。

## 5. Part C — EXP004 config、runner 与设计

- configs/EXP004_config_v01.json：spacings_um [50,100,200]、geometries 3、tau [25,75,150,300]、seeds 0-9、score_mode marker、model anisotropic、fixed_loadings=true、fixed_loadings_seed=20261219、marker_panel_size=8、extent_um=1500、profile_s_max_um=800、contour band |s_true|<=500、bootstrap n_resamples=10000、rng_seed=0、95% percentile（每个 spacing x tau x estimator group 各自 default_rng(0)）、n_fits=360；n_nodes_expected 50:3721、100:961、200:256。 
- scripts/13_run_tau_profile_estimators.py：config-driven、main-guarded、overwrite-refusing（先检查 6 个目标；碰撞时打印 REFUSING to overwrite existing EXP004 output paths + 列表并 SystemExit(2)）；warnings.catch_warnings(record=True) 统计 category/message；每 fit 断言 boundary_prob、m_field、m0 全 finite；记录 boundary_auc、score_corr_mtrue、n_band、n_nodes 等。
- 对每个 spacing×geometry×tau×seed：simulate_margin(fixed_loadings=True, spacing_um=spacing, seed=seed)；marker_score 用 fixed W panel；MarginMRF(anisotropic=True,seed=seed).fit_predict(..., marker)。每个 fit 的 primary profile 是 profile_mfield；profile_a/profile_b/profile_rmse/profile_tau_se/profile_status 都是该 primary fit 的值。额外的 profile_m0_status/profile_true_s_status/profile_true_s_n_used/profile_n_used/s_est_status 也写入 metrics。
- 360-row metrics 列（前 19 个为 TASK004 列表原顺序）：geometry, tau_true_um, seed, spacing_um, n_nodes, boundary_auc, score_corr_mtrue, n_band, tau_v0_um, tau_corrected_um, tau_profile_mfield_um, tau_profile_m0_um, tau_profile_true_s_um, profile_a, profile_b, profile_rmse, profile_tau_se, profile_status, contour_mae_um；附加：median_gmag_band, amplitude_est, tau_status, profile_n_used, s_est_status, profile_m0_status, profile_true_s_status, profile_true_s_n_used。21 columns 的 60-row summary 在 EXP004_summary_v01.csv。
- contour_mae_um = mean |s_est - s_true| over nodes with |s_true|<=500（diagnostic only）。true-s profile 列同样是 diagnostic upper bound，不是提出方法。
- 先跑 --dry-run（360 fits，无输出文件），通过后才实际运行；actual exit 0；elapsed_seconds 16.266；stderr 0 bytes。

## 6. Tests 与 commands

~~~
$ python3 -m pytest -q
15 passed, 84 warnings in 1.11s
~~~

Exit 0. 15 = 之前 9 + test_gradient_vectorised 3 + test_tau_profile 3。日志：experiments/EXP004_tau_profile/EXP004_pytest_v01.txt。pytest 前后 28 行 manifest hash 全部匹配（mismatch 0）。 

~~~
$ python3 -m py_compile src/marginmrf/01_marginmrf_mean_field_model.py src/marginmrf/07_tau_estimators.py scripts/13_run_tau_profile_estimators.py
$ python3 scripts/13_run_tau_profile_estimators.py --dry-run
warnings captured: 52560 total
validated metrics rows: 360
status counts: {'ok': 360}
s_est_status: {'ok': 360}
NaN by estimator: {'v0': 36, 'corrected': 36, 'profile_mfield': 0, 'profile_m0': 0, 'profile_true_s': 0}
summary rows: 60
DRY-RUN complete; no output files written; rows 360 summary rows 60

$ python3 scripts/13_run_tau_profile_estimators.py > experiments/EXP004_tau_profile/EXP004_run_stdout_v01.txt 2> experiments/EXP004_tau_profile/EXP004_run_stderr_v01.txt
...
elapsed_seconds: 16.266
EXP004 complete
~~~

## 7. 结果

### 7.1 Headline bias 表（bias = mean(estimate)-tau_true，um；所有 spacing × tau × estimator）

| spacing_um | tau | v0 | corrected | profile_mfield | profile_m0 | profile_true_s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 25 | 49.60 | 42.74 | 17.59 | 8.90 | 17.27 |
| 50 | 75 | 41.41 | 32.56 | -3.20 | -10.55 | 5.81 |
| 50 | 150 | 27.55 | 19.02 | -29.38 | -32.69 | -13.97 |
| 50 | 300 | 25.74 | 5.62 | -83.10 | -87.44 | -60.60 |
| 100 | 25 | 101.93 | 91.00 | 39.08 | 27.41 | 28.61 |
| 100 | 75 | 68.38 | 58.45 | 16.41 | 7.97 | 13.81 |
| 100 | 150 | 34.69 | 26.18 | -11.74 | -16.22 | -7.14 |
| 100 | 300 | 9.37 | -9.09 | -69.08 | -74.46 | -51.59 |
| 200 | 25 | NaN | NaN | 72.16 | 50.60 | 37.82 |
| 200 | 75 | 161.09 | 146.27 | 52.47 | 35.62 | 28.52 |
| 200 | 150 | 113.55 | 100.18 | 23.70 | 18.02 | 2.79 |
| 200 | 300 | 41.22 | 20.04 | -45.45 | -40.63 | -51.47 |

n_finite/n_total：除 200/25 的 v0 与 corrected 是 0/30、200/75 的 v0 与 corrected 是 24/30 之外，所有 cell 是 30/30（包括全部 profile estimators；including 200/25 等）。NaN 总数为 v0 36/360、corrected 36/360，其余 0/360。全部 60 个 summary estimator cell 的 CI、MAE、RMSE、nfinite 在 EXP004_summary_v01.csv。

### 7.2 Mean absolute error 与 RMSE（um；每 spacing × tau 的 30 fits）

spacing 100 为例（完整全 spacing 在 summary CSV）：

| tau | v0 MAE/RMSE | corrected MAE/RMSE | profile_mfield MAE/RMSE | profile_m0 MAE/RMSE | profile_true_s MAE/RMSE |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 101.93/102.15 | 91.00/91.21 | 39.08/39.39 | 27.41/27.68 | 28.61/28.89 |
| 75 | 68.38/68.87 | 58.45/58.96 | 16.41/17.89 | 8.96/10.42 | 13.81/14.89 |
| 150 | 34.69/38.00 | 26.18/30.08 | 13.06/17.96 | 16.67/20.72 | 9.30/12.00 |
| 300 | 29.09/33.14 | 25.79/30.97 | 69.08/71.56 | 74.46/76.91 | 51.59/54.84 |

all-finite aggregate over 4 tau: spacing 100 mean signed bias / mean MAE: v0 53.59/58.52, corrected 41.64/50.36, profile_mfield -6.33/34.41, profile_m0 -13.83/31.88, profile_true_s -4.08/25.83. (These aggregate numbers average signed bias; per-tau table is the primary readout.) Spacing-100 bias 95% CI examples: tau25 v0 [99.47,104.30], profile_mfield [37.39,40.87]; tau75 v0 [65.41,71.33], profile_mfield [13.81,18.99]. Full CIs in summary CSV.

### 7.3 mean boundary AUC 与 contour MAE（per spacing × tau；30 fits）

| spacing_um | tau | mean boundary AUC | mean contour MAE (um) |
| ---: | ---: | ---: | ---: |
| 50 | 25 | 0.967 | 25.029 |
| 50 | 75 | 0.932 | 30.744 |
| 50 | 150 | 0.834 | 52.160 |
| 50 | 300 | 0.632 | 68.190 |
| 100 | 25 | 0.980 | 32.238 |
| 100 | 75 | 0.972 | 37.593 |
| 100 | 150 | 0.938 | 55.853 |
| 100 | 300 | 0.853 | 71.656 |
| 200 | 25 | 0.973 | 44.190 |
| 200 | 75 | 0.972 | 45.679 |
| 200 | 150 | 0.963 | 61.272 |
| 200 | 300 | 0.932 | 82.190 |

score_corr_mtrue（marker score 与 m_true 的 Pearson r）mean 随 spacing/tau：50 range 0.9769–0.9880，100 range 0.9776–0.9881，200 range 0.9765–0.9857。所有 360 个 score_corr 有限。

### 7.4 n_band、NaN 与 status

n_band mean by spacing×tau（30 fits each; both models 不含，本任务仅 anisotropic）：spacing50 = 80.3/171.0/243.1/395.5；spacing100 = 26.5/43.3/63.2/97.2；spacing200 = 5.4/11.9/17.1/24.0（tau 25/75/150/300）。spacing200 tau25 的 min=3 max=9，全部<10；tau75 有 6/30 行<10。n_band<10 共 36/360 行；这 36 行 tau_status=insufficient_band，恰好对应 v0 与 corrected 各 36 NaN。所有 profile estimator（mfield/m0/true_s）0 NaN；profile_status、profile_m0_status、profile_true_s_status、s_est_status 均 360/360 ok。profile_n_used range 177–3161；profile_true_s_n_used 174–3145。

### 7.5 任务要求的直接回答

- **spacing 100，profile_mfield vs v0 bias at tau 25/75？** 是。tau25：101.93 -> 39.08（|bias| 下降 61.7%）；tau75：68.38 -> 16.41（下降 76.0%）。但 tau150 的 signed bias 变号（-11.74），tau300 的 |bias| 69.08 比 v0 9.37 差；profile 不是 uniform win。corrected 与 profile_m0 的完整数字也在 §7.1。
- **spacing 50 是否降低 tau floor？** 以最低 tau=25 的 bias 看，是，约减半：v0 101.93->49.60，corrected 91.00->42.74，profile_mfield 39.08->17.59，profile_m0 27.41->8.90，profile_true_s 28.61->17.27；但 floor 没有到 0，且 tau25 的 mean boundary AUC 0.967 低于 spacing100 的 0.980，所以不是全面改善。spacing50 无 NaN；spacing200 的 v0/corrected 因 n_band<10 有 36 个 NaN。
- **剩余误差中 contour estimation vs profile form？** spacing100 的 across-tau mean MAE：profile_mfield 34.41，profile_true_s 25.83，gap 8.58 = 24.9% of profile_mfield MAE；75.1% 即使给 true s 仍存在。per tau gap share: 26.8%/15.9%/28.8%/25.3%（tau 25/75/150/300）；spacing50 overall share 28.3%，spacing200 32.3%。这是用 MAE 差的口径，不是正式方差分解。

## 8. Warnings

| category | message | count |
| --- | --- | ---: |
| RuntimeWarning | divide by zero encountered in matmul | 17520 |
| RuntimeWarning | invalid value encountered in matmul | 17520 |
| RuntimeWarning | overflow encountered in matmul | 17520 |

总 52560，唯一 category RuntimeWarning；无其它 category；所有 fits finite assertions passed；stderr 0 bytes（all caught, aggregate only）。 

## 9. Files, hashes, manifest

| File | sha256 |
| --- | --- |
| results/metrics/EXP004_tau_profile_metrics.csv | 5df88559f8bb4ad404bbbd93ac90e25de321e1d151a2497271eebe2a0e972559 |
| results/metrics/EXP004_summary_v01.csv | 47fc42ab38cabeb5754bdbb4124be94f50bfb35c890d9b242d197dfc9bccdff3 |
| results/figures/main/FigEXP004_tau_estimators_v01.pdf | 2531edbc199d7a8edbe86e54086f1d46bdd6fab0cd366ad5da2aaac63b81fc54 |
| results/figures/main/FigEXP004_tau_estimators_v01.png | d39f48d844df065edd933d5fbbbcbf6893d55ad9ff9e9d1a3ffa478e53895db0 |
| results/figures/source_data/FigEXP004_tau_estimators_v01_source_data.csv | 16040f4949f1de74d21ddecadcfc0139d58473a595f906e9b170b5d73bfeea85 |
| experiments/EXP004_tau_profile/EXP004_warnings_v01.csv | 02eb2f67424d4413ee243973ad9f88fdb612101f52a63ada9ffa32d324379eaf |

File sizes: metrics 92181 bytes (360 x 27); summary 11444 bytes (60 x 21); figure pdf 21476, png 497833; source data 6464 (60 x 11); warnings 190; run stdout 872; stderr 0; pytest log 6984. 

Changed:
- modified src/marginmrf/01_marginmrf_mean_field_model.py: estimate_gradient only (vectorised 2x2 normal equations + singular lstsq fallback).
- added src/marginmrf/07_tau_estimators.py; added tests/93_test_gradient_vectorised.py, tests/99_test_tau_profile.py; added configs/EXP004_config_v01.json, scripts/13_run_tau_profile_estimators.py.
- new experiments/EXP004_tau_profile/: RUN_REPORT.md, EXP004_run_stdout_v01.txt, EXP004_run_stderr_v01.txt, EXP004_pytest_v01.txt, EXP004_warnings_v01.csv.
- new results/metrics/EXP004_tau_profile_metrics.csv, EXP004_summary_v01.csv; new results/figures/main/FigEXP004_tau_estimators_v01.pdf/.png; new results/figures/source_data/FigEXP004_tau_estimators_v01_source_data.csv.
- appended data/metadata/dataset_registry.csv SIM-EXP004 (only append; previous rows untouched; total 7 rows).
- appended 6 EXP004 output rows to results/OUTPUT_MANIFEST.csv (22 -> 28 rows); all 28 current hashes verified twice, mismatch 0; manifest sha256 after append before this report = 14f59dd10bc1f6cb650d9119ed38331bf5c4150583d414ee1653ffbe7a90450f.
- auto caches regenerated only.

## 10. Deviations, caveats, blockers

- 无新的执行 blocker。未联网、未安装、未删除、未 git commit；没有运行 01；没有覆盖 EXP001–EXP003。
- 任务 optional git init/commit 未执行（未获本次批准；git status 仍 not a git repository）。
- 新增 extra columns（median_gmag_band, amplitude_est, tau_status, profile_n_used, s_est_status, profile_m0_status, profile_true_s_status, profile_true_s_n_used）是为了审计；前 19 列严格按任务列表顺序。profile_a/b/rmse/tau_se/status 指 primary profile_mfield。
- 没有对 NaN 做填补或丢弃；v0/corrected 的 36 个 NaN 全部来自 spacing200 的 n_band<10（tau25 30/30；tau75 6/30）。这些在 summary 中 n_finite 明确列出。 
- spacing 50 的“floor 降低”是描述性的最低-tau bias；不是正式检测限定义。tau50 同时使 tau25 的 boundary AUC 从 0.980 降到 0.967，故不能称全面改善。
- profile 不是 uniform win：tau25/75/150 的 MAE 优于 v0，但 tau300 的 |bias| 69.08 大于 v0 9.37；profile_true_s 在 tau300 也有 -51.59，说明 profile form/sampling noise 有实质剩余。 
- 开发时一次 tests/99_test_tau_profile.py 断言错误（把 n_used 期待成 s.size=2001，忽略规定的 800um window；实际 1601），fix 只改测试断言；implementation 未变，重跑 3 passed。无其他失败。
- 未改 ground truth、v0 tau formula/threshold、score construction、model hyperparameters。

## 11. Acceptance checklist

- Gradient vectorisation equivalence (max abs 7.1e-15), singular test, legacy tau 168.985174012356 pass; full suite 15 passed. PASS.
- 360-row metrics with all estimator columns/statuses; 60-row summary with bias/MAE/RMSE/n_finite/n_total; contour context; figure + source; registry SIM-EXP004; manifest +6 rows. PASS.
- Report answers spacing100 profile vs v0 at25/75 (yes); spacing50 floor (halved, not zero); contour-error share (24.9% MAE gap at100; 75.1% profile form). PASS.
- No overwrite of old outputs; manifest 28 hashes validate. PASS.
