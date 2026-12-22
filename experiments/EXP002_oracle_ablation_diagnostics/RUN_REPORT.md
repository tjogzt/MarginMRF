# RUN_REPORT — TASK002 / EXP002 oracle-score ablation and tau estimator diagnostics

- Date: 2026-12-19 (Asia/Shanghai)
- Task file: docs/tasks/TASK002_exp002_oracle_ablation.md
- Status: analysis complete; there is a recorded forbidden-overwrite deviation/blocker (see §1 and §11)
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4 (app bundle CFBundleShortVersionString / CFBundleVersion)
- Permission preset actual: danger-full-access; approval prompts disabled
- Permission waiver: user instructed that the permission preset is not to be changed and the current preset should remain until the end of the project. This is treated as the TASK002 waiver.
- Platform: macOS 27.2.1 (26B131), arm64
- Environment snapshot: experiments/EXP002_oracle_ablation_diagnostics/environment_v01.txt

## 1. 中文摘要

EXP002 主分析已完成：3 geometries x 4 tau x 10 seeds x 2 score modes x 2 models = 480 fits，spacing 100 um。最终成功运行 exit code 0，约 19.3 s；480 行 metrics CSV 与 summary CSV 已生成，两个图及 source data 已生成，完整 pytest 通过。

**pc1 下 anisotropic advantage 仍然存在。** 在 120 个配对场景（4 tau x 3 geometries x 10 seeds）上，anisotropic - isotropic 的 boundary AUC 差：mean = 0.016201，median = 0.013387，fraction positive = 0.9833（118/120），95% bootstrap CI = [0.014299, 0.018208]，n_finite/n_total = 120/120。按 tau（每个 tau 30 个配对场景）的 mean difference 为 0.009857 / 0.012578 / 0.017246 / 0.025121（tau = 25/75/150/300 um），四个 CI 均大于 0。该优势在 pc1 下仍为正，但并非“大效应”：overall 0.0162 低于 oracle overall 0.0185。置信区间是重采样已有场景得到的描述性区间（seeds 跨 geometry/tau 复用），不是确证性推断；未做 p 值检验，也未做多重检验校正。

**Tau 偏差在 pc1 下更大，amplitude correction 有改善但不能消除偏差。** pc1 anisotropic mean tau bias（tau_est - tau_true，单位 um）按 tau 为 268.932 / 305.343 / 149.111 / 154.690（n_finite/n_total 均为 30/30），overall = 219.52 um（120/120）。amplitude-corrected estimator 的对应 bias 为 246.422 / 273.573 / 125.133 / 113.027，overall = 189.54 um（120/120）。oracle anisotropic overall 的 v0 bias = 108.48 um（117/120），corrected = 90.34 um（117/120）。因此 correction 使 bias 变小约 18-30 um，但残余 bias 仍大且为正；它不是去偏解。

**NaN 数量：480 个 fits 中 5 个 tau_est_um 为 NaN，tau_est_corrected_um 也为同一个 5 个 NaN。** 5 个全部是 geometry=infiltrative、tau_true_um=25、score_mode=oracle：anisotropic seeds 1,3,7（n_band=8,7,8）与 isotropic seeds 3,7（n_band=7,9）。tau_status 为 insufficient_band 的也是这 5 个；其余 475 个为 ok。pc1 无 NaN。按照 TASK001 的研究 lead 决定，NaN 不填补、不降低 threshold；v0 threshold 仍为 n_band>=10。

**Warnings：** 73800 条，全部 category=RuntimeWarning；按 message 恰为三分：divide by zero encountered in matmul、overflow encountered in matmul、invalid value encountered in matmul，各 24600 条。没有其它 warning category。所有 480 个 boundary_auc 值有限；最终成功的每次 fit 都通过 boundary_prob 和 m_field 全有限的 assertion。

**重大偏差/blocker（必须让研究 lead 知道）：** 运行 pytest 时没有指定路径，pytest 默认把 scripts/10_run_baseline_simulation_check.py（文件名以 _test.py 结尾）也收集并执行，重新生成（覆盖）了 TASK001 的四个输出文件。metrics CSV 和 PDF 的 sha256 改变了，PNG 与 source_data 的 sha256 未变但 mtime 被重写。重算后的报告口径数值（组均值、correlation、NaN）与 TASK001 报告一致。原字节没有找到可恢复的备份。已加 pytest.ini（testpaths=tests）阻止再次发生；本任务“do not overwrite any EXP001 output”的 forbidden 条款已被破坏，详见 §11，需研究 lead 判断是否影响验收。

## 2. 环境、权限与输入

| Item | Value |
| --- | --- |
| Model | DeepSeek Flash (deepseek-flash) |
| DSH version | 0.3.0-rc.4 |
| OS / architecture | macOS 27.2.1 (build 26B131), arm64 |
| Python | 3.12.7, /opt/anaconda3/bin/python3 (CPython) |
| numpy | 2.2.6 |
| scipy | 1.13.1 |
| pandas | 2.3.3 |
| scikit-learn | 1.6.1 |
| matplotlib | 3.9.3 |
| pytest | 8.3.5 |
| NumPy BLAS / LAPACK | Apple Accelerate (numpy.show_config) |

- 读取了 AGENTS.md、docs/tasks/TASK002_exp002_oracle_ablation.md、PROJECT_RULES.md、DATA_POLICY.md，以及 TASK002 指定的 src/marginmrf/01_marginmrf_mean_field_model.py、src/marginmrf/03_tissue_margin_simulator.py、scripts/10_run_baseline_simulation_check.py 和 experiments/EXP001_simulation_width_recovery/RUN_REPORT.md。
- 权限：实际为 danger-full-access / approval prompts disabled。执行前已经指出一次；用户随后要求在项目内保持当前权限、直到工程结束，视为 TASK002 的 waiver。未请求 sandbox escalation，所有写入均在 MarginMRF 工作区内。
- 无网络访问、无数据下载、无 package 安装/升级、无删除文件、无 computer use、无 git init/commit/push。开始和结束时 git status 均报 “not a git repository”。
- 除 §11 所述的意外 pytest 触发外，未主动改动 03_tissue_margin_simulator.py 或 scripts/10_run_baseline_simulation_check.py 的内容；v0 tau_est 公式和 threshold 未改动。

## 3. 代码和配置改动

### 3.1 src/marginmrf/01_marginmrf_mean_field_model.py — 仅新增 diagnostics 字段

v0 的 tau_est 行保持原样：

~~~
band = np.abs(m_field) < 0.35
tau_est = float(1.0/np.median(gmag[band])) if band.sum()>=10 else float("nan")
~~~

紧接着新增（current 01_marginmrf_mean_field_model.py lines 96-103）：

~~~
n_band = int(band.sum())
median_gmag_band = (float(np.median(gmag[band])) if n_band > 0
                     else float("nan"))
amplitude_est = float((np.percentile(m_field, 98)
                       - np.percentile(m_field, 2)) / 2.0)
tau_est_corrected_um = (amplitude_est / median_gmag_band
                         if n_band >= 10 else float("nan"))
tau_status = "ok" if n_band >= 10 else "insufficient_band"
~~~

fit_predict 现在额外返回 n_band、median_gmag_band、amplitude_est、tau_est_corrected_um、tau_status。未改变任何既有返回值的计算行；v0 阈值仍为 10、band 仍为 abs(m_field)<0.35。

### 3.2 tests/95_test_model_diagnostics.py — 新增 3 tests

- test_diagnostics_keys_and_formulas：五个 keys 存在；n_band 为 int 且等于 sum(abs(m_field)<0.35)；tau_status=ok；median_gmag_band 和 amplitude_est 有限；tau_est_corrected_um == amplitude_est/median_gmag_band。
- test_tau_status_insufficient_band_known_exp001_nan_case：infiltrative/tau=25/seed=1/anisotropic 的 n_band<10、tau_status=insufficient_band、tau_est_um 与 tau_est_corrected_um 均为 NaN。
- test_v0_tau_est_unchanged_against_exp001_csv：读 EXP001 CSV，expected=168.985174012356；重新拟合 infiltrative/tau=75/seed=0/anisotropic/oracle 得到 168.985174012356，relative error 0.0（<1e-6）。该例 n_band=41、tau_status=ok、tau_est_corrected_um=157.20169462489505。

### 3.3 configs/EXP002_config_v01.json

runner 读取该 JSON。主要字段：geometries=[compact,infiltrative,multifocal]；tau_true_um=[25,75,150,300]；seeds=[0..9]；spacing_um=100.0；score_modes=[oracle,pc1]；models=[anisotropic,isotropic]；simulation={extent_um:1500.0,n_genes:60,noise:0.35}；model_params={n_domains:4,beta0:0.45,kappa:1.5,lambda_couple:0.6,n_iter:40,knn_k:6,kmeans_n_init:10,n_components:6}；diagnostics={band_abs_m_field_lt:0.35,min_band_nodes:10,amplitude_percentiles:[2,98]}；bootstrap={n_resamples:10000,rng_seed:0,ci_level:0.95,ci_method:percentile,unit:paired_scenario}；figure_example={geometry:infiltrative,tau_true_um:75,seed:0,score_mode:pc1,model:anisotropic}；scale_bar_um=500.0；n_fits=480；inferential_status=descriptive_not_confirmatory。bootstrap 对每个 score_mode x tau group 和 overall group 各自新建 np.random.default_rng(0)。

### 3.4 scripts/11_run_oracle_ablation.py

- 读取 config；oracle 传 sim["malignant_score"]，pc1 传 malignant_score=None；其余 input 相同。
- 用 warnings.catch_warnings(record=True) + simplefilter("always") 包住 fit loop；用 Counter 统计 category/message；写 EXP002_warnings_v01.csv；不逐条打印 warning。
- 每个 fit 后 assert np.isfinite(boundary_prob).all() 与 np.isfinite(m_field).all()，并校验 boundary_auc 有限；失败会直接 raise 保留 traceback。
- 写 480 行 results/metrics/EXP002_ablation_metrics.csv，列顺序与 TASK002 完全一致：geometry, tau_true_um, seed, spacing_um, score_mode, model, boundary_auc, tau_est_um, tau_est_corrected_um, n_band, median_gmag_band, amplitude_est, tau_status。
- 写 results/metrics/EXP002_summary_v01.csv（8 行 = 2 score_mode x 4 tau）；score_mode=all 的 overall 汇总另写 results/metrics/EXP002_summary_overall_v01.csv（2 行，tau_true_um="all"，n=120 pairs/score_mode）；另写 results/metrics/EXP002_tau_diagnostics_v01.csv（16 行 = score_mode x tau x model）。
- summary 中每个 mean 都带 n_finite/n_total；CI 是 10000 次 percentile bootstrap，每次对 score_mode x tau 的 30 个配对场景有放回重采，每个 group 重新用 default_rng(0)。
- 图：FigEXP002_example_field_v01（pdf+png，三联图、每 panel 500 um scale bar、PuOr_r 和 magma）与 FigEXP002_paired_auc_diff_v01（pdf+png，每个 tau 30 个场景散点 + mean 菱形 + bootstrap CI whisker；oracle 橙、pc1 蓝）；source data 写在 results/figures/source_data/。
- 新增 pytest.ini：

~~~
[pytest]
testpaths = tests
python_files = test_*.py
~~~

它把 pytest 收集限制在 tests/，防止 scripts/10_run_baseline_simulation_check.py 的 *_test.py 后缀再次被当作 test module 执行。

## 4. 精确命令、运行与测试

### 4.1 解析与语法检查

~~~
$ python3 -m py_compile scripts/11_run_oracle_ablation.py
py_compile_ok
~~~

### 4.2 EXP002 主命令

最终成功命令：

~~~
$ python3 scripts/11_run_oracle_ablation.py
warnings captured: 73800 total
warnings by category: {'RuntimeWarning': 73800}
warnings by category and message:
  24600  RuntimeWarning | divide by zero encountered in matmul
  24600  RuntimeWarning | invalid value encountered in matmul
  24600  RuntimeWarning | overflow encountered in matmul
validated metrics rows: 480
NaN tau_est_um: 5 NaN tau_est_corrected_um: 5
n_band<10 rows: 5
summary rows: 8 overall rows: see file tau diagnostic rows: 16
metrics: results/metrics/EXP002_ablation_metrics.csv
summary: results/metrics/EXP002_summary_v01.csv
summary_overall: results/metrics/EXP002_summary_overall_v01.csv
tau_diagnostics: results/metrics/EXP002_tau_diagnostics_v01.csv
warnings_summary: experiments/EXP002_oracle_ablation_diagnostics/EXP002_warnings_v01.csv
figures: results/figures/main/FigEXP002_example_field_v01 results/figures/main/FigEXP002_paired_auc_diff_v01
elapsed_seconds: 19.348
EXP002 complete
~~~

stdout 存为 experiments/EXP002_oracle_ablation_diagnostics/EXP002_run_stdout_v01.txt；stderr 为空（0 bytes）。成功运行先经过：首轮 480 fits 后 build_summaries 因 pivot index 少了 tau_true_um 报 ValueError；完整 traceback 见 experiments/EXP002_oracle_ablation_diagnostics/FAILED_RUN_01_TRACEBACK.txt。修改为 index=["geometry","tau_true_um","seed"] 后通过。首轮失败前已生成 480 行 metrics 和 73800 条警告，修好后重新完整运行。

为使重跑可复现，CSV 写入采用 float_format="%.12g"（全精度计算仍为 float64；仅是存储舍入）。在 full-float 写法下重跑有 last-bit 差异，最大相对差 4.86e-16（tau_est_um）、4.34e-16（median_gmag_band）；采用 %.12g 后连续两次完整运行得到的四个 metrics CSV 的 sha256 完全相同。

### 4.3 最终测试

~~~
$ python3 -m pytest -q
....                                                                     [100%]
=============================== warnings summary ===============================
...
4 passed, 48 warnings in 1.06s
~~~

exit code 0。4 tests = 1 个原有 97_test_simulate.py + 3 个新增 95_test_model_diagnostics.py。日志见 EXP002_pytest_v01.txt。失败/异常均已记录；最终测试无失败。此 48 warnings 也是已知 Apple Accelerate matmul RuntimeWarning，未出现新 category。

### 4.4 对配置和产物的核对

- 480 行；无重复 key（geometry,tau_true_um,seed,score_mode,model）；boundary_auc 480/480 finite。
- tau_status：ok=475，insufficient_band=5；tau_status 与 n_band>=10 一致。
- tau_est_corrected_um 与 amplitude_est/median_gmag_band 公式一致（注意 n_band<10 时 NaN）。
- v0 tau_est_um 与 1/median_gmag_band（n_band>=10）/NaN 一致。
- 最终运行通过所有上述 validate_outputs 检查和 finite assertions；没有触发 assertion 失败。

## 5. Headline：paired boundary AUC difference by score_mode and tau

n = 30 paired scenarios per (score_mode, tau)：3 geometries x 10 seeds。d = boundary_auc(anisotropic) - boundary_auc(isotropic)，逐场景配对。下面是 mean / median / fraction d>0 / percentile bootstrap 95% CI / n_finite-n_total。

| score_mode | tau um | mean diff | median diff | frac positive | CI95 low | CI95 high | n finite/total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| oracle | 25 | 0.021756 | 0.021350 | 1.0000 | 0.020251 | 0.023248 | 30/30 |
| oracle | 75 | 0.017819 | 0.016868 | 1.0000 | 0.015819 | 0.019851 | 30/30 |
| oracle | 150 | 0.014777 | 0.015366 | 1.0000 | 0.011921 | 0.017825 | 30/30 |
| oracle | 300 | 0.019570 | 0.020967 | 0.9333 | 0.015024 | 0.024024 | 30/30 |
| pc1 | 25 | 0.009857 | 0.009724 | 0.9667 | 0.008033 | 0.011671 | 30/30 |
| pc1 | 75 | 0.012578 | 0.011516 | 1.0000 | 0.010596 | 0.014593 | 30/30 |
| pc1 | 150 | 0.017246 | 0.015465 | 1.0000 | 0.014480 | 0.020087 | 30/30 |
| pc1 | 300 | 0.025121 | 0.021839 | 0.9667 | 0.020161 | 0.030548 | 30/30 |

Overall（per score_mode, 120 paired scenarios）：

| score_mode | n | mean diff | median diff | frac positive | CI95 low | CI95 high | mean AUC aniso | mean AUC iso |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| oracle | 120 | 0.018480 | 0.019343 | 0.9833 | 0.016899 | 0.020037 | 0.878196 | 0.859716 |
| pc1 | 120 | 0.016201 | 0.013387 | 0.9833 | 0.014299 | 0.018208 | 0.742652 | 0.726452 |

Mean boundary AUC per model（完整值在 EXP002_summary_v01.csv）：

| score_mode | tau um | mean AUC anisotropic | mean AUC isotropic |
| --- | ---: | ---: | ---: |
| oracle | 25 | 0.9550 | 0.9332 |
| oracle | 75 | 0.9346 | 0.9168 |
| oracle | 150 | 0.8646 | 0.8499 |
| oracle | 300 | 0.7586 | 0.7390 |
| pc1 | 25 | 0.8461 | 0.8362 |
| pc1 | 75 | 0.7850 | 0.7724 |
| pc1 | 150 | 0.7069 | 0.6897 |
| pc1 | 300 | 0.6326 | 0.6075 |

对每个 AUC mean，n_finite/n_total = 30/30（per tau per model）和 120/120（overall per model，both score modes）。fraction positive 的 scenario 计数：oracle 25/75/150/300 = 30/30, 30/30, 30/30, 28/30（2 个 negative）；pc1 = 29/30（1 个 tie）, 30/30, 30/30, 29/30（1 个 negative）。这些是按场景的均值/中位数/CI，描述性；seeds 跨 geometry/tau 复用，不是独立样本，所以 CI 不用于确证性声明。没有 p 值，也没有 multiple-testing correction。

**Plain statement:** pc1 下 anisotropic advantage survives：4 个 tau 的 mean paired AUC difference 都 >0，且 bootstrap CI 都 >0；120 个配对场景中 118 个为正。它在 pc1 下存在但幅度小（overall 0.0162 AUC），且依赖对当前 4 tau/3 geometry/10 seeds 的设计。

## 6. Tau bias（v0 和 amplitude-corrected）及 n_finite/n_total

bias = estimate - tau_true；单位 um。除括号内注明外，n_finite/n_total = 30/30。以下数值单位 um。

### 6.1 v0 tau_est_um bias

| score_mode | tau um | anisotropic mean bias | isotropic mean bias |
| --- | ---: | ---: | ---: |
| oracle | 25 | 120.718 (27/30) | 121.251 (28/30) |
| oracle | 75 | 99.485 (30/30) | 100.477 (30/30) |
| oracle | 150 | 110.470 (30/30) | 112.095 (30/30) |
| oracle | 300 | 104.456 (30/30) | 110.089 (30/30) |
| pc1 | 25 | 268.932 (30/30) | 266.961 (30/30) |
| pc1 | 75 | 305.343 (30/30) | 310.636 (30/30) |
| pc1 | 150 | 149.111 (30/30) | 148.430 (30/30) |
| pc1 | 300 | 154.690 (30/30) | 139.413 (30/30) |

### 6.2 amplitude-corrected tau_est_corrected_um bias

| score_mode | tau um | anisotropic mean corrected bias | isotropic mean corrected bias |
| --- | ---: | ---: | ---: |
| oracle | 25 | 109.463 (27/30) | 110.133 (28/30) |
| oracle | 75 | 87.331 (30/30) | 88.448 (30/30) |
| oracle | 150 | 93.100 (30/30) | 94.824 (30/30) |
| oracle | 300 | 73.365 (30/30) | 78.939 (30/30) |
| pc1 | 25 | 246.422 (30/30) | 244.918 (30/30) |
| pc1 | 75 | 273.573 (30/30) | 278.998 (30/30) |
| pc1 | 150 | 125.133 (30/30) | 124.832 (30/30) |
| pc1 | 300 | 113.027 (30/30) | 99.625 (30/30) |

### 6.3 Overall (120 scenarios per model per score_mode)

| score_mode | model | v0 mean bias (n_finite/n_total) | corrected mean bias (n_finite/n_total) |
| --- | --- | ---: | ---: |
| oracle | anisotropic | 108.48 (117/120) | 90.34 (117/120) |
| oracle | isotropic | 110.80 (118/120) | 92.80 (118/120) |
| pc1 | anisotropic | 219.52 (120/120) | 189.54 (120/120) |
| pc1 | isotropic | 216.36 (120/120) | 187.09 (120/120) |

Bias 的完整精确值在 EXP002_summary_v01.csv 和 EXP002_summary_overall_v01.csv。Tau estimator diagnostic（n_band、median_gmag_band、amplitude_est）在每个 fit 的 rows 里，另有按 score_mode/tau/model 的 16 行 summary 在 EXP002_tau_diagnostics_v01.csv。

结论：amplitude correction 把 bias 降低约 18-30 um（例如 pc1 aniso overall 219.52 -> 189.54），但残余 bias 仍然很大且在 pc1 下明显比 oracle 更大；它不是一个已校准的 tau 估计器（TASK003 的 estimator redesign 仍需做）。

## 7. n_band distribution 和 NaN 数量

n_band 定义为 abs(m_field)<0.35 的节点数，threshold 10。以下按 score_mode x tau 合并两个 models，n=60；per-model（n=30）的完整值在 EXP002_tau_diagnostics_v01.csv。

| score_mode | tau um | n | n_band mean | median | min | max | n_band<10 | NaN tau_est_um | NaN corrected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| oracle | 25 | 60 | 19.32 | 22.0 | 7 | 28 | 5 | 5 | 5 |
| oracle | 75 | 60 | 49.73 | 51.0 | 38 | 61 | 0 | 0 | 0 |
| oracle | 150 | 60 | 95.98 | 96.5 | 76 | 117 | 0 | 0 | 0 |
| oracle | 300 | 60 | 162.53 | 161.5 | 138 | 186 | 0 | 0 | 0 |
| pc1 | 25 | 60 | 101.43 | 87.0 | 43 | 315 | 0 | 0 | 0 |
| pc1 | 75 | 60 | 128.52 | 103.0 | 61 | 670 | 0 | 0 | 0 |
| pc1 | 150 | 60 | 128.62 | 122.5 | 83 | 249 | 0 | 0 | 0 |
| pc1 | 300 | 60 | 186.98 | 165.5 | 102 | 356 | 0 | 0 | 0 |

NaN 总计 5/480 个 tau_est_um（以及同 5 个 tau_est_corrected_um）。五行是：

| geometry | tau_true_um | seed | score_mode | model | boundary_auc | n_band | tau_status |
| --- | ---: | ---: | --- | --- | ---: | ---: | --- |
| infiltrative | 25 | 1 | oracle | anisotropic | 0.960339 | 8 | insufficient_band |
| infiltrative | 25 | 3 | oracle | anisotropic | 0.953999 | 7 | insufficient_band |
| infiltrative | 25 | 3 | oracle | isotropic | 0.934048 | 7 | insufficient_band |
| infiltrative | 25 | 7 | oracle | anisotropic | 0.956104 | 8 | insufficient_band |
| infiltrative | 25 | 7 | oracle | isotropic | 0.933014 | 9 | insufficient_band |

5 个 NaN 均未被填补、未被丢弃、threshold 未调低。tau_status 总体：ok=475，insufficient_band=5。pc1 没有 NaN。相比 TASK001 的 1/72 NaN，本任务增加了 seeds（10 instead of 3），所以 oracle tau=25 组在 30 个 fits 中出现 5 个 insufficient_band。

## 8. Warnings

全部通过 warnings.catch_warnings(record=True) 在 fit loop 捕获并计数（simplefilter("always")），未逐条打印。

| category | message | count |
| --- | --- | ---: |
| RuntimeWarning | divide by zero encountered in matmul | 24600 |
| RuntimeWarning | invalid value encountered in matmul | 24600 |
| RuntimeWarning | overflow encountered in matmul | 24600 |

总计 73800，唯一 category 为 RuntimeWarning。没有其它 warning category。消息都来自已知的 Apple Accelerate matmul 路径（03_tissue_margin_simulator.py:55、01_marginmrf_mean_field_model.py:88、sklearn extmath.py:203、sklearn _kmeans.py:237）。TASK001 的 756 条是默认 filter 下的较少输出；本任务用 simplefilter("always") 保留所有重复事件。所有 finite boundary_prob/m_field assertion 通过；未观察到其它 warning。

## 9. Figures 与 source data

- results/figures/main/FigEXP002_example_field_v01.pdf / .png — triptych for infiltrative, tau=75, seed=0, pc1, anisotropic；三幅图分别为 True malignant field、MarginMRF field、Boundary probability；每幅 Panel 有画在图上的 500 um scale bar；field 用 PuOr_r、boundary probability 用 magma。图题中 boundary AUC=0.7568。PNG 为 3000x960 左右（按 300 dpi 导出）。
- results/figures/main/FigEXP002_paired_auc_diff_v01.pdf / .png — 左 oracle / 右 pc1，每个 tau 有 30 个场景的 paired AUC difference 散点、mean 菱形和 95% bootstrap CI whisker，虚线 0；副标题明确 descriptive、seeds reused、not confirmatory。
- results/figures/source_data/FigEXP002_example_field_v01_source_data.csv — 961 rows；columns: geometry, tau_true_um, seed, score_mode, model, x_um, y_um, m_true, m_field, boundary_prob, signed_distance_um, boundary_true。
- results/figures/source_data/FigEXP002_paired_auc_diff_v01_source_data.csv — 240 rows = 8 score_mode×tau groups × 30 scenarios；包含 anisotropic_boundary_auc、isotropic_boundary_auc、paired_auc_diff 以及 group mean/median/frac/CI/n 列。
- 两图均已经打开目视检查。第一次生成的 paired 图脚注重叠，已改图题重绘；重绘不改数据。

## 10. 文件清单与 sha256

### 10.1 Metrics 与 figures 的 sha256

| File | bytes | sha256 |
| --- | ---: | --- |
| results/metrics/EXP002_ablation_metrics.csv | 56563 | 89c9344415a6364f3d85aa54243fb4c8f3bb9023715dd1533dc70e6377e9063f |
| results/metrics/EXP002_summary_v01.csv | 2877 | a882705a825eb24d336a297e651955e0e1fa6aa8a7175862041983318b70ba10 |
| results/metrics/EXP002_summary_overall_v01.csv | 1395 | 0edc886384e797bb8ac0cc7776827e88083e4616119a8d7463e921834357c211 |
| results/metrics/EXP002_tau_diagnostics_v01.csv | 2004 | 272de9e9d5cb7213c246b3fc0533120f32c5a9afee1af0f5fd1b3ffd4c66ea65 |
| results/figures/main/FigEXP002_example_field_v01.pdf | 45682 | f90294b672d207566efd960c6504af05bc71402d7ce6700d21b773593a326ca7 |
| results/figures/main/FigEXP002_example_field_v01.png | 994186 | 1b24b1eecb275e8467319879576050306960cab84e78b9fd259fa381fc4e67b0 |
| results/figures/main/FigEXP002_paired_auc_diff_v01.pdf | 23538 | 050daa846fd446c359e96a2f37095da7849e2b189c878e41849e83372a41015f |
| results/figures/main/FigEXP002_paired_auc_diff_v01.png | 222595 | ed58b59dfc01adbf8e25d1dcb952c5883f895d7d284c83291f5e57e79f5621d7 |
| results/figures/source_data/FigEXP002_example_field_v01_source_data.csv | 106167 | b7284b044c5fa0374b3d503e093c80af8f938a266c44657d260a312196fd5b03 |
| results/figures/source_data/FigEXP002_paired_auc_diff_v01_source_data.csv | 35980 | 8b8ac3cd1d76ebc88f5e5a0d8cbe47ad659b9ba243c9e1ca42aabea18033c542 |

这些 sha256 是最终运行（%.12g 存储 + 最后一次重跑）后的值。连续两次完整运行的四个 metrics CSV sha256 相同（89c934..., a882705..., 0edc886..., 272de9...）。

### 10.2 Created / changed

Created:
- configs/EXP002_config_v01.json
- scripts/11_run_oracle_ablation.py
- tests/95_test_model_diagnostics.py
- pytest.ini
- experiments/EXP002_oracle_ablation_diagnostics/environment_v01.txt
- experiments/EXP002_oracle_ablation_diagnostics/RUN_REPORT.md (this file)
- experiments/EXP002_oracle_ablation_diagnostics/EXP002_run_stdout_v01.txt
- experiments/EXP002_oracle_ablation_diagnostics/EXP002_run_stderr_v01.txt (0 bytes)
- experiments/EXP002_oracle_ablation_diagnostics/EXP002_warnings_v01.csv
- experiments/EXP002_oracle_ablation_diagnostics/EXP002_pytest_v01.txt
- experiments/EXP002_oracle_ablation_diagnostics/FAILED_RUN_01_TRACEBACK.txt
- results/metrics/EXP002_ablation_metrics.csv, EXP002_summary_v01.csv, EXP002_summary_overall_v01.csv, EXP002_tau_diagnostics_v01.csv
- results/figures/main/FigEXP002_example_field_v01.{pdf,png}, FigEXP002_paired_auc_diff_v01.{pdf,png}
- results/figures/source_data/FigEXP002_example_field_v01_source_data.csv, FigEXP002_paired_auc_diff_v01_source_data.csv

Changed:
- .gitignore：追加 .venv/ 和 .pytest_cache/。
- data/metadata/dataset_registry.csv：追加 SIM-EXP001 与 SIM-EXP002 两行（原有 HER2ST / HEST-1k 行未改；行都有 14 个字段）。
  - SIM-EXP001: cancer_type=simulated, platform=in_silico, accession=internal, licence=internal, annotation_type=ground_truth_by_construction, notes 含 generator=src/marginmrf/03_tissue_margin_simulator.py; geometries=compact|infiltrative|multifocal; tau_um=25|75|150|300; spacing_um=100; seeds=0-2; score_mode=oracle; n_fits=72。
  - SIM-EXP002: 同前，但 seeds=0-9; score_modes=oracle|pc1; n_fits=480。
- src/marginmrf/01_marginmrf_mean_field_model.py：仅新增上述 diagnostics 字段与公式；v0 tau_est 行未动。
- 缓存自动生成/更新: src/marginmrf/__pycache__、tests/__pycache__、scripts/__pycache__、.pytest_cache；pytest 意外 import 10_run_baseline_simulation_check.py 产生的 scripts/__pycache__/01_simulate_and_test.cpython-312-pytest-8.3.5.pyc。
- **意外**：EXP001 输出被 pytest 触发重写，见 §11。

Not changed by us: scripts/10_run_baseline_simulation_check.py、src/marginmrf/03_tissue_margin_simulator.py、78_bootstrap_project.py、AGENTS.md 内容；DATA_POLICY.md / PROJECT_RULES.md 未改。

## 11. Deviations、incidents 与 blockers

### B1（最重要）— pytest 默认收集导致 EXP001 输出被覆盖

- 触发：在加入 95_test_model_diagnostics.py 后，运行了 python3 -m pytest -q（未限定 tests 路径）。pytest 默认会收集文件名匹配 *_test.py 的模块，因此把 scripts/10_run_baseline_simulation_check.py 当成 test module import，执行了它的模块级 loop 和绘图，重写了 TASK001 的四个输出。之后重复的 pytest 运行也再次发生。最终已定位原因。
- 证据（TASK002 开始前→现在）：
  - results/metrics/EXP001_simulation_metrics.csv: sha256 596b3cc895c7e4967ceecaed9296008e02605471fe6b089f49edaa9e10fc06b3 -> ec2fcc44c98894df4f9775be78bb612ae190b82231cfc0f7ce9f73cbef255a0f；size 4682 -> 4681；mtime 变为 22:00:29。
  - results/figures/main/FigEXP001_simulation_margin_field_v01.pdf: 7af5e966f630a71e3a4f2ba8c376af4d39ffd3c1fa154997e16e013643af191d -> abbe9eb12e0d8f671a765f6da271f9ace5244583e3c02312fd170162513952a6；mtime 22:00:30，PDF CreationDate 变为 D:20261219220030+08'00'。
  - PNG 仍 b3601c086810fa8dac5a7941a306faef083fdc794c3be073f1bacb8050c9311e；source_data 仍 035e0f6ec52009b880892406349adc430e7aba042264079405ccef3b2440688a；但 mtime 都被重写为 22:00:30。
  - 复算后的 EXP001 报告口径数值与 TASK001 一致（anisotropic AUC 0.960/0.940/0.873/0.767，isotropic 0.939/0.922/0.854/0.739，correlation 0.985，NaN 1）。我无法验证原始文件的完整字节内容；但 group means/corr 一致，故不是分析结论改变。
- 恢复尝试：没有找到已存在的备份/时间机器 snapshot。没有做任何“伪恢复”，因为没有可靠的原字节来源。不能声称恢复到原状。
- 立即 mitigating：新增 pytest.ini 设 testpaths=tests、python_files=test_*.py；又运行了一次 python3 -m pytest -q，并确认跑后 EXP001 的四个 hash 与跑前完全一致（当前值）。后续在 tests 里运行测试不会再触发 10_run_baseline_simulation_check.py。
- 影响：TASK002 的 forbidden 条款 “Do not overwrite any EXP001 output” 被意外违反。需要研究 lead 决定验收处理。TASK002 的 EXP002 数值结果没有使用 EXP001 结果作为输入（除了 v0 回归 test 只读），故 EXP002 主结果不受此影响；TASK001 报告中的 3 位数字仍与现在一致。

### B2 — 首次 summary 运行 ValueError（已修复并保留 traceback）

首次完整运行在写完 480 行 metrics 后，在 overall summary 的 pivot 处失败：
ValueError: Index contains duplicate entries, cannot reshape。原因：按 score_mode 的 overall block 中 (geometry,seed) 在 4 个 tau 上重复，pivot index 没含 tau_true_um。修复：index=[geometry,tau_true_um,seed]。完整 traceback 在 FAILED_RUN_01_TRACEBACK.txt。修后 exit code 0；最终产出完整。

### B3 — Permission preset

实际 danger-full-access / approval prompts disabled，不同于 AGENTS.md 的 expected preset。用户已被提示，并要求在项目内保持当前权限、不再改变，故记录为 waiver。没有升级权限请求。

### B4 — 数值可重复性

full-float 多次运行的最低位差异最大相对 4.86e-16；不是科学上的差异。改用 %.12g 存储后连续两次运行四个 metrics CSV 的 sha256 完全一致。该处理只影响 CSV 的输出位数（12 significant figures），不影响计算。此处作为偏差说明，不是 blocker。

### B5 — 其他合理补充 / 不作为 blocker

- 新增的 pytest.ini 不在 TASK002 编号步骤里，但防止上述事故再次发生。
- 新增 summary_overall 和 tau_diagnostics 两个辅助 CSV、warnings summary 和 logs 也超出最低要求，用于把 120 场景 overall 和 n_band 分布记录下来。
- 未 git init/commit（TASK002 step 7 optional 且未获本次明确批准）；git status 仍为 not a git repository。
- 没有更改科学定义/endpoint；没有改 03_tissue_margin_simulator.py、v0 tau 公式或 threshold，也没有 impute/drop NaN。
- .gitignore + registry housekeeping 已完成；HER2ST/HEST-1k 未改。

## 12. Acceptance checklist

- Tests：4 passed，包含新 diagnostics test 和 v0 tau regression（168.985174012356 exact 匹配；relative error 0.0）。PASS。
- 480-row metrics CSV 有指定 13 列，无重复、boundary_auc 全有限。PASS。
- summary CSV 有 per score_mode x tau 的 mean AUC、paired diff mean/median/fraction positive/CI，以及 v0/corrected bias 和 n_finite/n_total。PASS。
- 两图存在，example field 有 500 um scale bar on each panel；两图 source data 存在并有 961 与 240 行。PASS。
- Registry 和 .gitignore housekeeping 完成，HER2ST/HEST-1k 未动。PASS。
- RUN_REPORT 回答了 pc1 advantage survives（是，mean 0.016201，CI 0.014299-0.018208）与 tau bias before/after（pc1 aniso 219.52 -> 189.54 um，oracle 108.48 -> 90.34 um）。PASS。
- **Forbidden “Do not overwrite any EXP001 output”：FAIL（意外，见 B1）。** 因此整体状态不是“完全无偏差通过”；需要 lead 处理此 blocker。
