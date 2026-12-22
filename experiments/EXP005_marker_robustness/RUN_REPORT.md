# RUN_REPORT — TASK005 / EXP005 marker panel robustness

- Date: 2026-12-20 (Asia/Shanghai)
- Task file: docs/tasks/TASK005_exp005_marker_robustness.md
- Status: completed; no unresolved execution blocker
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4
- Permission preset actual: danger-full-access; approval prompts disabled; standing user waiver applies
- Platform: macOS 27.2.1 (26B131), arm64
- Python 3.12.7 at /opt/anaconda3/bin/python3; numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, scikit-learn 1.6.1, matplotlib 3.9.3, pytest 8.3.5

## 1. 中文摘要

TASK005 已完成：固定 loadings、spacing 100 um、3 geometries x 4 tau x 10 seeds = 120 scenarios，8 个预注册 conditions，2 models，共 **1920 fits**。每 scenario 只 simulate 一次；每 condition 用其 marker panel / extra noise、共有 16 fits。1920 行 metrics、40 行 summary、figure、source data、registry、manifest 均已生成；完整 pytest 为 **17 passed**。

**Headline by condition (overall, 120 paired scenarios)**：mean AUC aniso、AUC iso、paired AUC difference (aniso − iso, mean [95% CI])、fraction positive、score corr、tau profile bias / MAE（anisotropic）。

| condition | mean AUC aniso | mean AUC iso | paired diff mean [95% CI] | frac + | score corr | tau bias | tau MAE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| baseline | 0.9356 | 0.9232 | 0.0124 [0.0115, 0.0133] | 0.983 | 0.9846 | -6.33 | 34.41 |
| k2 | 0.9119 | 0.9027 | 0.0092 [0.0084, 0.0100] | 0.967 | 0.9702 | -0.82 | 42.01 |
| k4 | 0.9105 | 0.9004 | 0.0101 [0.0092, 0.0109] | 0.975 | 0.9650 | 2.59 | 39.61 |
| contam25 | 0.9287 | 0.9153 | 0.0135 [0.0126, 0.0143] | 0.983 | 0.9847 | 3.11 | 32.91 |
| contam50 | 0.9126 | 0.8929 | 0.0197 [0.0186, 0.0208] | 0.992 | 0.9721 | 13.05 | 29.03 |
| noise035 | 0.9237 | 0.9098 | 0.0139 [0.0129, 0.0149] | 0.983 | 0.9801 | -6.34 | 35.32 |
| noise070 | 0.9012 | 0.8838 | 0.0174 [0.0160, 0.0187] | 0.992 | 0.9679 | -6.79 | 37.41 |
| combined | 0.8770 | 0.8656 | 0.0114 [0.0103, 0.0125] | 0.950 | 0.9232 | 10.47 | 50.07 |

**AUC loss vs baseline（loss = baseline − condition；正=更差）**：k2 0.0237、k4 0.0251、contam25 0.0069、contam50 0.0230、noise035 0.0119、noise070 0.0344、combined 0.0586。**单轴中 noise070 的 AUC 损失最大（0.0344，约基线 3.7%）**；combined 最差（0.0586）。**paired-diff loss vs baseline（baseline−condition，正=advantage 变小）**：k2 +0.0032、k4 +0.0024、contam25 −0.0011、contam50 −0.0073、noise035 −0.0015、noise070 −0.0050、combined +0.0010。即 contamination/noise 多数反而使 paired advantage 变大（isotropic降解更多）；k2、k4、combined 使其略小。

**Combined condition：** AUC aniso 0.8770、iso 0.8656；paired AUC difference = 0.0114，95% CI [0.0103, 0.0125]，fraction positive = 0.950（114/120）。**anisotropic advantage 在 combined 下仍存活**（CI 不含 0；由 0.0124 仅降到 0.0114）。**tau monotonicity 也存活**：combined 的 mean tau profile 为 87.33 / 117.67 / 164.62 / 222.27（tau 25/75/150/300，严格递增；baseline 64.08/91.41/138.26/230.92）。全部 8 conditions 的 mean tau profile 都单调递增。combined 的 tau profile bias=10.47（MAE 50.07），比 baseline bias −6.33、MAE 34.41 更差；按 |bias|，单轴最大为 contam50 的 13.05；按 MAE，单轴最大为 k2 的 42.01。

**NaN/status：** 所有 1920 行 tau_status 都是 ok，boundary_auc / score_corr_mtrue / n_band / tau_v0_um 无 NaN。tau_profile_mfield_um 仅在 isotropic 的 960 行按设计为 NaN（profile 只在 anisotropic fits 上计算），anisotropic 的 960 行全部 finite；profile_status 为 anisotropic 960 个 ok + isotropic 960 个 not_applicable_isotropic。所有 condition 的 overall tau_profile n_finite/n_total=120/120；所有 condition×tau =30/30。**Warnings：294120 条**，全 RuntimeWarning（三个 matmul 消息各 98040 条），无其它 category。实际 exit 0，stderr 0 bytes。

**Baseline sanity check：** baseline 的 boundary_auc、n_band、tau_v0_um 与 EXP003 marker/anisotropic 的 120 行 max abs diff = 0.0；baseline tau profile bias 与 EXP004 spacing100 profile_mfield bias per tau 差 4.6e-8（浮点存储舍入）。未运行 01 脚本；manifest 28 → 34 行，34/34 hash 有效，旧 28 行 byte prefix hash 完全未变。

## 2. 环境、权限、约束

- 已读 AGENTS.md、docs/tasks/TASK005_exp005_marker_robustness.md、PROJECT_RULES.md、DATA_POLICY.md、EXP003/EXP004 RUN_REPORT、03_tissue_margin_simulator.py、02_boundary_score_constructions.py、01_marginmrf_mean_field_model.py、07_tau_estimators.py。
- 实际权限 danger-full-access / approval prompts disabled；standing waiver。无 escalation。
- 无网络、无下载、无安装/升级、无删除、无 computer use、无 git init/commit。git status 开始与结束均 not a git repository。Optional git 未做（无明确批准）。
- 没有运行 scripts/10_run_baseline_simulation_check.py；没有覆盖 EXP001–EXP004 输出。
- 没有改 ground truth、score construction、v0 tau formula/threshold 或 model hyperparameters；没有改 condition definition/noise scale after seeing results。

## 3. 预注册 condition 定义和 gene indices

fixed W 的 baseline top8（按 W[0]-W[1] / W[1]-W[0]）：
- tumor8 = [40, 46, 44, 56, 32, 1, 24, 53]
- stromal8 = [54, 30, 16, 12, 27, 10, 0, 42]
- contamination candidate ranking = top 4 by W[3]-W[0]，排除 baseline tumor8+stromal8： [55, 35, 59, 8]（按此顺序）。

| condition | tumor_idx | stromal_idx | 说明 | noise scale |
| --- | --- | --- | --- | ---: |
| baseline | 40,46,44,56,32,1,24,53 | 54,30,16,12,27,10,0,42 | top8 per side；无污染 | 0 |
| k2 | 40,46 | 54,30 | top2 per side | 0 |
| k4 | 40,46,44,56 | 54,30,16,12 | top4 per side | 0 |
| contam25 | 40,46,44,56,32,1,55,35 | baseline stromal8 | replace 2 of 8 tumor: removed [24,53], add [55,35] | 0 |
| contam50 | 40,46,44,56,55,35,59,8 | baseline stromal8 | remove [32,1,24,53], add [55,35,59,8] | 0 |
| noise035 | baseline tumor8 | baseline stromal8 | X + 0.35 * unit noise | 0.35 |
| noise070 | baseline tumor8 | baseline stromal8 | X + 0.70 * unit noise | 0.70 |
| combined | 40,46,44,55 | 54,30,16,12 | top4 per side; replace weakest tumor 56 → 55; add noise | 0.35 |

- **未规定替换哪几个原有 tumor 标记时的实现决定（执行前固定、不是看结果后 tuning）：** 取 sorted top panel 的 weakest tail：contam25 去掉最后2个 [24,53]，contam50 去掉最后4个 [32,1,24,53]，combined 去掉 top4 中最弱的 [56]。这些 removed/added indices 已写入 config，test 检查。 
- Contamination genes 来自 program 3 ranking（W[3]-W[0] 最高）且与 baseline tumor+stromal panels disjoint；所有 condition 的 tumor/stromal sets disjoint、无重复、各 8 或 4 或 2 个。 
- extra noise：每个 geometry x tau x seed scenario 用 np.random.default_rng(10000+seed).normal(size=X.shape) 一次 unit noise；noise035/noise070/combined 共用同一 unit noise，按各自 scale 乘（paired）。 
- 逐 fit 的条件：每个 scenario 的 base sim 只做一次；condition 的 X = X + scale*unit_noise（scale 0 即原 X）；marker score 用该 condition 的 indices；两个 model 都用 X_condition 和该 score；tau profile 只对 anisotropic fit 算。

## 4. Config、runner 与 tests

- configs/EXP005_config_v01.json：所有 condition（含 indices）、geometries 3、tau 4、seeds 0-9、models 2、fixed_loadings=true、loading seed 20261219、spacing 100、extent 1500、profile_s_max 800、bootstrap n_resamples=10000 rng_seed=0 95% percentile、n_fits=1920、condition order baseline→combined、contamination candidate ranking、extra_noise_rng seed_offset=10000。 
- scripts/14_prepare_marker_robustness_config.py：从 fixed W 解析 indices 并写 config（runner 只读 config indices）；这是 setup step（无看结果后变更）。
- scripts/15_run_marker_noise_robustness.py：config-driven、main guarded、overwrite-refusing（6 个 target；碰撞打印 REFUSING... + collision paths，SystemExit 2）；warnings.catch_warnings(record=True) 统计；每 fit 断言 boundary_prob/m_field finite；写 1920 行 metrics 与 40 行 summary（8 overall + 32 per-tau）。第一次先 --dry-run 仅内存校验；实际才写。
- Metrics columns（required list 原顺序）：condition, geometry, tau_true_um, seed, model, boundary_auc, score_corr_mtrue, n_band, tau_v0_um, tau_profile_mfield_um, profile_status, tau_status。1920 rows; 无重复 key。
- Summary columns：condition, aggregation_level (overall/per_tau), tau_true_um, n_scenarios_total, mean AUC per model + n counts, paired mean/median/fraction positive/CI + n counts, score_corr_mtrue mean + n, tau_profile_bias_um_anisotropic, tau_profile_mae_um_anisotropic, mean_tau_profile_mfield_um_anisotropic, tau_profile_n_finite_anisotropic, tau_profile_n_total_anisotropic, bootstrap settings, inferential_status。
- 新增 tests/79_test_marker_robustness_conditions.py 两项：condition panel disjoint、合法；baseline = top8 by W；contamination indices 与独立 program3 ranking 一致并 disjoint。 full suite 17 passed。
- Figure FigEXP005_marker_robustness_v01：left mean AUC per model by condition；right paired difference with 95% CI，order baseline→combined；colourblind-safe (aniso blue #0072B2, iso vermillion #D55E00, diff magenta #CC79A7)；source data 8 rows。

## 5. 命令与测试

~~~
$ python3 scripts/14_prepare_marker_robustness_config.py
wrote configs/EXP005_config_v01.json
...
$ python3 -m py_compile scripts/15_run_marker_noise_robustness.py
$ python3 scripts/15_run_marker_noise_robustness.py --dry-run
warnings captured: 294120 total
validated metrics rows: 1920
tau_status counts: {'ok': 1920}
profile_status counts: {'ok': 960, 'not_applicable_isotropic': 960}
tau_profile NaN anisotropic: 0
summary rows: 40
DRY-RUN complete; no output files written; rows 1920 summary rows 40

$ python3 scripts/15_run_marker_noise_robustness.py > .../EXP005_run_stdout_v01.txt 2> .../EXP005_run_stderr_v01.txt
EXIT=0
elapsed_seconds: 44.638
EXP005 complete

$ python3 -m pytest -q
17 passed, 90 warnings in 1.09s
~~~

EXP005_run_stdout_v01.txt 862 bytes, stderr 0 bytes; pytest log 7116 bytes. 17 tests = previous 15 + new 2 condition tests。pytest 前后 manifest 34 行 hash all valid（mismatch 0）。

## 6. 结果 deltas 与含义

### 6.1 Loss versus baseline（positive = worse）

| condition | AUC aniso loss | AUC iso loss | paired-diff loss (baseline−cond) | score-corr loss |
| --- | ---: | ---: | ---: | ---: |
| k2 | 0.0237 | 0.0205 | 0.0032 | 0.0144 |
| k4 | 0.0251 | 0.0228 | 0.0024 | 0.0196 |
| contam25 | 0.0069 | 0.0079 | -0.0011 | -0.0001 |
| contam50 | 0.0230 | 0.0303 | -0.0073 | 0.0125 |
| noise035 | 0.0119 | 0.0134 | -0.0015 | 0.0045 |
| noise070 | 0.0344 | 0.0394 | -0.0050 | 0.0167 |
| combined | 0.0586 | 0.0576 | 0.0010 | 0.0614 |

- **哪个 degradation 最伤？** 单轴条件按 anisotropic mean AUC loss 是 noise070 最大 0.0344（相对 baseline .9356 跌 3.68%）；随后 k4 .0251、k2 .0237、contam50 .0230、noise035 .0119、contam25 .0069。combined 最大 loss .0586。按 score corr 单轴最大是 k4 .0196。 
- **paired advantage：** baseline .0124；k2 .0092（loss .0032）、k4 .0101（loss .0024）、combined .0114（loss .0010）略降；contam25/50 与两个 noise 反而增大 advantage（paired diff .0135/.0197/.0139/.0174），因为 isotropic 掉得比 anisotropic 更多。全 condition paired mean >0 且 CI 均 >0。
- **combined：** mean AUC aniso .8770 / iso .8656；paired diff .0114，95% CI [.0103,.0125]，fraction positive .950（114/120）；baseline .0124、.983。**advantage 仍存活**。combined per tau paired diff = .0149/.0117/.0073/.0117（tau25/75/150/300），CI all >0 (fraction .900–1.000)。mean tau profile combined = 87.33 / 117.67 / 164.62 / 222.27（严格单调增加），**tau monotonicity 仍存活**；所有 8 conditions 都 monotonic。

### 6.2 tau profile bias under degradation（anisotropic，um）

baseline bias −6.33 / MAE 34.41；k2 −0.82 /42.01；k4 2.59/39.61；contam25 3.11/32.91；contam50 13.05/29.03；noise035 −6.34/35.32；noise070 −6.79/37.41；combined 10.47/50.07。每 condition 的 overall n_finite/n_total=120/120；每 condition×tau=30/30。  
combined per-tau bias (25/75/150/300) = 62.33 / 42.67 / 14.62 / -77.73；MAE 同值 (sign 下)。baseline 对应 bias = 39.08/16.41/−11.74/−69.08。  
Noise几乎没有改变 bias；contamination/k degradation 使其偏正；combined 在 25/75 把 bias 大幅推到正 (62.33,42.67)，在300仍强负。 
“tau profile bias/MAE under degradation” 的完整 per-tau 值可从 EXP005_summary_v01.csv 的 per_tau rows 读取。

## 7. NaN、status、warnings

- 1920 行全部 tau_status=ok；boundary_auc, score_corr_mtrue, n_band, tau_v0_um 均无 NaN。 
- tau_profile_mfield_um 有 960 NaN，恰为 isotropic 的 960 rows（未计算 profile，profile_status="not_applicable_isotropic"）；960 个 anisotropic rows 全部 finite、profile_status=ok。未出现 insufficient_nodes/optimizer failure。 
- 所有 condition 的 tau_profile n_finite/n_total：overall 120/120，per-tau 30/30。 
- Warnings 294120：三个 RuntimeWarning message 各 98040（divide by zero/overflow/invalid value encountered in matmul），没有其它 category；stderr 0 bytes；所有 finite assertions pass。 

## 8. Files, hashes, manifest

| File | bytes | sha256 |
| --- | ---: | --- |
| results/metrics/EXP005_robustness_metrics.csv | 203782 | d75059f63ce5bbf9468110b1783948b8c92cf00ebf890770f3f823b69b853e02 |
| results/metrics/EXP005_summary_v01.csv | 10689 | f2d28231fd904448cddc39c7ef38efef1f124cdb4809d0ce3278447f25d043fd |
| results/figures/main/FigEXP005_marker_robustness_v01.pdf | 20494 | 58ab24a64c11aeeb62637ac011394fccb248eaf67dd30a9f937b33af80879087 |
| results/figures/main/FigEXP005_marker_robustness_v01.png | 335703 | b32be4f0de1fa72ab40e3de37fd871d8fcd9b4686ca92db05f242b597adc6aa1 |
| results/figures/source_data/FigEXP005_marker_robustness_v01_source_data.csv | 989 | a9b8d38444da677c69ee59001f165ca2362d813a2aca39a546f80075f75217f1 |
| experiments/EXP005_marker_robustness/EXP005_warnings_v01.csv | 190 | e9214e0926c8ea077e0f94f916cb4bf7d41403e50ef0e59f3fad5c851b2afbd9 |

- New configs/EXP005_config_v01.json; new scripts/14_prepare_marker_robustness_config.py, scripts/15_run_marker_noise_robustness.py; new tests/79_test_marker_robustness_conditions.py; new experiments/EXP005_marker_robustness/ (RUN_REPORT.md, EXP005_run_stdout_v01.txt 862B, EXP005_run_stderr_v01.txt 0B, EXP005_pytest_v01.txt 7116B, EXP005_warnings_v01.csv).
- New results/metrics/EXP005_robustness_metrics.csv (1920x12), EXP005_summary_v01.csv (40x28), FigEXP005_marker_robustness_v01.pdf/png, source data (8x8).
- data/metadata/dataset_registry.csv appended SIM-EXP005 only (now 8 data rows; previous untouched).
- results/OUTPUT_MANIFEST.csv appended 6 EXP005 rows: total 28→34, all 34 verified; before append manifest sha 14f59dd1..., after 0a756826...; the first 29 lines (old 28-row manifest) hash equals old manifest exactly, so prior rows unmodified.
- No old output changed; reads/compares confirm EXP001–EXP004 manifest rows still valid.

## 9. Deviations, caveats, blockers

- 任务没有指定“replace 2/4/1 of 8/4 tumor markers”中具体移除哪些已有 tumor 标记。执行前我固定规则：移除 sorted panel 的 weakest tail（contam25 [24,53]；contam50 [32,1,24,53]；combined [56]），并完整记录在 config。该选择不是结果驱动的 tuning。可视为待 lead 审阅的解释，不是 execution blocker。
- 额外 noise 的 unit draw 使用 np.random.default_rng(10000+seed)，按任务 literal 对每个 geometry x tau x seed scenario 生成；因为 seed 公式只用 seed，同一 seed 的 unit noise 在不同 geometry/tau 相同。所有 noise condition 共用同 draw 并按 scale 乘，满足 paired 比较。
- summary 40 = 8 overall + 32 condition×tau；没有单独的 overall summary file（本任务用 aggregation_level 一列区分，符合“per condition (overall) and per condition x tau”）。all means 带 n_finite/n_total；descriptive inferential status; bootstrap 10000 fresh default_rng(0) per condition×group，无 p 值/多重校正。
- 未运行 01；未跑可选 git init/commit（无批准，仍 not a git repository）。无网络/安装/删除。 
- No new execution blocker。科学 caveat：虽然 combined 的 anisotropic advantage 与 tau monotonicity 存活，但 combined AUC 明显下降（anisotropic loss 0.0586）、tau bias/MAE 变差（bias 10.47，MAE 50.07 vs baseline 34.41）；degraded panel 的工作尚未 calibrate。下一任务需注意。

## 10. Acceptance checklist

- 1920-row metrics with all required columns/status; 40-row summary with paired diff, CI, mean AUC per model, mean score corr, tau profile bias/MAE with nfinite/n_total. PASS.
- Figure with source data: mean AUC (both models) and paired diff by condition ordered baseline→combined, colourblind-safe; source data 8 rows. PASS.
- SIM-EXP005 registry; EXP005 outputs manifest; old hashes unchanged; 34 rows valid. PASS.
- Condition-definition tests pass; full suite 17 passed. PASS.
- Report answers AUC and paired-diff loss per degradation; combined performance; tau profile bias under degradation; which degradation hurts most. PASS.
- No execution blocker. PASS.
