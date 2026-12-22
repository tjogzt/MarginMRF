# EXP014 — TASK014 simulation causal-moderator scan (RUN REPORT)

- Status: COMPLETE — simulation factorial scan; 360 q_aniso fits; no iso fits; no external 22-patient confirmatory check.
- Date: 2026-12-21 (Asia/Shanghai)
- Task: docs/tasks/TASK014_simulation_causal_moderators.md
- Prerequisite: TASK013 complete; accepted EXP011/EXP013 outputs.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5. Permission preset: danger-full-access (standing waiver); Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scipy 1.13.1; matplotlib 3.9.3; scikit-learn 1.6.1.
- Config: configs/EXP014_config_v01.json, sha256 04a9bcd45edc4d2a98ecb3cc82bcb094cbe09762c7d12caa28028dae4bb54ab7.
- Git: not a git repository; no commit/push.
- Rules: no winner selection; no redesign-candidate ranking; simulation results descriptive. No model was refit on external data; no external outcome was used to pick a factor, proxy or threshold.

## 0. 中文摘要

TASK014 完成：用 EXP009 continuous simulate_exp009 做了 **3 geometry × 4 tau × 3 score SNR × 10 seeds = 360 个 datasets**，每个只拟合 **q_aniso**（q_init 同次 fit，不跑 iso）；每个 dataset 在三个标签变体上评价：truth-sign、exclude |d|<100 µm、exclude |d|<200 µm。共 360 个 q_aniso fits，1,080 个 dataset×label_variant 行，6,480 个长表 edge-score 行。

**1) 没有证据支持“mixed-band exclusion 制造 P 优势”。** 全体平均 P−D：truth-sign **+0.231**，exclude100 **+0.005**，exclude200 **−0.006**；P−D 为正的 seed-dataset 数：truth 350/360，exclude100 325/360，exclude200 140/360（另有 180 个精确 0，因 AUC=1 的平局）。在这个模拟操作化里，排除混合带不是放大 P，而是让 P 优势基本消失。需要同时注意：排除带后 Delaunay 边界边变少且更“容易”，D/A/C 的 AUC 也升到 0.95–1.00，故 band variant 的绝对难度已不等同 truth；此点为限制，不能把绝对值差异归因于“标注质量”本身。

**2) tau 不是主翻转因子**（按 108 个 cell means 的 descriptive eta²）：P−D 上 label_variant eta²=**0.802**、score SNR 0.038、tau **0.012**、geometry 0.009；D−C 上 score SNR eta²=**0.693**、tau 0.031、label_variant 0.034、geometry 0.003。按符号翻转 strata 也很清楚：tau 只有 P−D 8/27、D−C 7/27 个固定其他因子的 strata 出现相邻 level 符号变化；score SNR 为 19/36 与 26/36；label_variant 为 17/36 与 10/36。tau 的总体 mean 只从 .061→.097（P−D）与 .003→.016（D−C），是单调小变化而非主要翻转轴。

**3) score SNR 是 D−C 的主翻转因子**：D−C 在 high λ=0.6、medium λ=1.2、low λ=2.0 的 mean 为 **−0.018 / +0.012 / +0.040**；26/36 个 strata 出现符号变化（全部正负交替）。P−D 的 mean 为 +0.091 / +0.096 / +0.043，低 SNR 下 P−D 缩水，且 19/36 strata 有符号变化，但方差主要由 label_variant 解释（truth +0.231 vs band −0.006~+0.005）。geometry eta² 很小（P−D .009，D−C .003）；几何不是主要因素。

**4) 预注册分支结论**：因为 tau 不是主翻转因子，**按 TASK014 的“若 tau 是主翻转因子”条件，不冻结 gradient AUC / score AUC proxy，也不对 22 患者做外部核对**（EXP014_proxy_freeze_v01.json 记 condition_met=false，proxy_frozen=false；无 EXP014_proxy_external_check_v01.csv）。接受“这组 external 队列的异质性无单一 tau moderator”；不把已有 22 人再当确认数据。没有 winner 语言。

**5) 并行 melanoma metadata 线**：original supplementary（只见 Supplementary Fig. S1 区域病理图）、Spatial Research count zip（8 个 count TSV，无 annotation）、Zenodo 8215682（53 项，counts+HE/spot images，无 annotation）、spatialGE_Data melanoma_thrane.zip（22 项，4 sample counts+mapping+clinical，无 annotation）、BayesSpace 的 Giotto cluster、Figshare RCTD cell types、CytoSPACE deconvolution 均非 spot-level pathologist annotation。**未找到可用 spot-level 标注；melanoma 仍 BLOCKED**。详见 EXP014_melanoma_metadata_hunt_v01.md。

## 1. Design and provenance

- Simulator: src/marginmrf/04_regime_transportability_simulator.py:simulate_exp009 (EXP009 continuous, fixed loadings seed 20261219; extent 1500 um; spacing 100 um; n_genes 60; noise 0.35; expression_mode=continuous; score_mode=marker; domain_mode=current; annotation_mode=exact).
- Factors: geometry ∈ {compact, infiltrative, multifocal}; tau_um ∈ {25, 75, 150, 300}; score SNR 3 levels implemented as EXP009 quality lambda Qλ = zscore(marker) + λ N(0,1): high=0.6, medium=1.2, low=2.0; seeds 0..9 (model seed = simulation seed). Result: 360 datasets, one q_aniso MarginMRF fit per dataset (n_domains 4, beta0 .45, kappa 1.5, lambda_couple .6, n_iter 40, knn_k 6; anisotropic=True). No iso fits.
- Observed SNR manipulation checked: mean score tumour AUC = 0.9956 (high), 0.9397 (medium), 0.8310 (low); mean marker-score gradient AUC = 0.876 / 0.699 / 0.588. This makes the three quality levels distinct. Score tumour AUC remains high even at low SNR because the simulated marker score has strong regional signal.
- Label variants: truth_sign = all spots labeled by d<0 (tumour) vs d>0; exclude_band_100 = drop spots with |d|<100 um; exclude_band_200 = drop |d|<200 um. After exclusion the remaining spots are labeled by sign(d).
- **Evaluation graph decision (pre-outcome):** a literal 4-neighbour grid graph has **zero** opposite-sign edges after excluding all |d|<100 or <200 spots (the band removes the entire one-step crossing; checked across all 3 geometries x 4 tau). To keep the band variants evaluable, all three variants use a **Delaunay triangulation of the evaluable spots, recomputed after exclusion**; edge truth = endpoint labels differ. This is a graph adaptation, not a claim that the external Visium hex graph equals Delaunay. It is recorded in configs/EXP014_config_v01.json and in the limits below.
- Recorded per dataset x label variant: n_labelled, n_edges, n_positive_edges, boundary edge prevalence, label prevalence, score tumour AUC, m_field tumour AUC, score-m_true correlation, affinity range, D/A/P/C edge AUC/AUPRC, marker-score gradient and m_field_q_aniso gradient edge AUC/AUPRC; contrasts P−D and D−C (AUC and AUPRC). No q_iso was fit; q_init came from the same fit but was not part of the primary surfaces (no extra fit).
- No winner selection; no threshold or proxy was tuned on the 22 external patients.

## 2. Label-variant graph counts and overall means

Graph counts (identical across seeds/SNR for a given geometry and variant; n=10 seeds each cell):

| geometry     | label_variant    |   n_labelled |   n_edges |   n_positive_edges |   boundary_edge_prevalence |
|:-------------|:-----------------|-------------:|----------:|-------------------:|---------------------------:|
| compact      | exclude_band_100 |          861 |      2460 |                 79 |                     0.0321 |
| compact      | exclude_band_200 |          769 |      2184 |                 68 |                     0.0311 |
| compact      | truth_sign       |          961 |      2760 |                107 |                     0.0388 |
| infiltrative | exclude_band_100 |          871 |      2490 |                 81 |                     0.0325 |
| infiltrative | exclude_band_200 |          785 |      2232 |                 57 |                     0.0255 |
| infiltrative | truth_sign       |          961 |      2760 |                116 |                     0.042  |
| multifocal   | exclude_band_100 |          845 |      2412 |                 84 |                     0.0348 |
| multifocal   | exclude_band_200 |          740 |      2097 |                 65 |                     0.031  |
| multifocal   | truth_sign       |          961 |      2760 |                118 |                     0.0428 |



Overall means across all 360 datasets per label variant (q_aniso edge AUC; baselines and calibration):

| label_variant    |      D |      A |      P |      C |   P_minus_D |   D_minus_C |   score_auc |   marker_grad |   mfield_grad |   affinity_range |   boundary_prevalence |
|:-----------------|-------:|-------:|-------:|-------:|------------:|------------:|------------:|--------------:|--------------:|-----------------:|----------------------:|
| exclude_band_100 | 0.962  | 0.9845 | 0.967  | 0.9483 |      0.005  |      0.0137 |      0.9286 |        0.7659 |        0.8156 |           0.8878 |                0.0332 |
| exclude_band_200 | 0.9999 | 1      | 0.9936 | 0.984  |     -0.0064 |      0.0159 |      0.935  |        0.7907 |        0.8617 |           0.8878 |                0.0292 |
| truth_sign       | 0.708  | 0.7896 | 0.9395 | 0.7042 |      0.2315 |      0.0038 |      0.9026 |        0.6062 |        0.6246 |           0.8878 |                0.0412 |



Sign counts over 360 datasets per label variant: P−D truth 350+/10−; band100 325+/35−; band200 140+/40−/180 zero (ties when AUC=1). D−C truth 214+/146−; band100 218+/142−; band200 269+/21−/70 zero. Thus the mixed-band variants do not produce a P advantage; they also make most absolute AUCs very high and the contrast differences close to zero.

## 3. Tau and SNR surfaces; factor-effect summary

Sign-flip summary (mean over 10 seeds per cell; cell sign defined by mean contrast):

| contrast   | factor          |   n_levels |   n_strata |   n_strata_with_any_adjacent_sign_change |   n_adjacent_sign_changes |   n_strata_with_both_positive_and_negative_levels |   max_level_span |   mean_level_span |
|:-----------|:----------------|-----------:|-----------:|-----------------------------------------:|--------------------------:|--------------------------------------------------:|-----------------:|------------------:|
| P_minus_D  | tau_um          |          4 |         27 |                                        8 |                        10 |                                                 6 |            0.295 |             0.077 |
| P_minus_D  | score_snr_level |          3 |         36 |                                       19 |                        20 |                                                15 |            0.336 |             0.059 |
| P_minus_D  | geometry        |          3 |         36 |                                       10 |                        16 |                                                 6 |            0.269 |             0.047 |
| P_minus_D  | label_variant   |          3 |         36 |                                       17 |                        17 |                                                11 |            0.512 |             0.25  |
| D_minus_C  | tau_um          |          4 |         27 |                                        7 |                        11 |                                                 7 |            0.083 |             0.024 |
| D_minus_C  | score_snr_level |          3 |         36 |                                       26 |                        26 |                                                26 |            0.124 |             0.058 |
| D_minus_C  | geometry        |          3 |         36 |                                        3 |                         4 |                                                 3 |            0.022 |             0.01  |
| D_minus_C  | label_variant   |          3 |         36 |                                       10 |                        12 |                                                10 |            0.077 |             0.025 |



One-way descriptive variance share of the 108 cell means (eta squared; not a formal test; not a winner criterion):

| contrast   | factor          |   n_levels |   eta_squared_cell_means |   grand_mean |   min_level_mean |   max_level_mean |
|:-----------|:----------------|-----------:|-------------------------:|-------------:|-----------------:|-----------------:|
| P_minus_D  | tau_um          |          4 |                   0.0124 |       0.0767 |           0.0608 |           0.0968 |
| P_minus_D  | score_snr_level |          3 |                   0.038  |       0.0767 |           0.0431 |           0.0962 |
| P_minus_D  | geometry        |          3 |                   0.009  |       0.0767 |           0.0654 |           0.0927 |
| P_minus_D  | label_variant   |          3 |                   0.8017 |       0.0767 |          -0.0064 |           0.2315 |
| D_minus_C  | tau_um          |          4 |                   0.0308 |       0.0111 |           0.0033 |           0.016  |
| D_minus_C  | score_snr_level |          3 |                   0.6925 |       0.0111 |          -0.0184 |           0.04   |
| D_minus_C  | geometry        |          3 |                   0.003  |       0.0111 |           0.0098 |           0.0134 |
| D_minus_C  | label_variant   |          3 |                   0.0339 |       0.0111 |           0.0038 |           0.0159 |



Directional facts:
- P−D overall means across tau 25/75/150/300 = 0.061 / 0.068 / 0.081 / 0.097; D−C = 0.003 / 0.010 / 0.015 / 0.016. Tau raises contrast mean slightly; it does not flip the pooled means. In individual strata tau flips only 8/27 (P−D) and 7/27 (D−C) (cell means), far fewer than score SNR (19/36 & 26/36).
- Score SNR means: P−D high/medium/low = 0.091 / 0.096 / 0.043; D−C = −0.018 / +0.012 / +0.040. So D−C sign reverses from negative at high SNR to positive at low SNR; P−D is smaller at low SNR. This is the main flip axis for D−C, not tau.
- Label variant is the main P−D contrast driver (truth +0.231 vs band100 +0.005 vs band200 −0.006), while D−C is little affected on average (0.004 vs 0.014 vs 0.016).
- Geometry has small cell-mean variance share (eta² 0.009 and 0.003) and no strong consistent sign flip (3/36 D−C strata; 6/36 P−D strata).
- Full 108-cell flip surface (by label_variant x geometry x SNR x tau) is EXP014_flip_surface_v01.csv; the plot averages over geometry: FigEXP014_flip_surface_v01.png/.pdf, source data FigEXP014_flip_surface_v01_source_data.csv.

## 4. Pre-specified proxy branch

- The pre-specified condition was: if **tau is the main flip factor**, candidate proxy = gradient AUC / score AUC, threshold frozen from simulation only, then one explicitly post-hoc check on the 22 external patients.
- **Condition not met.** tau has eta² 0.012 (P−D) / 0.031 (D−C) and is not the largest factor for either contrast; P−D is dominated by label_variant (0.802), D−C by score SNR (0.693).
- Therefore **no proxy or threshold was frozen** and **no 22-patient external check was performed**. The decision record is experiments/EXP014_simulation_causal_moderators/EXP014_proxy_freeze_v01.json (condition_met=false, proxy_frozen=false, external_22_check.performed=false). The pre-computed gradient/score ratio is in the factorial table for transparency, but it was not thresholded or tested against external patients.
- Per the TASK014 branch, we accept that this external cohort heterogeneity has no single tau-based moderator; no redesign ranking is issued.

## 5. Parallel metadata line — melanoma (Thrane) annotation search

Query-only; no data payload downloaded. Full source-by-source record is EXP014_melanoma_metadata_hunt_v01.md. Summary: no spot-level pathologist annotation was found.
- Original article Methods refer to manual pathology regions and Supplementary Fig. S1; no spot-level label table found; Europe PMC says no PMC / no supplementary file list (hasSuppl=0); AACR page was Cloudflare-blocked.
- Spatial Research page offers only Count matrices; its ST-Melanoma-Datasets_1.zip directory contains 8 count TSVs only.
- Zenodo 8215682 archive directory has 53 entries: 8 count TSVs, HE and aligned-spot JPGs, no annotation/label file.
- spatialGE_Data melanoma_thrane.zip has 22 entries for 4 samples: counts, mapping and clinical only; no annotation.
- BayesSpace vignette cache: Giotto/stLearn cluster assignments only; Figshare mel_adata: RCTD-derived cell types; CytoSPACE: deconvolution cell fractions. These are algorithmic, not pathologist spot-level labels.
- Melanoma remains BLOCKED as an external confirmation cohort; no data or accepted task outputs were changed by this metadata line.

## 6. Verification, limits, deliverables

- Tests: tests/85_test_truth_sign_snr_scan.py (5 tests: factorial coverage/finiteness/derived fields; exact label-variant edge counts; sign-flip summary and tau-not-main; proxy branch not frozen; figure/source data). Full suite: **52 passed, 111 warnings in 1.65s**; pytest stdout at experiments/EXP014_simulation_causal_moderators/EXP014_pytest_stdout_v01.txt; stderr empty.
- Outputs: EXP014_factorial_metrics_v01.csv (6,480 long rows); EXP014_factorial_metrics_wide_v01.csv (1,080 rows); EXP014_flip_surface_v01.csv (108 cells); EXP014_sign_flip_summary_v01.csv (8 rows); EXP014_factor_effect_v01.csv (8 rows); FigEXP014_flip_surface_v01.png/.pdf + source_data; EXP014_proxy_freeze_v01.json; EXP014_run_summary_v01.json; metadata hunt report; this report; config and scripts.
- Limits: the band-exclusion variants required a Delaunay graph (literal grid4 has zero crossing edges after band exclusion); their AUCs approach 1 and thus their absolute levels are not comparable to truth-sign or to the external VISIUM graph without further work. The simulation uses continuous EXP009 marker score with quality-lambda SNR, not counts/realism; n=10 seeds per cell and 360 datasets overall. The sign-flip summary uses cell mean sign (not a formal test). No p-values or confirmatory claims; no winner.
- Exact final commands:

    python3 -u scripts/37_run_truth_sign_snr_scan.py
    python3 -u scripts/38_summarise_truth_sign_flip_surface.py
    python3 -m pytest -q

- Inputs are simulation-generated; no external outcomes were read for the factorial/sign analysis. The external 22-patient table (EXP011_moderator_v01.csv from TASK013) was not used to select any threshold or proxy.
