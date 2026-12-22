# EXP013 — TASK013 post-hoc moderator and absolute-value summaries (RUN REPORT)

- Status: COMPLETE — post-hoc descriptive / hypothesis-generating analysis; no new model fits and no refits.
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK013_moderator_absolute_tables.md (transcribed from the lead's 2026-12-20 instruction; local spec file write had timed out)
- Prerequisite: TASK012/EXP011 complete and accepted. Inputs: accepted EXP011 patient/section metrics, calibration, contrasts, eligibility, HER2ST reference; EXP007 HER2ST baselines; EXP008 HER2ST metrics.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5. Permission preset: danger-full-access (standing waiver). Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scipy 1.13.1; matplotlib 3.9.3.
- Config: configs/EXP013_config_v01.json, sha256 aedc5149e9d5c0acec33452f9cbc2bb12161804a319d6ec0ef0ac3735be9b3bc.
- Git: not a git repository; no commit/push.
- Rules: no refit; no winner selection; no redesign-candidate ranking; mixed-label-set pooled correlations are hypothesis-generating only and cannot confirm anything on these external data.

## 0. 中文摘要

TASK013 完成：**只读既有 EXP011/EXP007/EXP008 输出，没有重拟合或任何新模型拟合**；所有新增结果都是 post-hoc descriptive / hypothesis-generating。绝对值全表 16 行（3 cohorts × 4 label sets；breast 的 ERBB2 sensitivity panel 单列）已补齐，包含 D/A/P/C 与两个 baseline 的 patient-mean edge AUC/AUPRC。此前转述缺失的 **breast S2**：epithelial-primary panel 的 q_aniso edge AUC 为 D 0.5735 / A 0.5600 / P 0.6501 / C 0.5798，marker grad 0.5756，m_field grad 0.5670；ERBB2 panel 为 D 0.5694 / A 0.5593 / P 0.6516 / C 0.5740，baseline 0.5712 / 0.5596（AUPRC 全部见全表）。

**Moderator（22 patients = OSCC primary 10 + CRC primary 6 + breast S2 6）**：患者水平 calibration 取 eligible sections 均值，四个主对比取 patient-level AUC 差值。**score AUC 不能解释/预测 P−D 或 D−C**：全 22 人 Spearman ρ(score AUC, P−D) = −0.072（p=0.751），ρ(score AUC, D−C) = −0.313（p=0.156）；队列内分别为 OSCC +0.079 / −0.006，CRC −0.429 / −0.257，breast S2 −0.257 / −0.371（均 n=6 或10，p 均 ≥0.40）。按符号分组也无分离：P−D 正组/负组的 score AUC 中位数为 0.699/0.731；D−C 为 0.709/0.745。这个由 TASK012 提出的 moderation 假说在本 22 人数据中**未得到支持**；其结果只能作假设生成，不能确认，也没有 p-value 确认性解释。

**S1**：CRC 排除正常上皮负例后 marker-score tumour AUC（section 中位）由 0.823 升至 0.913，**C 的优势保留且更清楚**（A−C −0.0989，0/6 正，CI 不含0；D−C −0.0856，0/6 正；C 绝对 AUC 0.682→0.687），但 **P−D 从 +0.1023 缩到 +0.0332（CI 含0）**，所以“C 与 P 的 advantage 同时放大”不成立——放大只在 C 的相对优势，P 反而变弱。OSCC 的 **D 优势保留**（S1 D−C +0.0278，CI 0.0094–0.0488；A−C +0.0305；D 绝对 AUC 0.6565→0.6601），但 P−D 从 −0.0830 减弱到 −0.0577（CI 含0）。S1 对 marker AUC 的改善在 CRC 明显、OSCC 很小（0.708→0.712）。

**次要维度**：epithelial-primary panel 上 q_aniso 的平均 D/A/P/C AUC 为 0.6306，高于 q_iso 0.6053 和 q_init 0.6019；12/12 cohort×label 组中 q_aniso 的四分数均值最高，45/48 个 per-score cell 高于 q_iso、39/48 高于 q_init。但各向异性并非每个 score 都最好：q_init 在 CRC primary 的 C 0.723 vs q_aniso 0.682、P 0.732 vs 0.705 更高（整体看，aniso 主要帮 D/A，P 上 q_init 略高）。Node adjacency（mean_k6/max_k6）的模式与 edge 相似（完整值见 EXP013_node_adjacency_summary_v01.csv）；AUPRC 对照方向与 AUC 一致 45/48（primary panel）、57/64（含 ERBB2 panel），3 个 primary-panel 不一致都来自 breast n=1/n=2 或 OSCC S1 A−D 的极小值（+0.0027 vs −0.0002）。**HER2ST panel 变更影响较小**：外部 primary / ERBB2 panel 相对 EXP008 original panel 的 D/A/P/C 平均 AUC 差（每 score×section，primary label）= −0.0099 / −0.0087；sensitivity label = −0.0111 / −0.0061；ERBB2 minus 外部 primary = +0.0011 / +0.0050。两个新 panel 的 baseline 在 TASK012 没有保存，按 no-refit 规则未重算；只有原 panel 的 EXP007 baseline 可用（marker 0.537/0.556；m_field 0.547/0.568；见限制）。

## 1. Methods and provenance

- No new fit. All numbers come from accepted EXP011 CSV tables plus EXP007 baseline metrics. The correlation analysis uses the 22 patient rows defined before looking at these correlations: OSCC primary (n=10), CRC primary (n=6), breast S2 (n=6); these are the primary label set for OSCC/CRC and the pre-specified breast sensitivity S2, so **pooled estimates mix label sets/estimands** and are hypothesis-generating only.
- Patient-level calibration = arithmetic mean of the eligible section rows in EXP011_calibration_v01.csv (1 section for most; 2 for OSCC P7/P8 and all CRC patients).
- Patient contrast = difference of patient-level q_aniso edge AUC from EXP011_patient_metrics_v01.csv. Moderation is rank-based Spearman (scipy.stats.spearmanr); two-sided p is reported unadjusted for orientation only. Within-cohort n=10 (OSCC), n=6 (CRC), n=6 (breast S2); no formal inference or multiplicity-adjusted claim is made.
- Absolute table: q_aniso edge AUC/AUPRC patient means for D/A/P/C and the two pre-specified baselines (marker-score gradient, m_field_q_aniso gradient); cohorts x all four label sets; breast ERBB2 sensitivity panel separately in the panel column.
- HER2ST panel comparison uses EXP011_her2st_reference_v01 q_aniso edge rows for the three panels (8 sections each, label sets primary and sensitivity). Original-panel baselines come from EXP007_her2st_baselines_metrics.csv. New-panel baselines would require the TASK012 fit arrays, which were not saved; they were not recomputed (TASK013 no-refit rule), and no values are invented.
- No winner selection; no redesign candidate ranking; no p-value based directional claim.

## 2. Absolute-value full table (new; includes breast S2 and baselines)

File: results/metrics/EXP013_absolute_values_v01.csv (wide, 16 rows) and results/metrics/EXP013_absolute_values_long_v01.csv (long, 192 rows). Values are patient-mean q_aniso edge AUC/AUPRC from EXP011_patient_metrics; baselines are marker_score_gradient and m_field_q_aniso_gradient. All 16 cohort x label-set x panel rows are present, including breast S2 for both panels.

AUC:

| cohort_id               | label_set   | panel                    |   n_patients |   n_sections |   D_auc |   A_auc |   P_auc |   C_auc |   marker_grad_auc |   m_field_grad_auc |
|:------------------------|:------------|:-------------------------|-------------:|-------------:|--------:|--------:|--------:|--------:|------------------:|-------------------:|
| OSCC_Arora2023          | primary     | epithelial_primary       |           10 |           12 |  0.6565 |  0.6597 |  0.5735 |  0.6271 |            0.5317 |             0.5375 |
| OSCC_Arora2023          | S1          | epithelial_primary       |           10 |           12 |  0.6601 |  0.6628 |  0.6025 |  0.6324 |            0.5412 |             0.5486 |
| OSCC_Arora2023          | S2          | epithelial_primary       |           10 |           12 |  0.6565 |  0.6597 |  0.5735 |  0.6271 |            0.5317 |             0.5375 |
| OSCC_Arora2023          | S3          | epithelial_primary       |           10 |           12 |  0.6565 |  0.6597 |  0.5735 |  0.6271 |            0.5317 |             0.5375 |
| CRC_CMS_Valdeolivas2024 | primary     | epithelial_primary       |            6 |           12 |  0.6031 |  0.5744 |  0.7055 |  0.682  |            0.7283 |             0.7289 |
| CRC_CMS_Valdeolivas2024 | S1          | epithelial_primary       |            6 |           12 |  0.6018 |  0.5884 |  0.635  |  0.6874 |            0.7391 |             0.7412 |
| CRC_CMS_Valdeolivas2024 | S2          | epithelial_primary       |            6 |           12 |  0.5979 |  0.5779 |  0.6843 |  0.6286 |            0.627  |             0.624  |
| CRC_CMS_Valdeolivas2024 | S3          | epithelial_primary       |            6 |           12 |  0.6031 |  0.5744 |  0.7055 |  0.682  |            0.7283 |             0.7289 |
| BREAST_Wu2021           | primary     | epithelial_primary       |            1 |            1 |  0.6737 |  0.6765 |  0.6996 |  0.6914 |            0.6347 |             0.6546 |
| BREAST_Wu2021           | primary     | breast_erbb2_sensitivity |            1 |            1 |  0.6724 |  0.6752 |  0.7018 |  0.6797 |            0.6234 |             0.6431 |
| BREAST_Wu2021           | S1          | epithelial_primary       |            1 |            1 |  0.6756 |  0.688  |  0.7043 |  0.7007 |            0.6573 |             0.6801 |
| BREAST_Wu2021           | S1          | breast_erbb2_sensitivity |            1 |            1 |  0.6712 |  0.6845 |  0.7016 |  0.691  |            0.6593 |             0.679  |
| BREAST_Wu2021           | S2          | epithelial_primary       |            6 |            6 |  0.5735 |  0.56   |  0.6501 |  0.5798 |            0.5756 |             0.567  |
| BREAST_Wu2021           | S2          | breast_erbb2_sensitivity |            6 |            6 |  0.5694 |  0.5593 |  0.6516 |  0.574  |            0.5712 |             0.5596 |
| BREAST_Wu2021           | S3          | epithelial_primary       |            2 |            2 |  0.6861 |  0.6914 |  0.5102 |  0.6637 |            0.5555 |             0.5704 |
| BREAST_Wu2021           | S3          | breast_erbb2_sensitivity |            2 |            2 |  0.6816 |  0.6881 |  0.5073 |  0.6659 |            0.5589 |             0.5748 |



AUPRC:

| cohort_id               | label_set   | panel                    |   n_patients |   n_sections |   D_auprc |   A_auprc |   P_auprc |   C_auprc |   marker_grad_auprc |   m_field_grad_auprc |
|:------------------------|:------------|:-------------------------|-------------:|-------------:|----------:|----------:|----------:|----------:|--------------------:|---------------------:|
| OSCC_Arora2023          | primary     | epithelial_primary       |           10 |           12 |    0.1518 |    0.1519 |    0.1268 |    0.1435 |              0.1006 |               0.1036 |
| OSCC_Arora2023          | S1          | epithelial_primary       |           10 |           12 |    0.1457 |    0.1454 |    0.1295 |    0.1398 |              0.0971 |               0.1009 |
| OSCC_Arora2023          | S2          | epithelial_primary       |           10 |           12 |    0.1518 |    0.1519 |    0.1268 |    0.1435 |              0.1006 |               0.1036 |
| OSCC_Arora2023          | S3          | epithelial_primary       |           10 |           12 |    0.1518 |    0.1519 |    0.1268 |    0.1435 |              0.1006 |               0.1036 |
| CRC_CMS_Valdeolivas2024 | primary     | epithelial_primary       |            6 |           12 |    0.1084 |    0.0915 |    0.1392 |    0.1463 |              0.2304 |               0.2265 |
| CRC_CMS_Valdeolivas2024 | S1          | epithelial_primary       |            6 |           12 |    0.1476 |    0.1345 |    0.1576 |    0.2099 |              0.3125 |               0.3147 |
| CRC_CMS_Valdeolivas2024 | S2          | epithelial_primary       |            6 |           12 |    0.1862 |    0.1728 |    0.2257 |    0.2092 |              0.2435 |               0.2362 |
| CRC_CMS_Valdeolivas2024 | S3          | epithelial_primary       |            6 |           12 |    0.1084 |    0.0915 |    0.1392 |    0.1463 |              0.2304 |               0.2265 |
| BREAST_Wu2021           | primary     | epithelial_primary       |            1 |            1 |    0.1341 |    0.153  |    0.1627 |    0.1548 |              0.1173 |               0.1286 |
| BREAST_Wu2021           | primary     | breast_erbb2_sensitivity |            1 |            1 |    0.1329 |    0.1524 |    0.1606 |    0.1467 |              0.1131 |               0.1252 |
| BREAST_Wu2021           | S1          | epithelial_primary       |            1 |            1 |    0.1246 |    0.1536 |    0.1584 |    0.1445 |              0.0988 |               0.1129 |
| BREAST_Wu2021           | S1          | breast_erbb2_sensitivity |            1 |            1 |    0.1221 |    0.1524 |    0.1542 |    0.1369 |              0.0991 |               0.1134 |
| BREAST_Wu2021           | S2          | epithelial_primary       |            6 |            6 |    0.0576 |    0.0572 |    0.0751 |    0.0608 |              0.051  |               0.0524 |
| BREAST_Wu2021           | S2          | breast_erbb2_sensitivity |            6 |            6 |    0.0566 |    0.0573 |    0.0764 |    0.0591 |              0.0496 |               0.0507 |
| BREAST_Wu2021           | S3          | epithelial_primary       |            2 |            2 |    0.126  |    0.1359 |    0.1086 |    0.1288 |              0.0958 |               0.1032 |
| BREAST_Wu2021           | S3          | breast_erbb2_sensitivity |            2 |            2 |    0.1246 |    0.1353 |    0.1073 |    0.1266 |              0.0951 |               0.1029 |



Breast S2 absolute values (previously missing from the relayed report; epithelial_primary / breast_erbb2_sensitivity):
- AUC: D 0.5735 / 0.5694; A 0.5600 / 0.5593; P 0.6501 / 0.6516; C 0.5798 / 0.5740; marker grad 0.5756 / 0.5712; m_field grad 0.5670 / 0.5596.
- AUPRC: D 0.0576 / 0.0566; A 0.0572 / 0.0573; P 0.0751 / 0.0764; C 0.0608 / 0.0591; marker grad 0.0510 / 0.0496; m_field grad 0.0524 / 0.0507.

## 3. Moderator analysis — 22 patients

### 3.1 Patient-level scatter data

File: results/metrics/EXP011_moderator_v01.csv. Calibration columns are patient means; contrast columns are patient-level AUC differences. The same 22 rows are also in the scatter source data (44 rows, two panels) at results/figures/source_data/FigEXP011_moderator_v01_source_data.csv. Full table columns include D/A/P/C and baselines; selected columns below.

| cohort_label   | patient_id   |   n_sections |   marker_score_tumour_auc |   m_field_q_aniso_tumour_auc |   affinity_range |   boundary_edge_prevalence |   label_prevalence |   P_minus_D_auc |   D_minus_C_auc |   A_minus_C_auc |   A_minus_D_auc |
|:---------------|:-------------|-------------:|--------------------------:|-----------------------------:|-----------------:|---------------------------:|-------------------:|----------------:|----------------:|----------------:|----------------:|
| OSCC_primary   | P1           |            1 |                    0.7096 |                       0.7463 |           0.6374 |                     0.0647 |             0.2149 |          0.2328 |         -0.0132 |          0.0239 |          0.0371 |
| OSCC_primary   | P10          |            1 |                    0.7818 |                       0.8147 |           0.6359 |                     0.2026 |             0.5525 |         -0.0841 |          0.0076 |         -0.0165 |         -0.0241 |
| OSCC_primary   | P2           |            1 |                    0.6925 |                       0.7298 |           0.6626 |                     0.0428 |             0.6039 |         -0.2264 |          0.0841 |          0.0757 |         -0.0084 |
| OSCC_primary   | P3           |            1 |                    0.7318 |                       0.7547 |           0.6063 |                     0.1044 |             0.395  |         -0.0931 |          0.0028 |          0.0128 |          0.01   |
| OSCC_primary   | P4           |            1 |                    0.7258 |                       0.7522 |           0.757  |                     0.1023 |             0.3047 |         -0.1377 |          0.0283 |          0.04   |          0.0117 |
| OSCC_primary   | P5           |            1 |                    0.7415 |                       0.7953 |           0.5833 |                     0.0194 |             0.683  |         -0.1259 |          0.0742 |          0.0626 |         -0.0116 |
| OSCC_primary   | P6           |            1 |                    0.5615 |                       0.5615 |           0.5529 |                     0.1168 |             0.6875 |         -0.0889 |         -0.0061 |          0.0288 |          0.0349 |
| OSCC_primary   | P7           |            2 |                    0.6081 |                       0.6415 |           0.2638 |                     0.0438 |             0.7591 |         -0.0765 |          0.0361 |          0.0461 |          0.01   |
| OSCC_primary   | P8           |            2 |                    0.7309 |                       0.7576 |           0.6871 |                     0.0687 |             0.7716 |         -0.0291 |          0.0341 |          0.0348 |          0.0008 |
| OSCC_primary   | P9           |            1 |                    0.6317 |                       0.6465 |           0.2838 |                     0.1123 |             0.5737 |         -0.201  |          0.0457 |          0.0173 |         -0.0284 |
| CRC_primary    | A120838      |            2 |                    0.9804 |                       0.9824 |           1.0485 |                     0.0679 |             0.2887 |         -0.105  |         -0.08   |         -0.1431 |         -0.0631 |
| CRC_primary    | A121573      |            2 |                    0.5139 |                       0.441  |           0.5964 |                     0.0643 |             0.1911 |          0.354  |         -0.0631 |         -0.1206 |         -0.0575 |
| CRC_primary    | A416371      |            2 |                    0.759  |                       0.7825 |           0.3155 |                     0.0781 |             0.5124 |         -0.1433 |         -0.0207 |         -0.0311 |         -0.0104 |
| CRC_primary    | A551763      |            2 |                    0.8775 |                       0.8768 |           0.4401 |                     0.0793 |             0.8879 |          0.1034 |         -0.0536 |         -0.0702 |         -0.0166 |
| CRC_primary    | A595688      |            2 |                    0.6888 |                       0.6382 |           0.8064 |                     0.0546 |             0.3918 |          0.1476 |         -0.0875 |         -0.1347 |         -0.0472 |
| CRC_primary    | A938797      |            2 |                    0.9242 |                       0.8996 |           1.1633 |                     0.0611 |             0.0983 |          0.2572 |         -0.1684 |         -0.1462 |          0.0222 |
| BREAST_S2      | 1142243F     |            1 |                    0.6641 |                       0.6594 |           0.4688 |                     0.0807 |             0.8853 |          0.0691 |         -0.017  |         -0.0257 |         -0.0087 |
| BREAST_S2      | 1160920F     |            1 |                    0.8026 |                       0.8341 |           0.8556 |                     0.025  |             0.6527 |          0.1525 |         -0.0013 |          0.0374 |          0.0387 |
| BREAST_S2      | CID4290      |            1 |                    0.6822 |                       0.6944 |           0.1389 |                     0.0096 |             0.9496 |          0.2439 |          0.0042 |         -0.0588 |         -0.063  |
| BREAST_S2      | CID4465      |            1 |                    0.7307 |                       0.7806 |           0.814  |                     0.0088 |             0.937  |         -0.1287 |         -0.0561 |         -0.0744 |         -0.0183 |
| BREAST_S2      | CID44971     |            1 |                    0.469  |                       0.457  |           0.5364 |                     0.0196 |             0.3578 |          0.1208 |          0.0367 |          0.0061 |         -0.0306 |
| BREAST_S2      | CID4535      |            1 |                    0.8542 |                       0.8637 |           0.9755 |                     0.0724 |             0.7607 |          0.0018 |         -0.004  |         -0.003  |          0.001  |



### 3.2 Spearman correlations: overall n=22 and within-cohort

Full 80-row grid (5 moderators x 4 contrasts x 4 scopes) is results/metrics/EXP013_moderator_spearman_v01.csv. Below is the target moderator, marker_score_tumour_auc, against all four contrasts. p-values are two-sided, unadjusted, descriptive only; the pooled row mixes OSCC/CRC primary and breast S2 and is not confirmatory.

| scope_label                       |   n_patients | contrast   |   spearman_rho |   p_value_two_sided_unadjusted |
|:----------------------------------|-------------:|:-----------|---------------:|-------------------------------:|
| pooled 22 (mixed label sets)      |           22 | A-C        |        -0.2411 |                         0.2797 |
| pooled 22 (mixed label sets)      |           22 | D-C        |        -0.3134 |                         0.1556 |
| pooled 22 (mixed label sets)      |           22 | P-D        |        -0.0717 |                         0.7511 |
| pooled 22 (mixed label sets)      |           22 | A-D        |         0.1598 |                         0.4775 |
| OSCC_Arora2023 (primary)          |           10 | A-C        |        -0.2606 |                         0.4671 |
| OSCC_Arora2023 (primary)          |           10 | D-C        |        -0.0061 |                         0.9867 |
| OSCC_Arora2023 (primary)          |           10 | P-D        |         0.0788 |                         0.8287 |
| OSCC_Arora2023 (primary)          |           10 | A-D        |        -0.3212 |                         0.3655 |
| CRC_CMS_Valdeolivas2024 (primary) |            6 | A-C        |        -0.4857 |                         0.3287 |
| CRC_CMS_Valdeolivas2024 (primary) |            6 | D-C        |        -0.2571 |                         0.6228 |
| CRC_CMS_Valdeolivas2024 (primary) |            6 | P-D        |        -0.4286 |                         0.3965 |
| CRC_CMS_Valdeolivas2024 (primary) |            6 | A-D        |         0.0857 |                         0.8717 |
| BREAST_Wu2021 (S2)                |            6 | A-C        |         0.0857 |                         0.8717 |
| BREAST_Wu2021 (S2)                |            6 | D-C        |        -0.3714 |                         0.4685 |
| BREAST_Wu2021 (S2)                |            6 | P-D        |        -0.2571 |                         0.6228 |
| BREAST_Wu2021 (S2)                |            6 | A-D        |         0.6571 |                         0.1562 |



**Answer to the moderator question**: there is no support in these 22 patients for patient-level score AUC predicting P−D or D−C in the direction hypothesized. Pooled rho is near zero for P−D (−0.072, p=0.751) and weakly negative for D−C (ρ=−0.313, p=0.156); all within-cohort rho values for these two target pairs are between −0.429 and +0.079 (p≥0.40). Sign-group summary (EXP013_moderator_sign_groups_v01.csv):

| contrast   |   n_positive |   n_negative |   n_zero |   median_score_auc_positive |   mean_score_auc_positive |   median_score_auc_negative |   mean_score_auc_negative |   median_mfield_auc_positive |   median_mfield_auc_negative |
|:-----------|-------------:|-------------:|---------:|----------------------------:|--------------------------:|----------------------------:|--------------------------:|-----------------------------:|-----------------------------:|
| A-C        |           11 |           11 |        0 |                    0.709617 |                  0.673179 |                    0.759026 |                  0.768808 |                     0.746256 |                     0.782505 |
| D-C        |           10 |           12 |        0 |                    0.70914  |                  0.679514 |                    0.744839 |                  0.75556  |                     0.741029 |                     0.781539 |
| P-D        |           10 |           12 |        0 |                    0.699201 |                  0.718624 |                    0.730755 |                  0.722968 |                     0.720318 |                     0.756149 |
| A-D        |            9 |           13 |        0 |                    0.730856 |                  0.738751 |                    0.692454 |                  0.7087   |                     0.754732 |                     0.729836 |



Thus P−D positive vs negative groups have similar score AUC median (0.699 vs 0.731) and D−C positive vs negative similarly (0.709 vs 0.745). Full-grid exploration found some larger within-cohort correlations (e.g. CRC affinity range with D−C ρ=−0.943, A−C ρ=−1.000; OSCC boundary-edge prevalence with A−C ρ=−0.830; breast label prevalence with A−C ρ=−0.886), but these use n=6/10, were not pre-specified target pairs, and have no multiplicity control; they are only leads and not confirmation. No moderator is validated; no redesign trigger.

### 3.3 Scatter plot

Figure: results/figures/main/FigEXP011_moderator_v01.png (and .pdf). Panels: x = patient-level marker-score tumour AUC; y = P−D AUC contrast (left) and D−C AUC contrast (right); point colour = cohort/label set; triangle = breast S2; all-22 OLS trend is descriptive. Source data: results/figures/source_data/FigEXP011_moderator_v01_source_data.csv.

## 4. S1 test (tumour vs stroma only)

The S1 positive set equals primary; S1 negative is restricted to stroma (normal epithelium excluded). Marker-score tumour AUC (section median) rose as expected for CRC: 0.823 → 0.913; only marginally for OSCC: 0.708 → 0.712 (patient-level and mean values in EXP013_s1_calibration_comparison_v01.csv).

| cohort_id               | edge_score               |   n_patients |   auc_primary |   auc_s1 |   auc_s1_minus_primary |   auprc_primary |   auprc_s1 |   auprc_s1_minus_primary |
|:------------------------|:-------------------------|-------------:|--------------:|---------:|-----------------------:|----------------:|-----------:|-------------------------:|
| OSCC_Arora2023          | D_disagreement           |           10 |        0.6565 |   0.6601 |                 0.0037 |          0.1518 |     0.1457 |                  -0.0062 |
| OSCC_Arora2023          | A_affinity_expected      |           10 |        0.6597 |   0.6628 |                 0.0032 |          0.1519 |     0.1454 |                  -0.0064 |
| OSCC_Arora2023          | P_tumour_state           |           10 |        0.5735 |   0.6025 |                 0.029  |          0.1268 |     0.1295 |                   0.0027 |
| OSCC_Arora2023          | C_current_product        |           10 |        0.6271 |   0.6324 |                 0.0052 |          0.1435 |     0.1398 |                  -0.0038 |
| OSCC_Arora2023          | marker_score_gradient    |           10 |        0.5317 |   0.5412 |                 0.0095 |          0.1006 |     0.0971 |                  -0.0034 |
| OSCC_Arora2023          | m_field_q_aniso_gradient |           10 |        0.5375 |   0.5486 |                 0.0111 |          0.1036 |     0.1009 |                  -0.0027 |
| CRC_CMS_Valdeolivas2024 | D_disagreement           |            6 |        0.6031 |   0.6018 |                -0.0013 |          0.1084 |     0.1476 |                   0.0392 |
| CRC_CMS_Valdeolivas2024 | A_affinity_expected      |            6 |        0.5744 |   0.5884 |                 0.0141 |          0.0915 |     0.1345 |                   0.043  |
| CRC_CMS_Valdeolivas2024 | P_tumour_state           |            6 |        0.7055 |   0.635  |                -0.0704 |          0.1392 |     0.1576 |                   0.0183 |
| CRC_CMS_Valdeolivas2024 | C_current_product        |            6 |        0.682  |   0.6874 |                 0.0053 |          0.1463 |     0.2099 |                   0.0636 |
| CRC_CMS_Valdeolivas2024 | marker_score_gradient    |            6 |        0.7283 |   0.7391 |                 0.0108 |          0.2304 |     0.3125 |                   0.0821 |
| CRC_CMS_Valdeolivas2024 | m_field_q_aniso_gradient |            6 |        0.7289 |   0.7412 |                 0.0123 |          0.2265 |     0.3147 |                   0.0882 |



S1 contrast comparison (AUC; the same columns for AUPRC are in EXP013_s1_contrast_comparison_v01.csv):

| cohort_id               | contrast   |   n_patients |   primary_mean |   primary_ci_low |   primary_ci_high |   primary_n_positive |   s1_mean |   s1_ci_low |   s1_ci_high |   s1_n_positive |   s1_minus_primary |
|:------------------------|:-----------|-------------:|---------------:|-----------------:|------------------:|---------------------:|----------:|------------:|-------------:|----------------:|-------------------:|
| OSCC_Arora2023          | A-C        |           10 |         0.0326 |           0.0168 |            0.0476 |                    9 |    0.0305 |      0.0135 |       0.048  |               9 |            -0.0021 |
| OSCC_Arora2023          | D-C        |           10 |         0.0294 |           0.0109 |            0.0492 |                    8 |    0.0278 |      0.0094 |       0.0488 |               8 |            -0.0016 |
| OSCC_Arora2023          | P-D        |           10 |        -0.083  |          -0.1457 |            0.0009 |                    1 |   -0.0577 |     -0.1278 |       0.0228 |               2 |             0.0253 |
| OSCC_Arora2023          | A-D        |           10 |         0.0032 |          -0.0096 |            0.0163 |                    6 |    0.0027 |     -0.0102 |       0.0164 |               5 |            -0.0005 |
| CRC_CMS_Valdeolivas2024 | A-C        |            6 |        -0.1077 |          -0.1385 |           -0.0698 |                    0 |   -0.0989 |     -0.1309 |      -0.0655 |               0 |             0.0087 |
| CRC_CMS_Valdeolivas2024 | D-C        |            6 |        -0.0789 |          -0.1198 |           -0.046  |                    0 |   -0.0856 |     -0.1315 |      -0.0478 |               0 |            -0.0067 |
| CRC_CMS_Valdeolivas2024 | P-D        |            6 |         0.1023 |          -0.0419 |            0.2452 |                    4 |    0.0332 |     -0.0708 |       0.1433 |               4 |            -0.0691 |
| CRC_CMS_Valdeolivas2024 | A-D        |            6 |        -0.0288 |          -0.0516 |           -0.003  |                    1 |   -0.0134 |     -0.0379 |       0.0118 |               1 |             0.0154 |



**S1 answer**:
- **CRC: C advantage persists.** Under S1, A−C = −0.0989 (0/6 positive; CI −0.1309 to −0.0655), D−C = −0.0856 (0/6; CI −0.1315 to −0.0478); C absolute AUC rises 0.6820→0.6874 while D stays 0.6031→0.6018. Score AUC rises from 0.823 to 0.913, consistent with stronger score. However **P−D collapses from +0.1023 (4/6) to +0.0332 (4/6; CI crosses 0)** and P absolute AUC falls 0.7055→0.6350: no P amplification. The expected amplification is seen for C relative to A/D, not for P.
- **OSCC: D advantage persists.** S1 D−C = +0.0278 (8/10; CI 0.0094–0.0488), A−C = +0.0305 (9/10); D absolute 0.6565→0.6601. P−D shrinks from −0.0830 to −0.0577 (CI crosses 0), so the strongest primary-label signal weakens but does not reverse.

## 5. Secondary dimensions

### 5.1 q_iso / q_init vs q_aniso

Files: results/metrics/EXP013_q_source_summary_v01.csv (16 rows, includes both panels); detailed patient values remain in EXP011_patient_metrics. Epithelial-primary panel: q_aniso mean DAPC AUC = 0.6306, q_iso = 0.6053, q_init = 0.6019. q_aniso has the highest four-score mean in **12/12** cohort×label groups; it is higher than q_iso in **45/48** per-score cells (mean Δ +0.0286) and than q_init in **39/48** (mean Δ +0.0326). But it is not universally best per score: q_iso beats q_aniso only for P in breast primary and CRC primary/S3; q_init beats q_aniso on P and C in CRC primary (C 0.723 vs 0.682; P 0.732 vs 0.705). Averaged over all epithelial-primary groups, q_aniso is highest for D/A/C (0.634/0.627/0.641), while q_init is slightly highest for P (0.626 vs 0.621). Descriptive: anisotropy is useful overall but not uniformly; it mainly helps D/A and not P.

| cohort_id               | label_set   |   n_patients |   q_aniso_mean_DAPC_auc |   q_iso_mean_DAPC_auc |   q_init_mean_DAPC_auc |   q_aniso_minus_q_iso |   q_aniso_minus_q_init |   q_aniso_best_of_4_scores |
|:------------------------|:------------|-------------:|------------------------:|----------------------:|-----------------------:|----------------------:|-----------------------:|---------------------------:|
| BREAST_Wu2021           | S1          |            1 |                  0.6921 |                0.6574 |                 0.6485 |                0.0347 |                 0.0436 |                          4 |
| BREAST_Wu2021           | S2          |            6 |                  0.5909 |                0.5499 |                 0.5386 |                0.041  |                 0.0522 |                          4 |
| BREAST_Wu2021           | S3          |            2 |                  0.6378 |                0.5966 |                 0.5862 |                0.0412 |                 0.0516 |                          3 |
| BREAST_Wu2021           | primary     |            1 |                  0.6853 |                0.6584 |                 0.6283 |                0.0268 |                 0.057  |                          3 |
| CRC_CMS_Valdeolivas2024 | S1          |            6 |                  0.6282 |                0.5938 |                 0.6166 |                0.0343 |                 0.0115 |                          2 |
| CRC_CMS_Valdeolivas2024 | S2          |            6 |                  0.6222 |                0.5935 |                 0.6029 |                0.0287 |                 0.0193 |                          2 |
| CRC_CMS_Valdeolivas2024 | S3          |            6 |                  0.6412 |                0.6083 |                 0.6237 |                0.0329 |                 0.0175 |                          2 |
| CRC_CMS_Valdeolivas2024 | primary     |            6 |                  0.6412 |                0.6083 |                 0.6237 |                0.0329 |                 0.0175 |                          2 |
| OSCC_Arora2023          | S1          |           10 |                  0.6394 |                0.6234 |                 0.614  |                0.016  |                 0.0255 |                          4 |
| OSCC_Arora2023          | S2          |           10 |                  0.6292 |                0.611  |                 0.5972 |                0.0182 |                 0.032  |                          4 |
| OSCC_Arora2023          | S3          |           10 |                  0.6292 |                0.611  |                 0.5972 |                0.0182 |                 0.032  |                          4 |
| OSCC_Arora2023          | primary     |           10 |                  0.6292 |                0.611  |                 0.5972 |                0.0182 |                 0.032  |                          4 |



### 5.2 Node adjacency mean_k6 / max_k6

File: results/metrics/EXP013_node_adjacency_summary_v01.csv (epithelial_primary panel; patient-mean q_aniso node-adjacency AUC; full per-score values for all cohorts and label sets). AUC averages across D/A/P/C by cohort/label:

| cohort_id               | label_set   |   n_patients |   mean_k6_D_auc |   mean_k6_A_auc |   mean_k6_P_auc |   mean_k6_C_auc |   max_k6_D_auc |   max_k6_A_auc |   max_k6_P_auc |   max_k6_C_auc |
|:------------------------|:------------|-------------:|----------------:|----------------:|----------------:|----------------:|---------------:|---------------:|---------------:|---------------:|
| BREAST_Wu2021           | S1          |            1 |           0.655 |           0.669 |           0.681 |           0.672 |          0.652 |          0.671 |          0.703 |          0.671 |
| BREAST_Wu2021           | S2          |            6 |           0.571 |           0.554 |           0.664 |           0.572 |          0.569 |          0.552 |          0.655 |          0.571 |
| BREAST_Wu2021           | S3          |            2 |           0.684 |           0.691 |           0.499 |           0.668 |          0.684 |          0.695 |          0.539 |          0.677 |
| BREAST_Wu2021           | primary     |            1 |           0.657 |           0.66  |           0.694 |           0.656 |          0.648 |          0.658 |          0.706 |          0.662 |
| CRC_CMS_Valdeolivas2024 | S1          |            6 |           0.589 |           0.576 |           0.647 |           0.645 |          0.591 |          0.579 |          0.647 |          0.642 |
| CRC_CMS_Valdeolivas2024 | S2          |            6 |           0.606 |           0.582 |           0.715 |           0.633 |          0.601 |          0.577 |          0.715 |          0.627 |
| CRC_CMS_Valdeolivas2024 | S3          |            6 |           0.591 |           0.561 |           0.714 |           0.637 |          0.582 |          0.553 |          0.704 |          0.623 |
| CRC_CMS_Valdeolivas2024 | primary     |            6 |           0.591 |           0.561 |           0.714 |           0.637 |          0.582 |          0.553 |          0.704 |          0.623 |
| OSCC_Arora2023          | S1          |           10 |           0.658 |           0.661 |           0.591 |           0.649 |          0.663 |          0.665 |          0.632 |          0.656 |
| OSCC_Arora2023          | S2          |           10 |           0.66  |           0.665 |           0.561 |           0.647 |          0.664 |          0.666 |          0.601 |          0.652 |
| OSCC_Arora2023          | S3          |           10 |           0.66  |           0.665 |           0.561 |           0.647 |          0.664 |          0.666 |          0.601 |          0.652 |
| OSCC_Arora2023          | primary     |           10 |           0.66  |           0.665 |           0.561 |           0.647 |          0.664 |          0.666 |          0.601 |          0.652 |



For primary label: OSCC mean_k6 D 0.660 / A 0.664 / P 0.568 / C 0.647 and max_k6 D 0.663 / A 0.666 / P 0.609 / C 0.653; CRC mean_k6 D 0.594 / A 0.570 / P 0.697 / C 0.638 and max_k6 D 0.589 / A 0.565 / P 0.693 / C 0.629. Node adjacency qualitatively follows edge-level (A/D higher in OSCC; P higher in CRC; P highest in breast S2). No new independent claim.

### 5.3 AUPRC direction concordance

File: results/metrics/EXP013_auprc_concordance_v01.csv (64 cohort×label×panel×contrast rows). AUC and AUPRC contrast signs agree in **45/48** epithelial-primary cells and **57/64** including breast ERBB2 panel. The 3 primary-panel discordances are breast S1 A−C (−0.0127 vs +0.0091; n=1), breast S3 D−C (+0.0224 vs −0.0028; n=2), and OSCC S1 A−D (+0.0027 vs −0.0002; n=10, negligible). All other primary-panel contrast directions are concordant; the discordances are not interpreted as effects.



## 6. HER2ST panel comparison — effect of changing the panel

Files: results/metrics/EXP013_her2st_panel_comparison_v01.csv (24 q_aniso edge panel×label×score mean AUC/AUPRC rows), EXP013_her2st_panel_deltas_v01.csv (24 paired per-section deltas), EXP013_her2st_baseline_reference_v01.csv (original-panel baselines only).

Mean q_aniso edge AUC by panel (8 sections):

| label_set   | edge_score          |   breast_erbb2_sensitivity |   epithelial_primary |   her2st_original_panel |
|:------------|:--------------------|---------------------------:|---------------------:|------------------------:|
| primary     | A_affinity_expected |                     0.6065 |               0.5976 |                  0.6155 |
| primary     | C_current_product   |                     0.5785 |               0.5793 |                  0.589  |
| primary     | D_disagreement      |                     0.6043 |               0.6078 |                  0.6105 |
| primary     | P_tumour_state      |                     0.5547 |               0.5546 |                  0.5638 |
| sensitivity | A_affinity_expected |                     0.6296 |               0.6149 |                  0.6377 |
| sensitivity | C_current_product   |                     0.59   |               0.5864 |                  0.5968 |
| sensitivity | D_disagreement      |                     0.6205 |               0.621  |                  0.626  |
| sensitivity | P_tumour_state      |                     0.5595 |               0.5574 |                  0.5637 |



Paired deltas (8 sections; mean over sections; all 4 DAPC scores summarized):

| comparison                                           | label_set   |   mean_delta_AUC_across_4_scores |   min_mean_delta |   max_mean_delta |   n_positive_cells |   n_negative_cells |
|:-----------------------------------------------------|:------------|---------------------------------:|-----------------:|-----------------:|-------------------:|-------------------:|
| breast_erbb2_sensitivity_minus_epithelial_primary    | primary     |                           0.0011 |          -0.0035 |           0.0088 |                 17 |                 15 |
| breast_erbb2_sensitivity_minus_epithelial_primary    | sensitivity |                           0.005  |          -0.0005 |           0.0146 |                 18 |                 14 |
| breast_erbb2_sensitivity_minus_her2st_original_panel | primary     |                          -0.0087 |          -0.0105 |          -0.0062 |                  7 |                 25 |
| breast_erbb2_sensitivity_minus_her2st_original_panel | sensitivity |                          -0.0061 |          -0.0081 |          -0.0041 |                  7 |                 25 |
| epithelial_primary_minus_her2st_original_panel       | primary     |                          -0.0099 |          -0.0179 |          -0.0027 |                 13 |                 19 |
| epithelial_primary_minus_her2st_original_panel       | sensitivity |                          -0.0111 |          -0.0227 |          -0.005  |                 11 |                 21 |



- Changing from EXP008 original panel to external epithelial_primary lowers mean DAPC AUC by 0.0099 (primary labels) or 0.0111 (sensitivity DCIS labels) on average; ERBB2 sensitivity panel lowers it by 0.0087 / 0.0061. ERBB2 vs external primary is +0.0011 / +0.0050 (near zero, not consistently positive). The panel effect is modest relative to between-section heterogeneity and is not a uniformly positive ERBB2 gain.
- Baselines for original EXP008 panel from EXP007 (8 sections): marker-gradient AUC 0.5370 primary / 0.5563 sensitivity; aniso m_field gradient 0.5473 / 0.5676 (AUPRC 0.2417/0.2856 and 0.2493/0.2970). These sit below the original-panel A/D/C AUCs (e.g. primary A 0.6155, D 0.6105, C 0.5890) and above P (0.5638). **New-panel baselines were not present in TASK012 saved outputs and were not recomputed (no-refit rule)**; therefore no new-panel baseline comparison is claimed.

## 7. Verification, limitations, deliverables

- New tests: tests/84_test_moderator_analysis.py (moderator n=22 and counts, Spearman key rho recomputed, absolute table completeness incl breast S2 baselines, S1 sign retention checks, HER2ST panel comparison coverage, figure/source-data consistency). Full suite: 47 passed, 111 warnings in 1.53s; stdout experiments/EXP013_external_moderator/EXP013_pytest_stdout_v01.txt; stderr empty.
- No model fitting or refit was performed; no accepted EXP011 output was modified.
- Limitations: post-hoc; pooled moderator correlation mixes label sets/estimands and cohorts and p-values are unadjusted/descriptive; within-cohort n=6/10; some strong within-cohort correlations in the 20-pair grid may reflect small-n/confounding and are not confirmatory. HER2ST new-panel baselines unavailable without refit. No winner, no redesign ranking, no new confirmation on the same data.
- Outputs: results/metrics/EXP011_moderator_v01.csv; EXP013_moderator_spearman_v01.csv; EXP013_moderator_sign_groups_v01.csv; EXP013_absolute_values_v01.csv; EXP013_absolute_values_long_v01.csv; EXP013_s1_score_comparison_v01.csv; EXP013_s1_contrast_comparison_v01.csv; EXP013_s1_calibration_comparison_v01.csv; EXP013_q_source_summary_v01.csv; EXP013_node_adjacency_summary_v01.csv; EXP013_auprc_concordance_v01.csv; EXP013_her2st_panel_comparison_v01.csv; EXP013_her2st_panel_deltas_v01.csv; EXP013_her2st_baseline_reference_v01.csv; results/figures/main/FigEXP011_moderator_v01.png/.pdf; results/figures/source_data/FigEXP011_moderator_v01_source_data.csv; configs/EXP013_config_v01.json; scripts/36_run_moderator_analysis.py; tests/84_test_moderator_analysis.py; this report.

## 8. Exact commands

    python3 -u scripts/36_run_moderator_analysis.py
    python3 -m pytest -q tests/84_test_moderator_analysis.py
    python3 -m pytest -q > experiments/EXP013_external_moderator/EXP013_pytest_stdout_v01.txt 2> experiments/EXP013_external_moderator/EXP013_pytest_stderr_v01.txt

No model fit command was run. All analysis reads only existing CSV outputs.
