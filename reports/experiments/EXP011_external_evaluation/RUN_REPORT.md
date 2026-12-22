# EXP011 — TASK012 external evaluation outcomes (RUN REPORT)

- Status: COMPLETE (Stage A + Stage B; no stop triggered; no winner selection)
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK012_external_evaluation.md
- Protocol: v01 (sha256 f2bc5b440945305caa2dd269e29105301fde4c349d37d1e4b64964a113edaa99), amendment01 (sha256 45e79f5dd56bd16bb2eec05a812401b0fb370de938038415196004cc251ea198), amendment02 (sha256 719a756a7209ea10fa287eb5c3e7fe8ba26bf1957ee3681e2aa3793fac8e3520). None edited.
- Config: configs/EXP011_config_v01.json, sha256 798e609bdffaad50200bfad4ce23cae13b6d135d7b6513115535eabd8c294df8.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5.
- Actual permission preset: danger-full-access (standing waiver; recorded as-is; no escalation requested).
- Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scipy 1.13.1; scikit-learn 1.6.1; PyMuPDF 1.28.0; matplotlib 3.9.3.
- Git: workspace is not a git repository; no commit/push.
- Scope: Stage A retrieval/labels/eligibility, then Stage B external fits/outcomes and HER2ST reference gate. No hyperparameter/panel/label changes after Stage B began; no boundary-score winner selected.

## 0. 中文摘要

TASK012 的 Stage A 与 Stage B 已完成，**没有触发停报条件，也没有做 winner selection**。Stage A 先恢复 mapping：从 amendment02 批准的 Arora 等 Nat Commun 2023 Supplementary Information PDF（MOESM1，8,711,259 bytes，sha256 21536b5534dab691e76802ccb7f0f9af04e27b781b7e77710710f09750329719）的 Supplementary Table 1 第2页找到 **12 sample → 10 patient** 映射（sample_1→P1, ..., sample_6→P6, sample_7/sample_8→P7, sample_9/sample_10→P8, sample_11→P9, sample_12→P10；PDF 将 sample_7 的原始样本标签排成 "7"，映射按数值 sample_7 使用并已记录）。GEO GSE208253 的 12 个样本 characteristics 只有 Stage / tissue / library preparation，**无 patient 字段**；所以未走 fallback，不生成 clustering bounds 文件（1485/220 枚举仍作单元测试保留）。CRC mapping 由 Valdeolivas Table 1 升级为 VERIFIED_FROM_PUBLICATION_TABLE；A798015 的 2 个 section 是 design 上的 non-neoplastic sample，记 NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION，不拟合。Crosswalk v02 共 73 行，primary/S1/S2/S3 全有 label 或 exclusion，**UNMAPPED = 0**。Eligibility 预期全过：breast primary 1/6（仅 CID4535）、breast S2 6/6、CRC primary 12/14 sections 且 6/7 patients、OSCC primary 12/12；OSCC 现有 10 个 verified patients。

Stage B 的 HER2ST 回归门通过：原 EXP008 12-gene panel 重打分后 192 个 edge 行（其中96个 primary-label）的 AUC 最大绝对差 **4.99e-13**（AUPRC 4.94e-13，阈值 5e-7）。外部 30 个任一 label set eligible 的 sections（OSCC 12 + CRC 12 + breast 6）做了 primary epithelial-stromal panel aniso+iso；breast 6 sections 另做 ERBB2 sensitivity panel aniso+iso；HER2ST 8 sections × 3 panels（原 EXP008 panel、外部 primary、外部 ERBB2 sensitivity）做 reference 重打分。总计 120 个 aniso/iso fits；无 panel gene missing，无 affinity range zero。A798015 两节不拟合。

主结果（epithelial_primary panel, q_aniso edge AUC, patient-first；否定的结果如实列出，不选 winner）：
- **OSCC primary n=10**：A−C +0.0326（9/10 正；95% CI 0.0168–0.0476），D−C +0.0294（8/10；0.0109–0.0492），P−D −0.0830（1/10；−0.1457–0.0009），A−D +0.0032（6/10；−0.0096–0.0163）。
- **CRC primary n=6**：A−C −0.1077（0/6；−0.1385–−0.0698），D−C −0.0789（0/6；−0.1198–−0.0460），P−D +0.1023（4/6；−0.0419–0.2452），A−D −0.0288（1/6；−0.0516–−0.0030）。
- **Breast primary n=1**：仅单患者描述（A−C −0.0149；D−C −0.0176；P−D +0.0259；A−D +0.0027），不能作 cohort evidence，已从跨队列 range 排除。**Breast 预先规定的 S2 n=6**：A−C −0.0197（2/6），D−C −0.0062（2/6），P−D +0.0766（5/6），A−D −0.0135（2/6），四个 CI 均跨 0；estimand 是 tumour-containing vs non-tumour，不能与 primary 混合。
- **CRC S2 n=6**：A−C −0.0507（0/6），D−C −0.0308（1/6），P−D +0.0864（5/6；0.0301–0.1469），A−D −0.0199（1/6）。OSCC S2/S3 与 primary 完全相同（无 mixed/DCIS 类；只按一次解释）；CRC S3 也与 primary 相同。

方向和量级在队列间不一致：OSCC primary 上 A 和 D 高于 C，而 CRC primary 上 C 高于 A 和 D；跨队列 primary AUC range 全部从负到正（A−C −0.1077 to +0.0326；D−C −0.0789 to +0.0294；P−D −0.0830 to +0.1023；A−D −0.0288 to +0.0032），不支持“某个边界分数在各队列稳定优于 C”的 winner 表述。简单基线也提醒不要过度解读 C：CRC primary 的 marker-score / m_field gradient AUC 0.728/0.729 高于 C=0.682，而 OSCC primary 的基线 0.532/0.537 低于 C=0.627。没有 p-value 或 winner selection；所有区间均为 patient bootstrap descriptive CI。完整数值、每个 patient value（含 n<8）见以下 CSV。

## 1. Stage A — mapping, crosswalk v02, eligibility (no outcomes)

### 1.1 OSCC Supplementary Table 1 / GEO characteristics

- Bounded retrieval used only the amendment02-approved single PDF. Stored at data/raw/OSCC_Arora2023/41467_2023_40271_MOESM1_ESM.pdf; URL https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-40271-4/MediaObjects/41467_2023_40271_MOESM1_ESM.pdf ; bytes 8,711,259; sha256 21536b5534dab691e76802ccb7f0f9af04e27b781b7e77710710f09750329719.
- Recorded as a new row in results/metrics/EXP010_download_log_v01.csv (now 46 data rows; original 45 TASK011 rows unchanged) and data/metadata/download_manifest.csv (now 25 data rows). No other new file was downloaded; GEO per-sample fields were queried as metadata only.
- Extracted Supplementary Table 1 (page 2) verbatim to results/metrics/EXP011_oscc_supplementary_table1_v01.csv (12 rows, 15 clinical columns + provenance). Mapping: sample_1→P1, sample_2→P2, sample_3→P3, sample_4→P4, sample_5→P5, sample_6→P6, sample_7→P7, sample_8→P7, sample_9→P8, sample_10→P8, sample_11→P9, sample_12→P10. PDF lays out the S7 sample ID as "7"; the raw value is retained in sample_label_raw and the canonical ID is sample_7. 12 sample rows → 10 unique patients; P7 and P8 each have two serial sections.
- GEO GSE208253 characteristics for all 12 samples are recorded in results/metrics/EXP011_oscc_geo_characteristics_v01.csv: GSM accession, sample_title, Stage (e.g. Stage IVA), tissue (Oral squamous cell carcinoma (OSCC)), library preparation; no patient-related characteristic field. Thus the mapping source is Supplementary Table 1, not GEO.
- Because the mapping was found, the pre-specified unknown-clustering fallback was **not used**. No results/metrics/EXP011_oscc_clustering_bounds_v01.csv exists. The mapping provenance is results/metrics/EXP011_oscc_mapping_provenance_v01.csv and is also in EXP011_patient_section_map_v02.csv.
- Unit tests still verify the fallback partition counts: 1,485 two-disjoint-pair partitions and 220 triple partitions for 12 sections.

### 1.2 CRC mapping and A798015

- All 14 CRC sections now carry mapping_status VERIFIED_FROM_PUBLICATION_TABLE in results/metrics/EXP011_patient_section_map_v02.csv, citing Valdeolivas et al. 2024 Table 1: A551763=S1_Cec, A595688=S2_Col_R, A416371=S3_Col_R, A120838=S4_Col_Sig, A121573=S5_Rec, A938797=S6_Rec, A798015=S7_Rec/Sig. There are 7 A-number patients with 2 serial sections each.
- A798015 is a design non-neoplastic sample (Table 1 diagnosis; not a failed tumour section): both its sections have sample_status NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION, have n_pos=0 under every label set, are not fitted, and are not in patient summaries. CRC evaluable tumour patients = 6.
- All 32 rows remain in the v02 patient-section map (OSCC mapping is now VERIFIED_FROM_PUBLICATION_TABLE for 12 rows; breast remains VERIFIED_FROM_FILE_METADATA for 6 rows).

### 1.3 Crosswalk v02

- results/metrics/EXP011_label_crosswalk_v02.csv has 73 rows, exactly matching the TASK011 vocabulary, with primary, S1, S2 and S3 numeric labels or exclusion status in separate columns. All 4 status columns have zero UNMAPPED rows (asserted in the script and tests). All previously unmapped categories were resolved by amendment02; no category was hidden or dropped.
- Primary: v01 definitions unchanged. S1: positive as primary; negative restricted to the exact amendment02 §5 lists (OSCC 3 categories; CRC stroma-prefixed + connective tissue_1/2/3/4/6, IC aggregates excluded; breast Stroma + Stroma + adipose tissue); all other non-positive categories excluded and flagged, not mapped negative. S2: mixed tumour-containing categories become positive (CRC four tumor&stroma categories; breast five mixed categories, including Cancer trapped in lymphocyte aggregation); DCIS remains excluded; OSCC has no mixed category so S2=primary. S3: DCIS becomes positive only for breast; mixed remains excluded; OSCC/CRC S3=primary by definition.
- Canonical TASK011 spot files were not edited; labels were derived at analysis time from annotation_raw via this crosswalk.

### 1.4 Eligibility (recomputed under completed crosswalk)

Only eligible sections enter outcome metrics. Frozen thresholds are >=100 labelled fit spots, >=20 positive, >=20 negative, >=10 boundary edges, per label set. Eligible sections/patients after the v02 crosswalk:

| cohort_id               | label_set   |   sections |   patients |
|:------------------------|:------------|-----------:|-----------:|
| BREAST_Wu2021           | primary     |          1 |          1 |
| BREAST_Wu2021           | S1          |          1 |          1 |
| BREAST_Wu2021           | S2          |          6 |          6 |
| BREAST_Wu2021           | S3          |          2 |          2 |
| CRC_CMS_Valdeolivas2024 | primary     |         12 |          6 |
| CRC_CMS_Valdeolivas2024 | S1          |         12 |          6 |
| CRC_CMS_Valdeolivas2024 | S2          |         12 |          6 |
| CRC_CMS_Valdeolivas2024 | S3          |         12 |          6 |
| OSCC_Arora2023          | primary     |         12 |         10 |
| OSCC_Arora2023          | S1          |         12 |         10 |
| OSCC_Arora2023          | S2          |         12 |         10 |
| OSCC_Arora2023          | S3          |         12 |         10 |



- Expected checks all pass exactly: breast primary eligible = 1 (CID4535); breast S2 = 6; CRC primary eligible sections = 12 and eligible patients = 6; OSCC primary = 12. Stage-A validation is experiments/EXP011_external_evaluation/stage_a_validation_v01.json.
- Alias bookkeeping: OSCC S2 and S3 exactly equal primary; CRC S3 equals primary. Those numbers are present in the eligibility and section-metric tables under their label-set names but are not independent evidence and are not separately interpreted. Breast S3 (n=2 patients: CID44971, CID4535) is reported for completeness only.
- 30 unique external sections are eligible under at least one label set; only the two A798015 sections are eligible under none. 30 section/primary-panel pairs plus 6 breast ERBB2-panel pairs were fitted.

## 2. Stage B — frozen pipeline, fits, HER2ST gate

- Preprocessing: exactly amendment01 — library size = sum over all genes; log1p(count/library * 10000); HVG top 2000 by ddof=0 variance of log-normalised counts across fit spots with stable descending argsort; all present panel genes retained; marker score = per-gene z-score across fit spots, mean tumour-side minus mean stromal-side. Fit set is all fit_included spots; labels never enter fitting.
- Graph: Visium hex offsets from array_row/array_col, exactly amendment01. Model: MarginMRF(n_domains=4, beta0=0.45, kappa=1.5, lambda_couple=0.6, n_iter=40, knn_k=6, seed=0) anisotropic and isotropic per section.
- D/A/P/C, q_aniso/q_iso/q_init, marker-score gradient and m_field_q_aniso gradient use the EXP008 code path imported from scripts/19_run_boundary_score_factorial.py (EXP008._edge_scores, _q_and_mf, aggregate, _safe_auc, _safe_ap); no re-derivation and no hyperparameter change. Node adjacency uses mean_k6 and max_k6 with truth = labelled spot adjacent to opposite-label labelled spot; nodes with zero labelled neighbours are excluded and counted in calibration.
- Fits: 30 primary-panel external sections × 2 (aniso/iso) = 60; breast 6 ERBB2 sensitivity panel × 2 = 12; HER2ST 8 reference sections × 3 panels × 2 = 48. Total 120 aniso/iso fits. Fit manifest: results/metrics/EXP011_fit_manifest_v01.csv (36 external rows: 30 epithelial_primary + 6 breast_erbb2_sensitivity; 2 A798015 rows not fitted). Fit spots in the 30 primary-panel sections: 59,363; n_genes_used 2,000–2,006. All panel genes were present in every fitted section; panel_genes_missing empty everywhere; affinity_range_zero is False for all 36 external fits (range 0.0729–1.1698).
- No objective-level subsetting after outcomes: the only post-Stage-A configuration fix was adding the missing preprocessing key library_size_target=10000 to EXP011_config_v01.json before the first external fit or outcome (no numeric before/after change exists; the initial invocation exited at key lookup). No numeric bug fix was made after Stage B outcomes began; no threshold, label, panel, graph or endpoint was changed.
- stderr contains numpy/sklearn RuntimeWarning matmul warnings, the same warning classes seen in the saved EXP008 run; all fitted q rows pass simplex/finiteness checks, all reported AUC/AUPRC are finite and in [0,1]. No result was changed because of a warning.

### HER2ST reference and regression gate

- results/metrics/EXP011_her2st_reference_v01.csv: 3,456 rows = 8 annotated sections × 3 panels (her2st_original_panel, epithelial_primary, breast_erbb2_sensitivity) × primary/sensitivity DCIS labels as in EXP008 × all EXP008 metric cells. The original-panel absolute reproduction gate uses the EXP008 original 12-gene marker panel (EPCAM,KRT8,KRT18,KRT19,CDH1,ERBB2 + COL1A1,COL3A1,DCN,LUM,ACTA2,PDGFRA) and EXP008 grid4_200um edge definition.
- Gate PASSED: 192 edge rows compared (96 primary-label); max abs AUC difference = 4.989e-13 (primary-label max = 4.989e-13), max abs AUPRC difference = 4.942e-13; tolerance 5e-7. Gate JSON: experiments/EXP011_external_evaluation/EXP011_her2st_gate_v01.json.
- Interpretation note (stated explicitly): the external epithelial_primary panel excludes ERBB2 and adds COL1A2, so its HER2ST re-score is a new panel reference and **cannot** reproduce EXP008 original-panel AUCs (max abs AUC difference 0.2223 vs EXP008, as expected). We treat the task's "HER2ST primary-panel edge results must reproduce EXP008" as the original EXP008 primary reference panel; that is the only definition under which a ≤5e-7 reproduction gate is logically meaningful. Results for external primary and ERBB2 sensitivity panels are reported separately in the her2st reference file; they are not pooled with the external-cohort outcomes.

## 3. Outcome results — epithelial_primary panel (q_aniso edge AUC unless stated)

### 3.1 q_aniso edge AUC, patient means (primary and S2)

| cohort_id               | label_set   |   n_patients |   D_disagreement |   A_affinity_expected |   P_tumour_state |   C_current_product |
|:------------------------|:------------|-------------:|-----------------:|----------------------:|-----------------:|--------------------:|
| BREAST_Wu2021           | S2          |            6 |           0.5735 |                0.56   |           0.6501 |              0.5798 |
| BREAST_Wu2021           | primary     |            1 |           0.6737 |                0.6765 |           0.6996 |              0.6914 |
| CRC_CMS_Valdeolivas2024 | S2          |            6 |           0.5979 |                0.5779 |           0.6843 |              0.6286 |
| CRC_CMS_Valdeolivas2024 | primary     |            6 |           0.6031 |                0.5744 |           0.7055 |              0.682  |
| OSCC_Arora2023          | S2          |           10 |           0.6565 |                0.6597 |           0.5735 |              0.6271 |
| OSCC_Arora2023          | primary     |           10 |           0.6565 |                0.6597 |           0.5735 |              0.6271 |



(Values are mean across patients of section q_aniso edge AUC; no pooling of sections. OSCC S2=primary; S2 for CRC/breast is tumour-containing vs non-tumour.)

### 3.2 Primary contrast definitions and patient-bootstrap summary

Primary contrasts are differences of patient-level q_aniso edge AUC: A−C = A_affinity_expected − C_current_product; D−C = D_disagreement − C_current_product; P−D = P_tumour_state − D_disagreement; A−D = A_affinity_expected − D_disagreement. Positive mean = first score has higher AUC. CIs are 10,000-resample patient bootstrap percentiles (numpy default_rng seed 0); all are descriptive and no p-values are reported. Non-alias cohort×label-set rows (OSCC S2/S3 and CRC S3 are exact primary aliases and are not repeated here; alias rows are present in the CSV):

AUC:

| cohort_id               | label_set   | contrast   |   n_patients | mean_ci                    |   median | signs    |
|:------------------------|:------------|:-----------|-------------:|:---------------------------|---------:|:---------|
| BREAST_Wu2021           | S1          | A-C        |            1 | -0.0127 [-0.0127, -0.0127] |  -0.0127 | 0+/1-/00 |
| BREAST_Wu2021           | S1          | A-D        |            1 | +0.0125 [+0.0125, +0.0125] |   0.0125 | 1+/0-/00 |
| BREAST_Wu2021           | S1          | D-C        |            1 | -0.0251 [-0.0251, -0.0251] |  -0.0251 | 0+/1-/00 |
| BREAST_Wu2021           | S1          | P-D        |            1 | +0.0287 [+0.0287, +0.0287] |   0.0287 | 1+/0-/00 |
| BREAST_Wu2021           | S2          | A-C        |            6 | -0.0197 [-0.0503, +0.0097] |  -0.0144 | 2+/4-/00 |
| BREAST_Wu2021           | S2          | A-D        |            6 | -0.0135 [-0.0379, +0.0118] |  -0.0135 | 2+/4-/00 |
| BREAST_Wu2021           | S2          | D-C        |            6 | -0.0062 [-0.0304, +0.0151] |  -0.0026 | 2+/4-/00 |
| BREAST_Wu2021           | S2          | P-D        |            6 | +0.0766 [-0.0219, +0.1671] |   0.0949 | 5+/1-/00 |
| BREAST_Wu2021           | S3          | A-C        |            2 | +0.0277 [-0.0149, +0.0704] |   0.0277 | 1+/1-/00 |
| BREAST_Wu2021           | S3          | A-D        |            2 | +0.0053 [+0.0027, +0.0078] |   0.0053 | 2+/0-/00 |
| BREAST_Wu2021           | S3          | D-C        |            2 | +0.0224 [-0.0176, +0.0625] |   0.0224 | 1+/1-/00 |
| BREAST_Wu2021           | S3          | P-D        |            2 | -0.1759 [-0.3777, +0.0259] |  -0.1759 | 1+/1-/00 |
| BREAST_Wu2021           | primary     | A-C        |            1 | -0.0149 [-0.0149, -0.0149] |  -0.0149 | 0+/1-/00 |
| BREAST_Wu2021           | primary     | A-D        |            1 | +0.0027 [+0.0027, +0.0027] |   0.0027 | 1+/0-/00 |
| BREAST_Wu2021           | primary     | D-C        |            1 | -0.0176 [-0.0176, -0.0176] |  -0.0176 | 0+/1-/00 |
| BREAST_Wu2021           | primary     | P-D        |            1 | +0.0259 [+0.0259, +0.0259] |   0.0259 | 1+/0-/00 |
| CRC_CMS_Valdeolivas2024 | S1          | A-C        |            6 | -0.0989 [-0.1309, -0.0655] |  -0.0996 | 0+/6-/00 |
| CRC_CMS_Valdeolivas2024 | S1          | A-D        |            6 | -0.0134 [-0.0379, +0.0118] |  -0.0145 | 1+/5-/00 |
| CRC_CMS_Valdeolivas2024 | S1          | D-C        |            6 | -0.0856 [-0.1315, -0.0478] |  -0.0824 | 0+/6-/00 |
| CRC_CMS_Valdeolivas2024 | S1          | P-D        |            6 | +0.0332 [-0.0708, +0.1433] |   0.0415 | 4+/2-/00 |
| CRC_CMS_Valdeolivas2024 | S2          | A-C        |            6 | -0.0507 [-0.0706, -0.0282] |  -0.0586 | 0+/6-/00 |
| CRC_CMS_Valdeolivas2024 | S2          | A-D        |            6 | -0.0199 [-0.0370, -0.0036] |  -0.0147 | 1+/5-/00 |
| CRC_CMS_Valdeolivas2024 | S2          | D-C        |            6 | -0.0308 [-0.0548, -0.0110] |  -0.028  | 1+/5-/00 |
| CRC_CMS_Valdeolivas2024 | S2          | P-D        |            6 | +0.0864 [+0.0301, +0.1469] |   0.0898 | 5+/1-/00 |
| CRC_CMS_Valdeolivas2024 | primary     | A-C        |            6 | -0.1077 [-0.1385, -0.0698] |  -0.1277 | 0+/6-/00 |
| CRC_CMS_Valdeolivas2024 | primary     | A-D        |            6 | -0.0288 [-0.0516, -0.0030] |  -0.0319 | 1+/5-/00 |
| CRC_CMS_Valdeolivas2024 | primary     | D-C        |            6 | -0.0789 [-0.1198, -0.0460] |  -0.0715 | 0+/6-/00 |
| CRC_CMS_Valdeolivas2024 | primary     | P-D        |            6 | +0.1023 [-0.0419, +0.2452] |   0.1255 | 4+/2-/00 |
| OSCC_Arora2023          | S1          | A-C        |           10 | +0.0305 [+0.0135, +0.0480] |   0.0309 | 9+/1-/00 |
| OSCC_Arora2023          | S1          | A-D        |           10 | +0.0027 [-0.0102, +0.0164] |  -0.0025 | 5+/5-/00 |
| OSCC_Arora2023          | S1          | D-C        |           10 | +0.0278 [+0.0094, +0.0488] |   0.0161 | 8+/2-/00 |
| OSCC_Arora2023          | S1          | P-D        |           10 | -0.0577 [-0.1278, +0.0228] |  -0.056  | 2+/8-/00 |
| OSCC_Arora2023          | primary     | A-C        |           10 | +0.0326 [+0.0168, +0.0476] |   0.0318 | 9+/1-/00 |
| OSCC_Arora2023          | primary     | A-D        |           10 | +0.0032 [-0.0096, +0.0163] |   0.0054 | 6+/4-/00 |
| OSCC_Arora2023          | primary     | D-C        |           10 | +0.0294 [+0.0109, +0.0492] |   0.0312 | 8+/2-/00 |
| OSCC_Arora2023          | primary     | P-D        |           10 | -0.0830 [-0.1457, +0.0009] |  -0.091  | 1+/9-/00 |



AUPRC (secondary) for the primary and S2 label sets (same fields per row; all other AUPRC contrast cells are in EXP011_contrasts_v01.csv):

| cohort_id               | label_set   | contrast   |   n_patients | mean_ci                    | signs   |
|:------------------------|:------------|:-----------|-------------:|:---------------------------|:--------|
| BREAST_Wu2021           | S2          | A-C        |            6 | -0.0036 [-0.0082, +0.0021] | 1+/5-   |
| BREAST_Wu2021           | S2          | A-D        |            6 | -0.0004 [-0.0072, +0.0066] | 2+/4-   |
| BREAST_Wu2021           | S2          | D-C        |            6 | -0.0031 [-0.0101, +0.0008] | 2+/4-   |
| BREAST_Wu2021           | S2          | P-D        |            6 | +0.0175 [+0.0043, +0.0328] | 5+/1-   |
| BREAST_Wu2021           | primary     | A-C        |            1 | -0.0017 [-0.0017, -0.0017] | 0+/1-   |
| BREAST_Wu2021           | primary     | A-D        |            1 | +0.0190 [+0.0190, +0.0190] | 1+/0-   |
| BREAST_Wu2021           | primary     | D-C        |            1 | -0.0207 [-0.0207, -0.0207] | 0+/1-   |
| BREAST_Wu2021           | primary     | P-D        |            1 | +0.0287 [+0.0287, +0.0287] | 1+/0-   |
| CRC_CMS_Valdeolivas2024 | S2          | A-C        |            6 | -0.0365 [-0.0568, -0.0178] | 0+/6-   |
| CRC_CMS_Valdeolivas2024 | S2          | A-D        |            6 | -0.0134 [-0.0224, -0.0068] | 0+/6-   |
| CRC_CMS_Valdeolivas2024 | S2          | D-C        |            6 | -0.0230 [-0.0478, -0.0013] | 2+/4-   |
| CRC_CMS_Valdeolivas2024 | S2          | P-D        |            6 | +0.0395 [-0.0023, +0.0855] | 4+/2-   |
| CRC_CMS_Valdeolivas2024 | primary     | A-C        |            6 | -0.0548 [-0.0822, -0.0281] | 0+/6-   |
| CRC_CMS_Valdeolivas2024 | primary     | A-D        |            6 | -0.0169 [-0.0275, -0.0060] | 1+/5-   |
| CRC_CMS_Valdeolivas2024 | primary     | D-C        |            6 | -0.0379 [-0.0613, -0.0172] | 0+/6-   |
| CRC_CMS_Valdeolivas2024 | primary     | P-D        |            6 | +0.0308 [-0.0247, +0.0953] | 4+/2-   |
| OSCC_Arora2023          | S2          | A-C        |           10 | +0.0083 [-0.0044, +0.0224] | 9+/1-   |
| OSCC_Arora2023          | S2          | A-D        |           10 | +0.0000 [-0.0134, +0.0127] | 5+/5-   |
| OSCC_Arora2023          | S2          | D-C        |           10 | +0.0083 [+0.0018, +0.0154] | 8+/2-   |
| OSCC_Arora2023          | S2          | P-D        |           10 | -0.0250 [-0.0492, +0.0014] | 1+/9-   |
| OSCC_Arora2023          | primary     | A-C        |           10 | +0.0083 [-0.0044, +0.0224] | 9+/1-   |
| OSCC_Arora2023          | primary     | A-D        |           10 | +0.0000 [-0.0134, +0.0127] | 5+/5-   |
| OSCC_Arora2023          | primary     | D-C        |           10 | +0.0083 [+0.0018, +0.0154] | 8+/2-   |
| OSCC_Arora2023          | primary     | P-D        |           10 | -0.0250 [-0.0492, +0.0014] | 1+/9-   |



Every required contrast field is in results/metrics/EXP011_contrasts_v01.csv, including per-patient values in the patient_values column; all n<8 patient-level values are also exploded in results/metrics/EXP011_n_lt_8_patient_values_v01.csv (352 rows). n=1 rows are marked descriptive_single_patient; n<8 rows are descriptive_n_lt_8. No p-value or winner selection is presented.

### 3.3 Cross-cohort descriptive ranges (AUC; no pooling)

Breast primary (n=1) is excluded from every range; single-patient cohort cells with n<2 (including breast S1) are also excluded by rule. Within each label set, cohort patient-mean contrast values are summarized only as min–max:

| label_set   | contrast   | cohorts_included                                            | range_str          |   range |
|:------------|:-----------|:------------------------------------------------------------|:-------------------|--------:|
| primary     | A-C        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.1077 to +0.0326 |  0.1402 |
| primary     | D-C        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0789 to +0.0294 |  0.1082 |
| primary     | P-D        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0830 to +0.1023 |  0.1853 |
| primary     | A-D        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0288 to +0.0032 |  0.032  |
| S1          | A-C        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0989 to +0.0305 |  0.1294 |
| S1          | D-C        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0856 to +0.0278 |  0.1133 |
| S1          | P-D        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0577 to +0.0332 |  0.0909 |
| S1          | A-D        | CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10                 | -0.0134 to +0.0027 |  0.0161 |
| S2          | A-C        | BREAST_Wu2021:6;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0507 to +0.0326 |  0.0833 |
| S2          | D-C        | BREAST_Wu2021:6;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0308 to +0.0294 |  0.0601 |
| S2          | P-D        | BREAST_Wu2021:6;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0830 to +0.0864 |  0.1694 |
| S2          | A-D        | BREAST_Wu2021:6;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0199 to +0.0032 |  0.0231 |
| S3          | A-C        | BREAST_Wu2021:2;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.1077 to +0.0326 |  0.1402 |
| S3          | D-C        | BREAST_Wu2021:2;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0789 to +0.0294 |  0.1082 |
| S3          | P-D        | BREAST_Wu2021:2;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.1759 to +0.1023 |  0.2782 |
| S3          | A-D        | BREAST_Wu2021:2;CRC_CMS_Valdeolivas2024:6;OSCC_Arora2023:10 | -0.0288 to +0.0053 |  0.0341 |



All 16 intervals span both negative and positive values (every interval includes zero); none gives a sign-consistent cross-cohort separation. S3 includes only the n=2 breast S3 patients plus primary alias values for OSCC/CRC and is descriptive only. AUPRC ranges are in the same CSV (metric=auprc).

### 3.4 Other label sets and alias note

- S1 (tumour vs stroma only): OSCC AUC A−C +0.0305 (9/10), D−C +0.0278 (8/10); CRC A−C −0.0989 (0/6), D−C −0.0856 (0/6), P−D +0.0332 (4/6). Same direction as primary; no reversal or rescue. Breast S1 is n=1 descriptive only.
- CRC S2: A−C −0.0507 (0/6), D−C −0.0308 (1/6), P−D +0.0864 (5/6), A−D −0.0199 (1/6); breast S2 is the pre-specified 6-patient analysis; it is labelled tumour-containing vs non-tumour, never mixed with primary.
- Breast S3 (DCIS counted as tumour, mixed excluded) is n=2 patients (CID44971, CID4535): A−C +0.0277 (1/2), D−C +0.0224 (1/2), P−D −0.1759 (1/2), A−D +0.0053 (2/2). Descriptive only. No mixed+DCIS combination was created.

### 3.5 Baselines, node adjacency, calibration

- Baselines (q_aniso edge AUC patient means, epithelial_primary): OSCC primary marker-score gradient 0.532, m_field gradient 0.537 vs C 0.627; CRC primary 0.728/0.729 vs C 0.682; breast S2 0.576/0.567 vs C 0.580; CRC S2 0.627/0.624 vs C 0.629. Baselines can equal or exceed C. Full baseline rows (edge, per section) are in EXP011_section_metrics_v01.csv with is_baseline=yes.
- Node adjacency q_aniso, primary label, patient-mean AUC examples: OSCC D 0.660, A 0.665, C 0.647, P 0.561 (mean_k6); CRC D 0.591, A 0.561, C 0.637, P 0.714; mean_k6 and max_k6 full values are in EXP011_section_metrics_v01.csv and EXP011_patient_metrics_v01.csv. Zero-labelled-neighbour nodes are excluded from node metrics and counted in EXP011_calibration_v01.csv; across 116 calibration rows 374 of 179,530 labelled instances had zero labelled neighbours.
- Calibration medians by cohort and label_set (epithelial_primary; n = eligible sections; all values for all panels/labels are in EXP011_calibration_v01.csv):

| cohort_id               | label_set   |   n |   marker_auc_med |   mfield_auc_med |   NMI_med |   boundary_prev_med |   label_prev_med |   affrange_med |
|:------------------------|:------------|----:|-----------------:|-----------------:|----------:|--------------------:|-----------------:|---------------:|
| BREAST_Wu2021           | S2          |   6 |            0.706 |            0.737 |     0.145 |               0.022 |            0.823 |          0.675 |
| BREAST_Wu2021           | primary     |   1 |            0.854 |            0.867 |     0.22  |               0.078 |            0.63  |          0.975 |
| CRC_CMS_Valdeolivas2024 | S2          |  12 |            0.758 |            0.76  |     0.125 |               0.14  |            0.458 |          0.639 |
| CRC_CMS_Valdeolivas2024 | primary     |  12 |            0.823 |            0.826 |     0.191 |               0.064 |            0.31  |          0.639 |
| OSCC_Arora2023          | S2          |  12 |            0.708 |            0.749 |     0.272 |               0.073 |            0.643 |          0.607 |
| OSCC_Arora2023          | primary     |  12 |            0.708 |            0.749 |     0.272 |               0.073 |            0.643 |          0.607 |



- Calibration ranges across all 116 section×panel×label_set cells: marker-score tumour AUC 0.414–0.988; m_field_q_aniso tumour AUC 0.354–0.986; argmax q_aniso vs label NMI 0.005–0.528 (median 0.133–0.272 across cohorts); boundary-edge prevalence 0.009–0.254; label prevalence 0.070–0.957; affinity range 0.0729–1.1698; none zero. affinity vectors and neighbour-count histograms are stored per cell in EXP011_calibration_v01.csv.
- The low hard-domain-vs-pathologist-label NMI and the baseline comparisons argue against treating hard q argmax as a validated pathology segmentation; this is a calibration observation, not a change of estimand.

## 4. Verification, deviations, and no-outcome-dependent-changes statement

- Tests: python3 -m pytest -q -> **40 passed, 111 warnings in 1.54s**; stdout experiments/EXP011_external_evaluation/EXP011_pytest_stdout_v01.txt; stderr empty. New test module: tests/83_test_external_evaluation.py (8 tests: crosswalk 73 rows zero UNMAPPED; eligibility expected checks/thresholds; D/A/P/C bounds + zero range; q simplex for every fit cache; HER2ST gate/reference; 1485/220 fallback partitions; synthetic patient aggregation; section-metric grid/bounds).
- Coverage: EXP011_section_metrics_v01.csv = 2,552 rows for 116 eligible section×panel×label_set cells (22 rows each: 12 D/A/P/C × q_aniso/q_iso/q_init edge rows, 2 baseline edge rows, 8 node q_aniso rows); EXP011_patient_metrics_v01.csv = 1,848 rows; EXP011_contrasts_v01.csv = 128 rows; EXP011_calibration_v01.csv = 116 rows; EXP011_her2st_reference_v01.csv = 3,456 rows; EXP011_fit_manifest_v01.csv = 38 rows; EXP011_cross_cohort_ranges_v01.csv = 32 rows; EXP011_n_lt_8_patient_values_v01.csv = 352 rows.
- All reported section AUC/AUPRC are finite and within [0,1]; patient-level aggregates are means of eligible-section values (never pooled sections); all labels came from crosswalk at analysis time; all fitted q rows sum to 1 and are nonnegative; all panel genes present; no affinity-range-zero section.
- Deviations/incidents: (i) initial Stage B invocation exited with KeyError library_size_target before any external fit or outcome; the missing 10000 was added to config preprocessing (final config sha above) and the run restarted; no numeric value was produced before the fix. (ii) HER2ST gate interpretation note in §2; original panel gate passes; external-panel re-scores are separate columns in the same file. (iii) No other deviation; no protocol v01/amendment01/02 edits; no post-outcome numeric bug fix; no winner selection.
- Not created because mapping was found: EXP011_oscc_clustering_bounds_v01.csv. The pre-specified fallback code/counts were still unit-tested.
- No raw public data were edited; canonical TASK011 spots were not modified. The only previous outputs modified are append-only rows in EXP010_download_log_v01.csv and data/metadata/download_manifest.csv for the amendment02-approved Supplementary Information PDF.

## 5. Exact commands (final sequence)

    python3 -u scripts/35_prepare_external_evaluation_stage_a.py
    python3 -u scripts/34_run_external_cohort_evaluation.py --her2st-only > experiments/EXP011_external_evaluation/EXP011_her2st_stdout_v01.txt 2> experiments/EXP011_external_evaluation/EXP011_her2st_stderr_v01.txt
    python3 -u scripts/34_run_external_cohort_evaluation.py --skip-her2st > experiments/EXP011_external_evaluation/EXP011_run_stdout_v01.txt 2> experiments/EXP011_external_evaluation/EXP011_run_stderr_v01.txt
    python3 -m pytest -q > experiments/EXP011_external_evaluation/EXP011_pytest_stdout_v01.txt 2> experiments/EXP011_external_evaluation/EXP011_pytest_stderr_v01.txt

Stage-A passed expected checks before any gate/outcome call. The HER2ST gate was run and passed before external outcomes were computed. No outcome-dependent change was made after Stage B began.

## 6. Deliverables (all relative to project root)

- experiments/EXP011_external_evaluation/RUN_REPORT.md (this file)
- configs/EXP011_config_v01.json (sha256 798e609bdffaad50200bfad4ce23cae13b6d135d7b6513115535eabd8c294df8)
- scripts/34_run_external_cohort_evaluation.py; scripts/35_prepare_external_evaluation_stage_a.py
- tests/83_test_external_evaluation.py
- results/metrics/EXP011_label_crosswalk_v02.csv
- results/metrics/EXP011_eligibility_v01.csv
- results/metrics/EXP011_patient_section_map_v02.csv
- results/metrics/EXP011_oscc_supplementary_table1_v01.csv; EXP011_oscc_geo_characteristics_v01.csv; EXP011_oscc_mapping_provenance_v01.csv
- results/metrics/EXP011_section_metrics_v01.csv; EXP011_patient_metrics_v01.csv; EXP011_contrasts_v01.csv; EXP011_calibration_v01.csv; EXP011_her2st_reference_v01.csv; EXP011_fit_manifest_v01.csv; EXP011_cross_cohort_ranges_v01.csv; EXP011_n_lt_8_patient_values_v01.csv
- experiments/EXP011_external_evaluation/EXP011_her2st_gate_v01.json; EXP011_run_summary_v01.json; stage_a_validation_v01.json; logs.
