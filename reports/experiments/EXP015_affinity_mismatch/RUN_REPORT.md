# EXP015 — TASK015 affinity-mismatch simulation + confirmation-cohort metadata hunt (RUN REPORT)

- Status: COMPLETE — 240-dataset mismatch scan, prespecified gate FAILED, no proxy frozen, no external 22-patient check.

- Date: 2026-12-21 (Asia/Shanghai)

- Task: docs/tasks/TASK015_affinity_mismatch_and_cohort_hunt.md

- Prerequisite: TASK014 accepted (proxy branch not triggered).

- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5. Permission preset: danger-full-access (standing waiver); Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scipy 1.13.1; matplotlib 3.9.3; scikit-learn 1.6.1.

- Config: configs/EXP015_config_v01.json, sha256 15c36f1f08c2c9cc2d68a709ea9daa53cbf406d9f6696ea3cc0187d809143d2e.

- Git: not a git repository; no commit/push. No packages installed. No external data downloaded (metadata queries only; one small metadata.csv read).

- No winner selection or redesign ranking.

## 0. 中文摘要

TASK015 A 完成：复用 EXP014 连续模拟框架，tau 固定 150 µm、score SNR 固定 medium（quality_lambda=1.2），geometry 三档；恶性区拆为 core 与 edge，delta ∈ {0,0.5,1.0,1.5} 个 score SD，edge 占恶性区 {0.2,0.4}，每格 10 seeds → 240 datasets；只报 truth-sign（无 band 变体），每个 dataset 一次 q_aniso fit，无 iso。



**主要结果：失配机制在本模拟中未确认。** P−D 的方向对：pooled cell-mean 从 **0.1959 → 0.1886 → 0.1779 → 0.1678** 单调下降；但**从未翻负**：24/24 个 cell mean 仍为正（最小 0.1408），240/240 个 dataset 仍为正（最小 0.0106）。此外 6 个 geometry×edge-fraction 曲线中只有 5 个严格单调（compact, edge 40% 从 0.213 到 0.223 略升后下降）。D 的绝对 AUC 基本不变（0.763→0.768；最大 cell |ΔD|=0.0084，overall Δ=0.0045）；A 在全部 24 个 cell 都满足 D < A < P（0.817→0.840 居中）；P 0.959→0.936。A 随 delta 略升而不是下降。按预设三条 gate，只有 D 稳定与 A 居中通过；P−D 未翻负，gate 失败。按 TASK015 分支：**停在此处，不做 proxy 阈值冻结，不回 22 患者**；结论定格为“外部异质性真实、C 从未最优、aniso 帮 D/A、P 的失败模式未被模拟复现”，转写作。



**为什么没有翻负（诊断）**：edge 的平均 score 已被压低到显著低于 stroma（delta=1.5 时 mean edge score −0.942 vs stroma −0.346；score tumour AUC 0.912→0.782），但 P 的排序仍基本正确：模型 KMeans/K=4 下 edge 的 q-cluster 平均 affinity 从 −0.041 降到 −0.186，尚未足以把 q-driven P 的排序翻过来；P 仍 0.936，只降了 0.023。因此在这个操作化里，score attenuation 没把 **learned cluster affinity ordering** 反转——这不等同于真实 OSCC pEMT 的 affinity 明确排到间质侧。这是对失配机制的**阴性模拟结果**，不是对真实 OSCC 的否证。



**Proxy 分支**：因为 gate 失败，没有进入 proxy 阈值选择/冻结。4 个 label-free proxy 仍按预注册在 240 datasets / 24 cell means 上计算；但 P−D<0 的正类为 0/24 cells（0/240 datasets），**binary AUC 不可定义**，不可能选阈值；EXP015_proxy_freeze_v01.json 记 NOT_FROZEN__GATE_FAILED，external_22_check_performed=false。描述性 Spearman（**不作选择**）：affinity_range 0.435、affinity_vector_entropy −0.620、corr_p_marker_score 0.037、p_bimodality_coefficient −0.551。



**C — post-hoc affinity range（纯描述，不做检验）**：22 患者 patient-level median（OSCC n=10 / CRC n=6 / breast n=6）：OSCC **0.621**、CRC **0.701**、breast **0.675**；section-level（cohort-defining label set，OSCC primary 12 / CRC primary 12 / breast S2 6）：OSCC 0.607、CRC 0.639、breast 0.675。全部标 post-hoc descriptive、no_test。



**B — confirmation-cohort metadata hunt**：未找到“可立即使用且完整满足条件”的 cohort。最强 pathologist 措辞：GSE284100 卵巢癌 Visium（4 个 Visium sample；Methods 说 experienced pathologist 做 spot-level pathology annotation），但 GEO upload filelist 只有 barcodes/features/matrix+TIFF，没有 annotation 表，需向作者索要。可访问的次选：Zenodo 14620362 肺(5)+肾(3) TLS 队列，h5ad 有手工 spot 标签 TLS/Immune/Tumor/Normal/Unassigned；标注者为 Institute of Pathology 的 expert researchers，是否正式 pathologist 未明，且 lung 亚型是否为 LUAD 未明。HCC Zenodo 19123188 的 22 samples 没有病理词汇（region_label 仅数字 code）。PDAC 仅 metadata screen；Berglund 前列腺仅 1 患者，不适合患者层确认。详见 EXP015_cohort_metadata_hunt_v01.md。



## 1. Design and provenance

- Reuse: EXP014/EXP009 continuous simulator (simulate_exp009) for coords, signed distance d, m_true geometry and marker-score expression; tau=150 µm (middle of four EXP014 tau levels, fixed a priori); quality_lambda=1.2 (EXP014 medium); geometry in {compact, infiltrative, multifocal}; 10 seeds (0..9); 240 datasets; one q_aniso MarginMRF fit each (K=4, beta0=.45, kappa=1.5, lambda_couple=.6, n_iter=40, knn_k=6, anisotropic=true; model seed=simulation seed; no iso).

- Domains: tumour = d<0. edge = top round(edge_fraction * n_tumour) tumour spots by signed distance d (closest to boundary; stable tie order); core = remaining tumour; stroma split by x sign into two domains. Actual edge fractions: 0.202 and 0.399 (small integer rounding).

- Expression sync: non-marker genes (44) got a fixed four-domain expression code: N(0,1) code from rng seed 424242, plus seed-specific N(0,.35) noise; marker panel expression (8 tumour + 8 stromal genes) comes from the EXP014 continuous simulator. Marker (tumour panel) expression in edge spots was attenuated by a scalar c found per dataset by bisection such that mean(core score) − mean(edge score) increases by delta * SD(score0). This realizes delta in observed-score SD units. Mean SD(score0)=1.56; mean target/achieved shifts: 0, 0.78, 1.56, 2.34. Mean c: 0, 1.08, 2.17, 3.47.

- Evaluation: truth-sign only; Delaunay edge graph over all 961 spots (same graph as EXP014 truth_sign; 2,760 edges). No band variants. Metrics: D/A/P/C AUC+AUPRC, marker-score gradient AUC, m_field_q_aniso gradient AUC, score tumour AUC, m_field tumour AUC, affinity range, boundary prevalence, score_corr_mtrue, plus four label-free proxy candidates: affinity_range; affinity_vector_entropy = normalized Shannon entropy of |affinity|/sum|affinity| (log4); corr_p_marker_score = Pearson corr(p, marker score) where p=q@clip((affinity+1)/2,0,1); p_bimodality_coefficient = (skew(p)^2+1)/(excess kurtosis(p)+3).

- Prespecified gate (config EXP015_config_v01.json): (i) pooled cell-mean P−D strictly decreases 0→.5→1→1.5 and is <0 at 1.5; (ii) |mean D(1.5)−mean D(0)| ≤ .03; (iii) pooled mean D < A < P at every delta. Gate = all three. If fail: stop; no proxy freeze; no external check.

- External data use: only EXP011 calibration/moderator files for the requested post-hoc affinity-range cohort table. No external outcome was used to choose thresholds or proxies.

## 2. Dose-response numbers and gate

|   delta_score_sd |     D |     A |     P |     C |    PD |    DC |   scoreAUC |   grad |   range |   shift |     c |   edge_score |   stroma_score |   edge_aff |   qpur |
|-----------------:|------:|------:|------:|------:|------:|------:|-----------:|-------:|--------:|--------:|------:|-------------:|---------------:|-----------:|-------:|
|              0   | 0.763 | 0.817 | 0.959 | 0.738 | 0.196 | 0.025 |      0.912 |  0.548 |   0.881 |    0    | 0     |        1.2   |         -0.456 |     -0.041 |  0.796 |
|              0.5 | 0.765 | 0.82  | 0.954 | 0.725 | 0.189 | 0.04  |      0.883 |  0.515 |   0.904 |    0.78 | 1.084 |        0.55  |         -0.433 |     -0.087 |  0.801 |
|              1   | 0.768 | 0.828 | 0.946 | 0.732 | 0.178 | 0.036 |      0.839 |  0.528 |   0.905 |    1.56 | 2.167 |       -0.159 |         -0.397 |     -0.138 |  0.805 |
|              1.5 | 0.768 | 0.84  | 0.936 | 0.756 | 0.168 | 0.011 |      0.782 |  0.589 |   0.883 |    2.34 | 3.471 |       -0.942 |         -0.346 |     -0.186 |  0.812 |



Prespecified gate: {"gate_passed": false, "decision": "MISMATCH_MECHANISM_NOT_CONFIRMED__STOP_BRANCH"} — details in EXP015_prespecified_gate_v01.json.

- (i) P−D monotone+negative: pooled strictly decreasing=true; negative_at_1.5=false (0.1678); n_cells_negative_at_1.5=0; n_cells_monotone=5/6. FAIL. One non-monotone cell: compact/edge40: 0.213→0.223→0.198→0.195.

- (ii) D stable: overall ΔD=0.0045 ≤0.03; max cell |ΔD(0→1.5)|=0.0084; max any-delta cell |ΔD|=0.0103. PASS.

- (iii) A intermediate: D<A<P at all delta pooled and all 24/24 cells. PASS.

- Consequence: gate failed because P−D did not flip negative; no mechanism confirmation; stop branch per TASK015. No proxy candidate is chosen or threshold frozen; no 22-patient check.

### P−D cell means (mean over 10 seeds)

|                       |   0.0 |   0.5 |   1.0 |   1.5 |
|:----------------------|------:|------:|------:|------:|
| ('compact', 0.2)      | 0.195 | 0.181 | 0.172 | 0.169 |
| ('compact', 0.4)      | 0.213 | 0.223 | 0.198 | 0.195 |
| ('infiltrative', 0.2) | 0.156 | 0.15  | 0.144 | 0.141 |
| ('infiltrative', 0.4) | 0.218 | 0.206 | 0.194 | 0.189 |
| ('multifocal', 0.2)   | 0.169 | 0.162 | 0.155 | 0.153 |
| ('multifocal', 0.4)   | 0.226 | 0.21  | 0.203 | 0.159 |


### D absolute AUC cell means (demonstrates stability)

|                       |   0.0 |   0.5 |   1.0 |   1.5 |
|:----------------------|------:|------:|------:|------:|
| ('compact', 0.2)      | 0.782 | 0.783 | 0.787 | 0.787 |
| ('compact', 0.4)      | 0.714 | 0.719 | 0.724 | 0.722 |
| ('infiltrative', 0.2) | 0.824 | 0.823 | 0.823 | 0.822 |
| ('infiltrative', 0.4) | 0.745 | 0.747 | 0.749 | 0.748 |
| ('multifocal', 0.2)   | 0.798 | 0.798 | 0.801 | 0.802 |
| ('multifocal', 0.4)   | 0.717 | 0.722 | 0.725 | 0.726 |


### Interpretation

- Every component except the required flip is numerically consistent with the mismatch story: pooled P−D monotonically decreases by 0.028 over the full range; D is almost invariant (0.763→0.768, cell max change 0.0084); A is intermediate in every cell and rises modestly from 0.8166 to 0.8402. However the effect is only slight and does not produce the required P failure: no cell mean or seed dataset has P−D<0.

- Edge mean score has already moved below stroma at delta=1.5 (−0.942 vs −0.346), but the fitted K=4 q_aniso edge-cluster affinity fell only from −0.041 to −0.186; P remains 0.936. This is the proximate reason for no flip. The operationalization should not be over-claimed as OSCC pEMT: the cluster-affinity ordering was not fully inverted, whereas the OSCC hypothesis posits a full affinity misranking.

- Edge-fraction 0.4 curves generally start higher and show a slightly larger drop; edge-fraction 0.2 has weaker effects. Geometry differences are modest; highest baseline P−D is multifocal/0.4.

- No band variants were run this round, so no ceiling/saturation issue enters the mismatch readout. Boundary prevalence is constant at 0.041 because truth labels and graph are fixed.

- No post-hoc delta extension (beyond 1.5) was explored to rescue the hypothesis; the prespecified grid stops at 1.5.

## 3. Label-free proxy candidates and freeze record

|    | candidate                |   n_cells |   n_positive_P_minus_D_cells |   n_positive_P_minus_D_datasets |   auc_cell_level |   spearman_rho_with_P_minus_D_cell | usable_for_threshold   | note                                                                        |
|---:|:-------------------------|----------:|-----------------------------:|--------------------------------:|-----------------:|-----------------------------------:|:-----------------------|:----------------------------------------------------------------------------|
|  0 | affinity_range           |        24 |                            0 |                               0 |              nan |                          0.434783  | False                  | AUC undefined: no P−D<0 cell (0/24); no threshold can be selected or frozen |
|  1 | affinity_vector_entropy  |        24 |                            0 |                               0 |              nan |                         -0.62      | False                  | AUC undefined: no P−D<0 cell (0/24); no threshold can be selected or frozen |
|  2 | corr_p_marker_score      |        24 |                            0 |                               0 |              nan |                          0.0365217 | False                  | AUC undefined: no P−D<0 cell (0/24); no threshold can be selected or frozen |
|  3 | p_bimodality_coefficient |        24 |                            0 |                               0 |              nan |                         -0.551304  | False                  | AUC undefined: no P−D<0 cell (0/24); no threshold can be selected or frozen |



- All four proxies vary across cells and are recorded for all 240 datasets; but binary target P−D<0 has zero positive class (0/24 cell means; 0/240 datasets), so AUC is undefined and no threshold can be chosen. No best candidate was selected and no proxy threshold was frozen.

- Spearman values in the table are descriptive only across the 24 cell means; they were NOT used for selection because the prespecified task required AUC for P−D<0, and the gate did not pass.

- EXP015_proxy_freeze_v01.json: status NOT_FROZEN__GATE_FAILED, proxy_frozen=false, threshold=null, external_22_check_performed=false. No external check file generated. Do not use the 22 patients for this proxy.

## 4. C — post-hoc affinity range by cohort (pure description)

| scope                     | cohort_id               | cancer_type   | label_set   |   n_units |   median_affinity_range |       q1 |       q3 |       min |      max | posthoc_descriptive   | no_test   | note                                                                                     |
|:--------------------------|:------------------------|:--------------|:------------|----------:|------------------------:|---------:|---------:|----------:|---------:|:----------------------|:----------|:-----------------------------------------------------------------------------------------|
| patient_level_22          | OSCC_Arora2023          | OSCC          | primary     |        10 |                0.621097 | 0.560497 | 0.656309 | 0.263776  | 0.756979 | True                  | True      | post-hoc descriptive only; 22-patient EXP011 moderator roster; no test                   |
| patient_level_22          | CRC_CMS_Valdeolivas2024 | CRC           | primary     |         6 |                0.701411 | 0.479212 | 0.987987 | 0.315547  | 1.16332  | True                  | True      | post-hoc descriptive only; 22-patient EXP011 moderator roster; no test                   |
| patient_level_22          | BREAST_Wu2021           | breast        | S2          |         6 |                0.675183 | 0.485724 | 0.845208 | 0.138902  | 0.975466 | True                  | True      | post-hoc descriptive only; 22-patient EXP011 moderator roster; no test                   |
| section_level_calibration | OSCC_Arora2023          | OSCC          | primary     |        12 |                0.606875 | 0.528345 | 0.643691 | 0.0728775 | 0.766762 | True                  | True      | post-hoc descriptive only; cohort-defining label set; section-level calibration; no test |
| section_level_calibration | CRC_CMS_Valdeolivas2024 | CRC           | primary     |        12 |                0.638969 | 0.4825   | 1.00763  | 0.300833  | 1.16983  | True                  | True      | post-hoc descriptive only; cohort-defining label set; section-level calibration; no test |
| section_level_calibration | BREAST_Wu2021           | breast        | S2          |         6 |                0.675183 | 0.485724 | 0.845208 | 0.138902  | 0.975466 | True                  | True      | post-hoc descriptive only; cohort-defining label set; section-level calibration; no test |



- These are post-hoc descriptive summaries only: no test, no p value, no selection. Patient-level table uses the same 22-patient EXP011 moderator roster; section-level table uses the cohort-defining label set (OSCC primary, CRC primary, breast S2) from EXP011_calibration_v01.csv.

## 5. B — confirmation-cohort metadata hunt

- Query-only: no data files downloaded. Full table: results/metrics/EXP015_confirmation_cohort_metadata_hunt_v01.csv and narrative: EXP015_cohort_metadata_hunt_v01.md.

- Candidate summary: ovarian GSE284100 = strongest explicit pathologist spot-level annotation statement (experienced pathologist; 4 Visium samples: OMRD_1B, 3A, 4B, 6B) but GSE284100 filelist contains only barcodes/features/MTX+TIFF and no annotation table → contact authors; lung/kidney TLS Zenodo 14620362 = accessible h5ad with manual spot labels TLS/Immune/Tumor/Normal/Unassigned (by expert researchers at Institute of Pathology; not explicitly pathologists; 5 lung + 3 kidney, patient mapping not stated) → next-best to verify; HCC Zenodo 19123188 = 22 Visium samples/13 patient_id values/48 regions, no pathologist vocabulary (numeric region_label codes) → not usable as-is; PDAC 2026 two cohorts = screen only, annotation not verified; Berglund prostate = 1 patient, rejected for patient-level confirmation.

- No cohort currently full criterion; do not download data until lead approves a specific candidate.

## 6. Verification, limits, deliverables

- Tests: tests/86_test_affinity_mismatch_scan.py (4 tests: factorial coverage/calibration; gate/proxy not frozen; cell consistency; figure/source data + posthoc table + metadata screen). Full suite: 56 passed, 111 warnings in 1.36s; log: EXP015_pytest_stdout_v01.txt, stderr empty.

- Files: configs/EXP015_config_v01.json; src/marginmrf/05_affinity_mismatch_simulator.py; scripts/39_run_affinity_mismatch_scan.py; scripts/40_summarise_affinity_mismatch.py; results/metrics/EXP015_mismatch_metrics_v01.csv (240x52); EXP015_mismatch_cell_summary_v01.csv (24 rows); EXP015_proxy_candidate_eval_v01.csv; EXP015_affinity_range_posthoc_v01.csv; EXP015_confirmation_cohort_metadata_hunt_v01.csv; FigEXP015_mismatch_dose_response_v01.png/.pdf + source data; EXP015_prespecified_gate_v01.json; EXP015_proxy_freeze_v01.json; EXP015_cohort_metadata_hunt_v01.md; this report.

- Limits: (1) the mismatch is an operationalization—edge by top signed-distance fraction, fixed domain code for non-marker genes, scalar marker attenuation calibrated to mean score gap; it is not a literal pEMT program. (2) K=4 q_aniso is reused from EXP014; cluster affinity did not invert fully, so P stayed high; a different cluster count or affinity model could behave differently, but that was outside TASK015 prespec. (3) Only truth-sign; no band variants; no post-hoc delta beyond 1.5. (4) Seed-level min P−D was +0.0106, i.e. close to 0, but no flip. (5) C summaries are post-hoc descriptive; not a test. (6) Metadata search is not exhaustive and did not download any data. No winner claims.

- Exact final commands:

    python3 -u scripts/39_run_affinity_mismatch_scan.py

    python3 -u scripts/40_summarise_affinity_mismatch.py

    python3 -m pytest -q
