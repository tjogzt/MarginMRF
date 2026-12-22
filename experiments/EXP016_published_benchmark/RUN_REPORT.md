# EXP016 Stage B — matched-input, fixed-K published-method benchmark (RUN_REPORT)

- Date: 2026-12-22 (Asia/Shanghai)
- Task: docs/tasks/TASK018_published_method_benchmark.md
- Approval: docs/tasks/TASK018_STAGE_B_APPROVAL.md (Stage B approved with execution amendments)
- Status: **Stage B executed and completed** — all 228 fits terminal, 228/228 success; all outcomes computed only after the last fit reached terminal status
- Model / harness: DeepSeek Flash; DSH 0.3.0-rc.4; permission preset danger-full-access (standing prior waiver)

## 中文摘要

这是一项 **matched-input, fixed-K benchmark**（匹配输入、固定域数的基准），不是三种方法原生端到端 pipeline 的比较。BayesSpace 1.18.4、SpaGCN 1.2.2、GraphST 1.1.1 在 38 个 primary-analysis sections（HER2ST 8 个 section；OSCC primary 12 个 section/10 患者；CRC primary 12 个 section/6 患者；breast S2 6 个 section/6 患者）上，以 K=4 主分析和 K=2 敏感性分析运行；3 methods × 38 sections × 2 K = 228 次 fit，**228/228 全部成功**。最大 section（4,895 spots）的 gate 先跑并通过：BayesSpace 1,285.2 s、GraphST 124.1 s、SpaGCN 7.86 s；峰值 RSS 2.08 GiB、2.98 GiB、1.28 GiB，均低于 30 分钟 / 32 GiB 阈值。其余 225 次用 8 个单线程 worker、原子 checkpoint，总墙钟 1.89 h（worker 累计 12.55 h），没有任何 fit 超过 30 分钟或 32 GiB，没有失败 fit，没有并发降级或重跑。

主分析只有 **1 个 undefined AUC**：BayesSpace K=2 在 CRC section SN123_A551763_Rep1 产生 690:1 的 2-域分区，所有冻结 hex 边上 domain label 都相同（0 条 disagreement edge）；按预注册规则记为 undefined、不插补。这使 CRC/BayesSpace/K=2 的患者均值只有 5/6 位患者可用。其余 227 个 section-method-K AUC 均成功计算。

主要描述性结果（完整表见第 3–4 节）：在 24 个 method×cohort×K 单元中，有 23 个的平均 AUC **没有超过** anisotropic MarginMRF D；唯一例外是 CRC primary 的 SpaGCN K=4（+0.0464，患者 bootstrap 95% CI −0.0109 至 +0.1037）。HER2ST K=4 的均值分别为 BayesSpace 0.5438、SpaGCN 0.5914、GraphST 0.5802（D 0.6105；best frozen gradient 0.5473）；HER2ST 无方法均值超过 D。CRC 和 breast S2 的 frozen best-gradient baseline 在两个 K 下均高于所有三个方法。OSCC primary 的 6 个 method×K 均值全部低于 D，且与 D 的 6 个 bootstrap 区间均低于 0。全部为描述性：HER2ST n=8 sections，CRC/breast n=6 patients；没有 p 值、没有 winner 宣告、没有跨 cohort pooling。ARI 与 SpaGCN soft D 为次要、单独报告，不能替代 primary hard-label edge-disagreement estimand。

## 1. Scope and interpretation guardrails

This is a **matched-input, fixed-K benchmark** of three locally installed published methods. It is **not** a comparison of each method's native end-to-end pipeline, and it is **not a comprehensive benchmark** of the field.

Matched-input adaptations, all specified before outcomes (protocol v01 + amendments 001–007):

- BayesSpace: all 2,005 matched genes enter PCA via the documented skip.PCA path and scater::runPCA (not the default internal HVG selection); ST platform for HER2ST square grid4, Visium platform for external hex grid; nrep=50000, burn.in=1000, thin=100, q=K, d=15, model=t remain the frozen defaults.
- SpaGCN: **no histology**; k-means initialization with n_clusters=K to fix K; num_pcs=50 and other model settings at defaults; length scale chosen by the official coordinate-scale-aware search_l(p=0.5) helper.
- GraphST: matched genes marked highly_variable so its own HVG reselection is skipped; its documented non-centred max-10 scaling is applied; training seed=0; mclust clustering uses the installed wrapper's fixed internal R seed 2020 (not exposed; not tuned).
- No additional normalisation, gene selection, smoothing, tuning or seed shopping was performed. All methods use the same fit spots, selected genes, log-normalised expression values and coordinates per section. Latent labels never enter fitting.

Exclusions (unchanged): **Cottrazm** and **TUSCAN** (no local H&E images; packages not installed); **Synora** and **SPIAT** (cell-level coordinates/phenotypes unavailable). No statement of comprehensive coverage, state of the art, universal superiority or a declared winner is permitted.

**Comparator selection timing disclosure.** The "best frozen gradient baseline" was fixed from the accepted TASK016 result tables *before* any Stage B outcome. For HER2ST it is the higher of marker gradient and aniso_mfield_gradient by section mean (aniso_mfield_gradient 0.547297 > marker_gradient 0.537024); for OSCC primary and CRC primary it is m_field_grad_auc; for breast S2 it is marker_grad_auc. The mapping is frozen in PROTOCOL_v01.md section 4.5 and recorded with source files in results/metrics/EXP016_comparator_definitions_v01.csv. It was not re-selected after seeing benchmark results. This selection is slightly favourable to the baseline and hence conservative for the benchmark methods.

## 2. Execution record

- **Gate (largest section, 4,895 spots, K=4, one per method, 3 workers):**

| Method | Status | Wall (s) | Peak RSS (MB) |
|---|---:|---:|---:|
| BayesSpace | success | 1285.1934 | 2084.72 |
| SpaGCN | success | 7.8631 | 1281.56 |
| GraphST | success | 124.1172 | 2981.39 |

Gate thresholds: 30 minutes and 32 GiB per fit. Gate flags: none. The three gate fits are included in the 228 Stage B fits and were not rerun.

- **Remaining 225 fits:** 8 single-thread workers; wall time 03:12:05 to 04:43:44 Asia/Shanghai (about 91.6 min); 225/225 success. No resumed runs were needed; already-terminal records are skipped by design.
- **Total:** 228/228 success; 76/76 per method; no fit-level failures, no invalid_output, no timeout, no retries. Maximum observed per-fit wall time 1613.4515 s (26.9 min); maximum peak RSS 2981.39 MB (2.91 GiB); no threshold breach in any fit; no missing checkpoint.
- **Concurrency and resource guard:** gate used 3 workers; main phase used 8 workers; no concurrency change was needed during the main phase. Minimum available host memory observed: 32.81 GiB during the gate, 33.19 GiB during the main phase. Concurrency records: stage_b/concurrency_log_v01.csv. Environment: single-thread OMP/MKL/OPENBLAS, PYTHONHASHSEED=0, torch.set_num_threads(1), R SerialParam (as frozen in Stage A).
- **Blinding timing:** all 228 fits reached terminal status at 04:43:42 (latest completed_at; main runner returned at 04:43:44). The first outcome script was run afterwards, and the outcome metrics file mtime is 04:43:50; no AUC/ARI/contrast was computed while any fit was outstanding. Validation record: experiments/EXP016_published_benchmark/EXP016_stage_b_validation_v01.json.
- **Runtime accounting:** worker-process runtime summed to 45,196.69 s (12.55 h): BayesSpace 41,119.63 s, GraphST 3,679.92 s, SpaGCN 397.13 s. Wall time with 8 workers was 1.89 h. This is within the approved planning expectation of 1.5–3 h and below the Stage A serial projection range of 10–18 h.
- **Integrity check:** the six Stage B A1 records (3 methods × K=4/K=2) exactly reproduced the corresponding Stage A smoke label SHA-256 hashes (all six true), confirming that the full input pipeline and workers reproduce the earlier frozen smoke labels.

## 3. Primary absolute results: hard-label edge-disagreement ROC-AUC

Estimand: for each frozen evaluation edge, s_ij = 1[hard domain label_i != hard domain label_j], evaluated against annotation-derived primary label-change edges with sklearn.metrics.roc_auc_score. HER2ST: grid4 section-level edges (n=8 sections); external: Visium hex edges, patient-mean of section AUCs (10 OSCC patients / 6 CRC / 6 breast S2). K=4 is primary; K=2 is sensitivity and is never selected over K=4.

Values below are mean AUC across the analysis unit (sections for HER2ST, patient means for external). n is the number of available units: n=8 for HER2ST; n=10/6/6 patients for OSCC/CRC/breast S2. The CRC BayesSpace K=2 cell has 5/6 patient means because one section has an undefined AUC (Section 4); it is shown as 5/6 and no patient mean was imputed.

### K=4 (primary)

| Cohort | n | BayesSpace | SpaGCN | GraphST | MarginMRF D | best gradient |
|---|---:|---:|---:|---:|---:|---:|
| HER2ST | 8 | 0.5438 | 0.5914 | 0.5802 | 0.6105 | 0.5473 |
| OSCC_Arora2023 | 10 | 0.5751 | 0.5596 | 0.5587 | 0.6565 | 0.5375 |
| CRC_CMS_Valdeolivas2024 | 6 | 0.5695 | 0.6496 | 0.5460 | 0.6031 | 0.7289 |
| BREAST_Wu2021 | 6 | 0.5073 | 0.5362 | 0.5338 | 0.5735 | 0.5756 |

### K=2 (sensitivity)

| Cohort | n | BayesSpace | SpaGCN | GraphST | MarginMRF D | best gradient |
|---|---:|---:|---:|---:|---:|---:|
| HER2ST | 8 | 0.5284 | 0.5684 | 0.5499 | 0.6105 | 0.5473 |
| OSCC_Arora2023 | 10 | 0.5294 | 0.5503 | 0.5390 | 0.6565 | 0.5375 |
| CRC_CMS_Valdeolivas2024 | 5/6 | 0.5023 | 0.5318 | 0.5057 | 0.6031 | 0.7289 |
| BREAST_Wu2021 | 6 | 0.5160 | 0.5427 | 0.5246 | 0.5735 | 0.5756 |

Full section- and patient-level rows, runtime, status and failures are in results/metrics/EXP016_section_metrics_v01.csv and results/metrics/EXP016_patient_metrics_v01.csv. The 24-cell table including failure and undefined counts is results/metrics/EXP016_cell_summary_v01.csv.

## 4. Paired differences, uncertainty and the one undefined AUC

HER2ST: paired section differences (benchmark minus comparator) are descriptive only; n=8, no p values and no CI-based population claim. External: paired patient differences and paired patient bootstrap (10,000 resamples within cohort, np.random.default_rng(0) fresh per contrast, percentile 2.5–97.5) exactly follow the frozen EXP011 bootstrap algorithm. CRC and breast S2 (n=6) are marked descriptive (n<8); intervals are shown without p-value or winner language. For the one CRC/BayesSpace/K=2 section with undefined AUC, the patient was excluded from that patient-level comparison: n=5 paired patients for that cell and both comparators; no imputation.

### K=4 paired differences

| Cohort | Method | diff vs D (95% CI) | pos/n | diff vs best gradient (95% CI) | pos/n |
|---|---|---:|---:|---:|---:|
| HER2ST | BayesSpace | −0.0667 | 1/8 | −0.0035 | 5/8 |
| HER2ST | SpaGCN | −0.0190 | 4/8 | +0.0441 | 5/8 |
| HER2ST | GraphST | −0.0303 | 2/8 | +0.0329 | 6/8 |
| OSCC_Arora2023 | BayesSpace | −0.0814 [−0.1454, −0.0086] | 1/10 | +0.0376 [+0.0026, +0.0771] | 7/10 |
| OSCC_Arora2023 | SpaGCN | −0.0969 [−0.1638, −0.0288] | 1/10 | +0.0221 [−0.0052, +0.0491] | 6/10 |
| OSCC_Arora2023 | GraphST | −0.0978 [−0.1415, −0.0588] | 0/10 | +0.0212 [−0.0078, +0.0506] | 7/10 |
| CRC_CMS_Valdeolivas2024 | BayesSpace | −0.0336 [−0.1322, +0.1048] | 2/6 | −0.1593 [−0.2202, −0.0972] | 0/6 |
| CRC_CMS_Valdeolivas2024 | SpaGCN | +0.0464 [−0.0109, +0.1037] | 4/6 | −0.0793 [−0.1290, −0.0297] | 1/6 |
| CRC_CMS_Valdeolivas2024 | GraphST | −0.0572 [−0.1060, −0.0039] | 1/6 | −0.1829 [−0.2204, −0.1431] | 0/6 |
| BREAST_Wu2021 | BayesSpace | −0.0663 [−0.2011, +0.0919] | 2/6 | −0.0683 [−0.0988, −0.0415] | 0/6 |
| BREAST_Wu2021 | SpaGCN | −0.0374 [−0.1597, +0.0877] | 3/6 | −0.0394 [−0.0786, +0.0132] | 1/6 |
| BREAST_Wu2021 | GraphST | −0.0398 [−0.1845, +0.1042] | 3/6 | −0.0418 [−0.0817, +0.0060] | 1/6 |

### K=2 paired differences (sensitivity, not selected over K=4)

| Cohort | Method | diff vs D (95% CI) | pos/n | diff vs best gradient (95% CI) | pos/n |
|---|---|---:|---:|---:|---:|
| HER2ST | BayesSpace | −0.0821 | 0/8 | −0.0189 | 4/8 |
| HER2ST | SpaGCN | −0.0421 | 3/8 | +0.0211 | 6/8 |
| HER2ST | GraphST | −0.0606 | 1/8 | +0.0026 | 5/8 |
| OSCC_Arora2023 | BayesSpace | −0.1271 [−0.1811, −0.0720] | 1/10 | −0.0081 [−0.0399, +0.0252] | 2/10 |
| OSCC_Arora2023 | SpaGCN | −0.1062 [−0.1616, −0.0479] | 1/10 | +0.0128 [−0.0151, +0.0363] | 6/10 |
| OSCC_Arora2023 | GraphST | −0.1175 [−0.1739, −0.0618] | 1/10 | +0.0015 [−0.0236, +0.0243] | 5/10 |
| CRC_CMS_Valdeolivas2024 | BayesSpace | −0.1067 [−0.1696, −0.0437] | 0/5 | −0.2352 [−0.3149, −0.1554] | 0/5 |
| CRC_CMS_Valdeolivas2024 | SpaGCN | −0.0714 [−0.1292, −0.0033] | 1/6 | −0.1971 [−0.2472, −0.1489] | 0/6 |
| CRC_CMS_Valdeolivas2024 | GraphST | −0.0974 [−0.1583, −0.0364] | 1/6 | −0.2231 [−0.2936, −0.1536] | 0/6 |
| BREAST_Wu2021 | BayesSpace | −0.0576 [−0.1928, +0.0957] | 2/6 | −0.0596 [−0.0849, −0.0377] | 0/6 |
| BREAST_Wu2021 | SpaGCN | −0.0308 [−0.1531, +0.0962] | 2/6 | −0.0328 [−0.0593, −0.0049] | 2/6 |
| BREAST_Wu2021 | GraphST | −0.0489 [−0.1989, +0.0984] | 3/6 | −0.0510 [−0.1126, +0.0149] | 1/6 |

### Descriptive pattern (no winner)

- Across all 24 method×cohort×K cells, the mean difference versus MarginMRF D was negative in 23. The only positive point estimate was SpaGCN in CRC primary at K=4 (+0.0464; CI includes 0). In OSCC primary all six method×K cells were below D and all six 95% intervals were below 0 (10 patients; descriptive bootstrap).
- In CRC primary and breast S2, the frozen best gradient baseline exceeded all three methods in all 12 method×cohort×K cells (mean differences all negative). In OSCC primary K=4, all three methods exceeded the gradient mean (differences +0.0212 to +0.0376), but only the BayesSpace interval excluded zero. In HER2ST K=4, SpaGCN (+0.0441) and GraphST (+0.0329) exceeded the gradient mean; BayesSpace was essentially level (−0.0035).
- The numerically highest method was not consistent across cohorts: at K=4 it was SpaGCN in HER2ST, CRC primary and breast S2, and BayesSpace in OSCC primary; at K=2 it was SpaGCN in all four cohorts. This is a description of point estimates, not a ranking, winner or superiority claim.
- **The one undefined AUC** (failure event, reported without imputation): BayesSpace, K=2, CRC primary, section SN123_A551763_Rep1, patient A551763. It returned 2 domain labels with counts 690:1 but every frozen hex edge had the same domain label, so hard-label disagreement was constant zero and the AUC is undefined (auc_status=undefined_single_score_class). Fit status is success (labels were produced; n_domains=2); primary AUC is missing; that patient is excluded from the CRC BayesSpace K=2 paired comparison (n=5 of 6 patients). No method×cohort×K cell had a fit failure.
- All 24 method×cohort×K cells and all 48 comparisons are present in the metrics files. No section, method or K was silently dropped.

## 5. Secondary outcomes (separate from the primary; never used to choose a winner)

- **SpaGCN native soft D** (only SpaGCN; uncalibrated DEC responsibilities; D=1−Σ_k q_ik q_jk on the same edges and truth). Mean soft-D ROC-AUC: HER2ST K4 0.6233 / K2 0.5305; OSCC K4 0.5953 / K2 0.6037; CRC K4 0.6888 / K2 0.5025; breast S2 K4 0.5721 / K2 0.6457. These are uncalibrated responsibilities, not calibrated probabilities; no soft assignments were fabricated for BayesSpace or GraphST. Detailed file: results/metrics/EXP016_softd_section_v01.csv and EXP016_softd_summary_v01.csv.
- **Domain-recovery ARI** (adjusted_rand_score(binary primary pathology label, hard domain label) on labelled spots; descriptive; not tumour-segmentation accuracy): section-level mean ARI across the 24 method×cohort×K cells ranged 0.0750 to 0.3354; for example HER2ST K4 means were BayesSpace 0.1262, SpaGCN 0.1676, GraphST 0.2221. Detailed section-level values: results/metrics/EXP016_ari_section_v01.csv; summary: EXP016_ari_summary_v01.csv.
- Both secondary tables are explicitly separate from the primary hard-label edge-disagreement estimand and were not used for any selection. The main report tables above are the primary analysis.

## 6. Runtime, feasibility and concurrency

- All 228 fits completed; 76 per method. The largest-section gate passed within thresholds. No method was infeasible under the agreed matched-input, fixed-K protocol.
- 8-worker main phase: wall time 1.89 h overall (gate start 02:50:24; last completion 04:43:42); worker-time sum 12.55 h. This is consistent with Stage A's planning estimate (at 8 workers, 1.5–3 h) and below the serial 10–18 h projection.
- Memory: maximum single-fit peak RSS 2,981.39 MB; minimum host available memory observed 32.81 GiB (gate) / 33.19 GiB (main). Concurrency: 3 workers for gate, 8 workers for remaining 225; no concurrency reduction required; concurrency log records both invocations.
- Checkpointing: every fit wrote its labels/meta atomically and the orchestrator wrote an atomic per-fit success/failure record after validation; all 228 reached terminal status. No fit success was refitted; no resume was needed in this run. Failed fits would be recorded once and never retried under altered settings.
- Runtime and peak-RSS records, including the anomalous undefined-AUC section, are in results/metrics/EXP016_attempts_summary_v01.csv and results/metrics/EXP016_section_metrics_v01.csv.
- No Stage A smoke artifact was treated as a Stage B outcome; Stage B used the prebuilt matched-input snapshot and separately ran all 228 fits.

## 7. Files, commands, tests and manifest

Main outputs:
- experiments/EXP016_published_benchmark/RUN_REPORT.md (this report)
- results/metrics/EXP016_section_metrics_v01.csv — 228 section-method-K rows with status, runtime, AUC/AUPRC and undefined status
- results/metrics/EXP016_patient_metrics_v01.csv — 132 external patient-method-K rows (131 complete, 1 incomplete)
- results/metrics/EXP016_cell_summary_v01.csv — 24 method×cohort×K cells, including failure/undefined counts
- results/metrics/EXP016_contrasts_v01.csv — 48 paired-difference rows (two comparators per method×cohort×K), with bootstrap CIs
- results/metrics/EXP016_unit_paired_differences_v01.csv — 358 expanded section/patient paired differences
- results/metrics/EXP016_comparator_definitions_v01.csv — frozen comparator definitions and selection timing
- results/metrics/EXP016_attempts_summary_v01.csv — all 228 attempt records: status, runtime, RSS, domain shape, labels hash
- results/metrics/EXP016_ari_section_v01.csv; EXP016_ari_summary_v01.csv
- results/metrics/EXP016_softd_section_v01.csv; EXP016_softd_summary_v01.csv
- results/figures/source_data/EXP016_Fig4_primary_source_data_v01.csv — 24-cell primary source data with comparator means and paired differences
- results/figures/source_data/EXP016_Fig4_secondary_source_data_v01.csv — ARI and soft-D secondary summary source data
- manuscript/main/claim_evidence_ledger_addendum_v01.csv — new BASE claim IDs only; TASK016 ledger untouched
- experiments/EXP016_published_benchmark/EXP016_stage_b_validation_v01.json — blinding, runtime, hash and count checks
- experiments/EXP016_published_benchmark/stage_b/ — 38-section matched input snapshot, 228 atomic attempt records, labels, SpaGCN probabilities, logs, tasks, progress and concurrency records

Commands actually used (from project root):
    python3 scripts/56_build_benchmark_stage_b_inputs.py
    python3 scripts/59_orchestrate_benchmark_stage_b.py --write-tasks --mode status
    python3 scripts/59_orchestrate_benchmark_stage_b.py --mode gate --workers 3
    python3 scripts/59_orchestrate_benchmark_stage_b.py --mode remaining --workers 8
    python3 scripts/60_compute_benchmark_stage_b_outcomes.py
    python3 scripts/61_package_benchmark_stage_b.py
    python3 -m pytest -q

Tests and manifest:
- Tests: tests/88_test_benchmark_stage_b.py plus the Stage A test updated for the now-existing Stage B report; full-suite result is recorded in experiments/EXP016_published_benchmark/EXP016_stage_b_pytest_stdout_v01.txt and EXP016_stage_b_pytest_stderr_v01.txt (final suite: 84 passed, 111 warnings).
- Manifest: scripts/62_append_manifest_benchmark_stage_b.py adds the Stage B deliverables after the Stage A 319-row manifest and hash-verifies every row. One pre-existing Stage A test row (tests/87_test_benchmark_stage_a_protocol.py) was refreshed to its Stage B-compatible hash; old and new hashes are recorded in experiments/EXP016_published_benchmark/EXP016_manifest_update_log_v01.csv. No TASK016/TASK017 ledger or draft was edited. Every per-fit artifact is individually hashed in experiments/EXP016_published_benchmark/stage_b/STAGE_B_ARTIFACT_MANIFEST_v01.csv.

## 8. Limitations

- This is a three-method, matched-input, fixed-K benchmark, not a comprehensive benchmark of the field and not a native end-to-end pipeline comparison. The excluded methods remain Cottrazm/TUSCAN (no local H&E; packages not installed) and Synora/SPIAT (cell-level input unavailable).
- HER2ST analysis is n=8 sections; external CRC and breast S2 are n=6 patients. Those comparisons are descriptive; the n=10 OSCC bootstrap intervals are descriptive intervals without multiplicity-adjusted confirmatory claims. No p values are reported.
- K=4 is primary and K=2 is sensitivity; no K was selected based on outcomes.
- Only one pre-specified seed per method/section was used; for GraphST the mclust wrapper fixes an internal R seed 2020, and this limitation is recorded rather than patched.
- One degenerate BayesSpace K=2 partition made the primary score undefined; that is reported, not imputed. The 228/228 "success" count means valid labels were written, not that every AUC was defined.
- No histology was used for SpaGCN (no local images); no H&E-based methods were included. Matched-input adaptations may not represent the methods' native performance and are fully disclosed above.
- No simulation, clinical translation, mechanism or universal comparison was added in Stage B. No TASK017 draft edits were made.

## 9. Lead decision requested

The benchmark is ready for lead review. The primary source table and paired-difference/section/patient tables offer the candidate data for a new Fig. 4 panel or Supplementary Fig. 4; placement remains for lead decision after inspecting failure modes and patient-level paired differences. The TASK016 ledger is unchanged; the new addendum has new BASE IDs and notes that the older statement that no published-method benchmark was performed is now superseded by EXP016. No manuscript edits are made here.
