# EXP016 Stage A smoke report — HER2ST A1

- Date: 2026-12-22 (Asia/Shanghai)
- Task: docs/tasks/TASK018_published_method_benchmark.md
- Stage: **A only** — frozen protocol plus one-section HER2ST A1 smoke; **Stage B was not run and awaits lead approval**
- Run status: **all three methods succeeded** for K=4 primary, K=2 sensitivity and the K=4 same-seed repeat
- Model / harness: DeepSeek Flash; DSH 0.3.0-rc.4; permission preset danger-full-access (standing prior waiver)
- Protocol: experiments/EXP016_published_benchmark/PROTOCOL_v01.md
- Config: configs/EXP016_config_v01.json

## 摘要（中文）

TASK018 Stage A 已完成。按预注册的匹配输入、K=4 主分析 / K=2 敏感性、seed 0 和无调参设置，三种已安装方法在 HER2ST A1（346 spots × 2,005 genes）上均成功运行并输出 346 个 hard domain labels。K=4 时三者都恰好给出 4 个域，K=2 时都恰好给出 2 个域；三者 K=4 同 seed 重跑的 label SHA-256 与首次完全一致（seed control 通过）。

实测 wall time（每个 K 的 A1 单次 smoke，含进程启动/导入）：BayesSpace ≈ 86 秒，GraphST ≈ 9.9 秒，SpaGCN ≈ 3.45 秒；峰值 RSS 约为 1.14 GB、1.33 GB、0.59 GB。没有方法在 A1 上不可行。未计算或查看任何 benchmark outcome（AUC、ARI、soft D、对照差值均未计算）；Stage B 的 RUN_REPORT / claim addendum / figure source data 均未创建。

全量 Stage B 是 3 methods × 38 eligible sections × 2 K = 228 次 fit。用 A1 平均耗时做最朴素的 ×76 外推只有约 2.1 h，但 A1 的 346 spots 明显小于全部 38 个 section 的平均 1,654 spots（中位数 1,389，最大 4,895），该数字只是下界。按 frozen section sizes 做 spot 数线性外推为 **≈10.0 h serial**（BayesSpace 8.67 h、GraphST 1.00 h、SpaGCN 0.35 h）。对 GraphST 和 SpaGCN，安装的 10X 路径有 dense n×n adjacency，若以 n² 做敏感性外推则两者分别约 7.1 h 和 2.5 h，加上 BayesSpace 的线性估计约 **18.3 h serial**。因此应把 Stage B 视为多小时串行任务（约 10–18 h 量级，未在 >346 spots 的 section 上实测），BayesSpace 占主导。该预算须由 lead 在批准 Stage B 前确认。

## 1. Stage A 验收对照

| Stage A acceptance criterion | Evidence |
|---|---|
| Protocol resolves input format, K, seed, defaults and failure handling for all three methods without reference to outcomes | PROTOCOL_v01.md; final config; sections 4–6 define method inputs, K=4/K=2, seed 0, native defaults and failure handling; amendments 001–007 are pre-outcome environment/interface fixes |
| Smoke test on HER2ST A1 reports status, runtime and output shape per method | STAGE_A_SMOKE_METRICS_v01.csv (9 attempts: K4, K4_repeat, K2 for each method); tables below |
| No full-benchmark outcome is computed or inspected | Stage A metrics have no AUC, ARI, AUPRC, contrast or bootstrap columns; no Stage B RUN_REPORT, claim-ledger addendum or figure source data exists; no external section was run |
| Projected runtime and any infeasibility are stated plainly | Section 6 and the summary above; all three methods feasible on A1; Stage B serial projection ≈10.0–18.3 h, with scaling caveat |

**Stage gate remains closed for Stage B.** This report does not by itself approve any Stage B run.

## 2. Frozen input snapshot and provenance

Frozen HER2ST A1 prepared with scripts/17_run_her2st_pilot.py::_prepare_section("A1", configs/EXP006_config_v01.json), exactly as used by the frozen MarginMRF evaluation. No label entered fitting.

| Item | Frozen value |
|---|---:|
| Fit spots | 346 |
| Selected genes | 2,005 (top-2,000 HVG + marker retention; 12/12 marker genes present) |
| Matrix orientation | spots × genes; log1p-normalized to library size 10,000, frozen target |
| Grid | square, spacing 200 µm; array_col 3–26, array_row 12–28; x 600–5,200 µm, y 2,400–5,600 µm |
| Evaluation edges | 638 grid4 edges; 30 primary-label edge changes; 282 primary-positive spots; 49 primary boundary spots |
| Frozen reference agreement | 638 edges / 30 boundary edges / 282 positive match results/metrics/EXP008_her2st_metrics.csv (A1 q_aniso edge primary row) |

Frozen input files and SHA-256 (full manifest: experiments/EXP016_published_benchmark/smoke_inputs/INPUT_MANIFEST_v01.json, SHA-256 b7137f9c5bff79c1e388d98cccbf54576f3834107a9d05c3bdb5dafaa8bd8ec4):

- A1_X.npy — bb7870125e8a3f0f45066401b076d8098371910eabe8f53db979b7460464a9ad
- A1_X.mtx — bd051b4cc83db90155e39dbdc686afc1da5d640f83d0206117bce687589cc214 (coordinate-real MatrixMarket for R; read-back equals A1_X.npy to max abs diff 3.1e-9)
- A1_coords.tsv — 415c6c300520cfa677bfe620f41c8d0f48e2f729bb9de8123ae32b3d62d27bbb
- A1_genes.tsv — 4273d0426d24213db0e5329987748e10d18cc652b26d376d330cc34d2d598a46
- A1_meta.json — c635489669dc5068d3eedeb382973e9f61346d590810a465e5d71c72c1984232
- Source A1 count matrix — d91035e5d8a9c4ce7865e4c61446deec1a7318602d41b3220e9fcb3ce7e41fe3
- Source A1 selection — 9618e2a3e543dd997274d45c622b1b4dcc3b8a7be6938393e55e2dc37025981d
- Source A1 labeled coordinates — 23a0a68dccd54a8397ea4066994edb7110e88373d5b3bc6e35254dda9253fa5f

Protocol SHA-256: a798f4757ad7ec95db8e01e1566e28a68e6ab1974fc65b8e0cb21065d9c83cc1
Config SHA-256: 28052fb444272191f7c7cf3f047b74aebf4c997951e846ff47c0352d392e18cf

## 3. Environment and installed method identity

Python 3.12.7; R 4.5.0; macOS arm64, 16 logical CPUs, 128 GiB RAM; CPU only. Worker compute environment: OMP_NUM_THREADS=1, MKL_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, PYTHONHASHSEED=0, PYTHONUNBUFFERED=1, KMP_DUPLICATE_LIB_OK=TRUE (the last is the documented macOS libomp workaround, amendment 001); Python workers also torch.set_num_threads(1). R preprocessing uses SerialParam and ExactParam; BayesSpace clustering uses the package's MCMC defaults (nrep=50000, burn.in=1000, thin=100).

Software: BayesSpace 1.18.4 (R/Bioconductor), mclust 6.1.2 (R), scater 1.36.0, scran 1.36.0; SpaGCN 1.2.2; GraphST 1.1.1; torch 2.7.0; torch-geometric 2.7.0; scanpy 1.11.4; anndata 0.12.1; scikit-learn 1.6.1; scipy 1.13.1; numpy 2.2.6; pandas 2.3.3; numba 0.61.2; rpy2 3.6.8. No package was installed, upgraded or modified by this task.

Installed-source SHA-256 recorded:

- SpaGCN/SpaGCN.py — 7ea092fd34944806a40755e86c1a9300694f11ed68eebb05684b65bd4c3f02db
- SpaGCN/models.py — 3dfcc1df0954b125fa91d8e51052dfebaee014bec72290884debb40a2908181d
- SpaGCN/calculate_adj.py — adf14fdef249201c639dcc55c233dc8d643a610f88132af98ae19247f1d49488
- GraphST/GraphST.py — 40f0accd1d49635a4aa6bd70ee645950a7adcd14209c05a85eacf33002ca8030
- GraphST/utils.py — 3d2833cec32429c4c4cf9726130fb1d77c8a830793b5f3c7f7ed896ef70ff388
- GraphST/preprocess.py — 0c94025053ac64dbdd8ddd9f29e32a54d3d87ff77babe3961fa60bed22fd0739
- BayesSpace/DESCRIPTION — c44d71bb49fa6e08204d69ff831439c647f65dd4c1f7c243bcab8a8dc17376fa
- BayesSpace/R/BayesSpace.rdb — 27d30e813f9b1941885b575f61b4adc4ce5782b8cd0a4ddec3525c12249d1332
- BayesSpace/R/BayesSpace.rdx — 25b433b9bb0bebf21b5e05abf1262d09e1f8de22a294c3b76d7296d88bf6eef9

The installed GraphST source contains pre-existing SPARSE-PATCH comments for graph_neigh (no package file was modified by TASK018).

## 4. Methods actually run (see protocol and amendments for full detail)

- **BayesSpace 1.18.4:** SingleCellExperiment with matched logcounts and array_row/array_col; spatialPreprocess(platform="ST", n.PCs=15, skip.PCA=TRUE, log.normalize=FALSE) then scater::runPCA on all 2,005 matched genes (subset_row=rownames(sce), ncomponents=15); rowData(sce)$is.HVG set TRUE for all 2,005 after verifying the 2,005-gene retention; spatialCluster(q=K, use.dimred="PCA", d=15, platform="ST", model="t", precision="equal", init.method="mclust", nrep=50000, burn.in=1000, thin=100). set.seed(0) before preprocessing and before clustering.
- **SpaGCN 1.2.2 (no histology):** AnnData X = matched log-normalized matrix; calculate_adj_matrix(x, y, histology=False); l = search_l(p=0.5, adj=adj, start=0.01, end=1000, tol=0.01, max_run=100) = 97.6652734375; SpaGCN(); set_l(l); train(adata, adj, num_pcs=50, lr=0.005, max_epochs=2000, weight_decay=0, opt="admin", init_spa=True, init="kmeans", n_clusters=K, tol=1e-3); predict() -> hard labels and (346×K) responsibilities. Seeds random/numpy/torch = 0; CPU.
- **GraphST 1.1.1:** AnnData X = matched log-normalized matrix; adata.obsm["spatial"]=coords; adata.var["highly_variable"]=TRUE for all matched genes (so GraphST does not reselect HVGs); scanpy.pp.scale(zero_center=False, max_value=10) as GraphST's documented scaling; GraphST(device="cpu", random_seed=0, epochs=600, deconvolution=False, datatype="10X").train(); GraphST.clustering(n_clusters=K, method="mclust", refinement=False). Training seed 0; mclust wrapper fixes its internal R seed to 2020 (not exposed by the wrapper and not tuned). CPU.

Matching rationale: same fit spots, same selected genes, same log-normalized values and same coordinates for all methods; the only adaptations are those recorded in protocol sections 4 and the pre-outcome amendments (BayesSpace all-gene PCA via skip.PCA; GraphST's documented non-centred max-10 scaling; no histology for SpaGCN; no extra normalization, gene selection or smoothing).

## 5. Stage A smoke results

All attempts: 346 input spots, 2,005 input genes, 346 output hard labels. **No outcome metric was computed.** Runtime is full subprocess wall time including imports/startup (the Linux/macOS /usr/bin/time -l measured real time in seconds); peak RSS is the child-process maximum resident set size in MB. K4_repeat is an identical-setting repeat used only for seed control.

| Method | K | Attempt | Status | Wall (s) | Peak RSS (MB) | n_domains | Domain counts (label: count) |
|---|---:|---|---|---:|---:|---:|---|
| BayesSpace 1.18.4 | 4 | K4 | success | 85.8613 | 1143.33 | 4 | 1:169, 2:62, 3:28, 4:87 |
| BayesSpace 1.18.4 | 4 | K4_repeat | success | 86.2522 | 1145.56 | 4 | 1:169, 2:62, 3:28, 4:87 |
| BayesSpace 1.18.4 | 2 | K2 | success | 85.5211 | 1143.06 | 2 | 1:318, 2:28 |
| SpaGCN 1.2.2 | 4 | K4 | success | 3.4579 | 593.98 | 4 | 0:153, 1:37, 2:122, 3:34 |
| SpaGCN 1.2.2 | 4 | K4_repeat | success | 3.4199 | 594.75 | 4 | 0:153, 1:37, 2:122, 3:34 |
| SpaGCN 1.2.2 | 2 | K2 | success | 3.4698 | 603.42 | 2 | 0:226, 1:120 |
| GraphST 1.1.1 | 4 | K4 | success | 9.8745 | 1326.02 | 4 | 1:223, 2:39, 3:34, 4:50 |
| GraphST 1.1.1 | 4 | K4_repeat | success | 9.8066 | 1323.00 | 4 | 1:223, 2:39, 3:34, 4:50 |
| GraphST 1.1.1 | 2 | K2 | success | 9.9421 | 1254.33 | 2 | 1:305, 2:41 |

Additional output-shape checks:

- **SpaGCN:** K4 likelihood responsibilities shape [346, 4]; K2 [346, 2]; all finite; max |row sums − 1| = 1.04e-7 (K4) and 8.94e-8 (K2). Recorded l = 97.6652734375. This is the only method for which a native soft assignment exists for the planned secondary soft-D score; it will be reported as uncalibrated.
- **GraphST:** embedding shape [346, 2005] finite; cluster PCA embedding shape [346, 20] finite. mclust returns 4 / 2 labels as shown. GraphST does not expose soft assignments through the installed wrapper, so none were fabricated.
- **BayesSpace:** no retained native soft assignment; none fabricated. All 2,005 matched genes entered the PCA after the amendment-007 fix; 15 PCs.

**Seed control:** K4 and K4_repeat label files are identical per method (same SHA-256), and row-wise identical labels would follow from the SHA-256 identity: BayesSpace 411df490ad8f48d3e4a6b650a4fe33743117437d8d23d008d5383584b32103a5; SpaGCN 4b563c50b562175a042be16977ef841ccda83de9cd3b9d2ca205f65fcf385484; GraphST 166a05290e45d1abd97a254dd679df90e14accc2ced60dc324e45326b0200a93. K2 is a different K and was not a seed-repeat test. Exact per-attempt records, including label hashes, are in STAGE_A_SMOKE_METRICS_v01.csv.

## 6. Projected Stage B runtime and feasibility

**Workload (frozen, not run):** 3 methods × 38 eligible primary-analysis sections × 2 K = **228 fits**: 8 HER2ST sections + 30 external sections (12 OSCC primary + 12 CRC primary + 6 breast S2 with the epithelial_primary panel) and 22 patients. External sections are patient-first aggregated; no pooling and no sensitivity label sets are in Stage B.

**Measured A1 mean wall time** over the 3 successful attempts (K4, K4_repeat, K2): BayesSpace 85.8782 s, SpaGCN 3.4492 s, GraphST 9.8744 s; overall mean sum 99.2018 s per all-3-methods A1 block.

| Projection | BayesSpace | SpaGCN | GraphST | Total |
|---|---:|---:|---:|---:|
| Naive A1 wall × 76 per method (all A1-size) | 1.813 h | 0.073 h | 0.208 h | **2.094 h** |
| Spot-count linear scaling over 38 frozen sections, both K | 8.666 h | 0.348 h | 0.996 h | **10.010 h** |
| Quadratic-in-spots sensitivity for dense-adjacency methods; BayesSpace kept linear | 8.666 h (linear) | 2.483 h | 7.109 h | **18.258 h** |

Basis and caveats:
- Frozen section fit-spot sizes from the EXP011 eligibility/fit manifest (epithelial_primary rows) and EXP007 covariates: total 62,844 spots; mean 1,653.8, median 1,389, min 176, max 4,895; A1 = 346. The section spot total is 181.63× A1, so the naive A1 × 76 projection ignores the much larger external sections and is only an arithmetic lower reference.
- The spot-linear row assumes every method's wall time scales linearly with spot count (sum n_s = 62,844; 2 K; total-factor 363.26 versus A1). The quadratic row is a sensitivity, not an upper bound: SpaGCN's adjacency is n×n and GraphST's installed 10X path builds a dense n×n adjacency, so their cost could grow faster than linear. No scaling exponent was measured beyond A1 (346 spots); the largest section has 4,895 spots. Actual runtimes may be higher.
- Memory: A1 peaks are 0.59–1.33 GB per process. At the largest section a single dense 4,895×4,895 float32 adjacency alone is ~96 MB; large-section memory was not measured. No OOM occurred in A1; 128 GiB host memory appears ample for a serial attempt but is not an empirical guarantee for every method×section.
- **Infeasibility:** no included method was infeasible on A1: all three produced valid hard labels at both K and identically reproducible K4 labels. The only excluded methods are Cottrazm/TUSCAN (no local H&E; packages not installed) and Synora/SPIAT (cell-level input unavailable); this is not a comprehensive benchmark. If Stage B is approved, its practical planning range should be at least ~10 h and plausibly up to ~18 h serial from the frozen section sizes; this estimate was not measured on any external section. Parallelisation across independent fits was not part of this protocol and was not done.

## 7. Pre-outcome amendments and failure modes encountered

No benchmark outcome was computed before or during these adjustments; none of these changes was chosen from AUC/ARI. All failed records are preserved in experiments/EXP016_published_benchmark/smoke_logs/ with names containing attempt1/2/3/...; the final success record for each attempt is the unsuffixed file. The final protocol is PROTOCOL_v01.md (hash a798f4757ad7ec95db8e01e1566e28a68e6ab1974fc65b8e0cb21065d9c83cc1), and the final config carries the full amendment list (001–007).

| Amendment | Trigger observed before outcome | Resolution (scientific setting unchanged) |
|---|---|---|
| 001 | macOS OMP Error #15: two libomp runtimes loaded when SpaGCN started (worker exit -6) | Add documented KMP_DUPLICATE_LIB_OK=TRUE to worker env; preserve single-thread settings |
| 002 | find_l(p=0.5, adj) returned None: its hard-coded 0.5–2.0 length grid is in µm units; P was 0 at all tested l | Use official SpaGCN.util search_l(p=0.5, adj, start=0.01, end=1000, tol=0.01, max_run=100), returned l=97.6652734375; p and all model settings unchanged |
| 003 | torch.set_num_threads(1) before SpaGCN's numba adjacency reproducibly segfaulted (exit -11) | Import torch, compute adjacency/search_l first, then set torch threads to 1 before model construction |
| 004 | Explicit top-level torch import before SpaGCN import reproduced the numba adjacency segfault | Keep anndata/general imports, import SpaGCN first, then import torch; no numeric change |
| 005 | GraphST.train() return was discarded, giving KeyError('emb'); rpy2 3.6.8 numpy2ri.activate now raises DeprecationWarning before mclust | Assign returned AnnData (native API); use a no-op shim only for rpy2 numpy2ri.activate, with numpy2rpy conversion checked |
| 006 | mclust 6.1.2: dimnames(x) <- dn length error because rpy2 matrix had no column names | Adapter adds deterministic PC1..PC20 column names to the converted 2D embedding matrix; values/order/Euclidean graph unchanged |
| 007 | BayesSpace n.HVGs=nrow(sce)=2005 retained only 785 scran positive-bio genes, failing the pre-specified gene-retention assertion | Use BayesSpace's documented skip.PCA path then scater::runPCA on all 2,005 matched genes; set is.HVG TRUE for all; same d=15, q=K, MCMC and seed |

Also fixed without an amendment (serialization and harness only): the R MatrixMarket file initially used dense array format (R Matrix::readMM failed); switched to coordinate real with numerically equivalent read-back; the R worker now attaches BiocParallel/BiocSingular/scater namespaces; the orchestrator now treats worker-success as a success before label validation. The first successful SpaGCN worker result (before the orchestrator status flag fix) was re-run; its successful rerun is the recorded K4 row. Initial failed records and the full per-attempt logs are retained, not deleted.

**Failure handling for Stage B (pre-specified in protocol):** a failed section/method/K is missing with reason and is never imputed or replaced; no retry with another seed/K/preprocessing; an undefined single-class edge score is marked undefined, not imputed; every method × cohort × K cell will be reported. Stochastic seeds and the GraphST fixed mclust seed limitation are recorded above. No method-level infeasibility was found at A1.

## 8. Commands and output files

Final success run sequence (from project root; see exact launcher in scripts/52_orchestrate_benchmark_stage_a.py):

    python3 scripts/49_prepare_benchmark_stage_a.py
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method SpaGCN --attempts K4
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method SpaGCN --attempts K4_repeat,K2
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method GraphST --attempts K4
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method GraphST --attempts K4_repeat,K2
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method BayesSpace --attempts K4
    python3 scripts/52_orchestrate_benchmark_stage_a.py --method BayesSpace --attempts K4_repeat,K2
    python3 scripts/54_collate_benchmark_stage_a.py
    python3 -m pytest -q

Key outputs (all inside the project root):
- experiments/EXP016_published_benchmark/PROTOCOL_v01.md — frozen protocol + amendments 001–007
- experiments/EXP016_published_benchmark/STAGE_A_SMOKE_REPORT_v01.md — this report
- experiments/EXP016_published_benchmark/STAGE_A_SMOKE_METRICS_v01.csv — 9 final attempts: status, runtime, RSS, shape, domain counts, label hashes, logs
- experiments/EXP016_published_benchmark/STAGE_A_SMOKE_PROJECTION_v01.csv — runtime projection table
- experiments/EXP016_published_benchmark/STAGE_A_SMOKE_SUMMARY_v01.json — machine-readable Stage A summary (no_outcome, projection, seed checks)
- experiments/EXP016_published_benchmark/smoke_inputs/ — A1_X.npy, A1_X.mtx, coords, genes, meta, INPUT_MANIFEST_v01.json
- experiments/EXP016_published_benchmark/smoke_outputs/ — 9 label CSVs (346 rows each) + 3 SpaGCN responsibility .npy files
- experiments/EXP016_published_benchmark/smoke_logs/ — 9 final attempt records/logs plus all preserved failed-attempt records/logs
- scripts/49_prepare_benchmark_stage_a.py; scripts/50_run_bayesspace_stage_a_smoke.R; scripts/51_run_python_stage_a_smoke.py; scripts/52_orchestrate_benchmark_stage_a.py; scripts/53_apply_benchmark_protocol_amendment.py; scripts/54_collate_benchmark_stage_a.py
- tests/87_test_benchmark_stage_a_protocol.py — Stage A acceptance tests
- configs/EXP016_config_v01.json — config (methods, K, seed, inputs, projection, amendments)

Manifest: Stage A outputs are appended to results/OUTPUT_MANIFEST.csv by scripts/55_append_manifest_benchmark_stage_a.py; the TASK016/TASK017 rows are untouched. No TASK016 deliverable, no TASK017 draft, and no claim ledger were edited in TASK018. Tests run: full suite **78 passed, 111 warnings in 1.45 s** (includes the new Stage A acceptance tests); captured in EXP016_pytest_stdout_v01.txt and EXP016_pytest_stderr_v01.txt.

## 9. Blockers and requested decision

- **Stage A blockers:** none.
- **Unresolved / not yet tested:** actual runtime and memory on external sections (>346 spots; up to 4,895); these cannot be measured without a Stage B run. A1 seed control passed but is not a guarantee for other sections.
- **Requested lead decision:** review PROTOCOL_v01.md and this Stage A report, then explicitly approve or reject Stage B. If approved, the pre-specified protocol will be used without further tuning. Until then this session stops after Stage A; no full benchmark, analysis, or final outcome exists.
