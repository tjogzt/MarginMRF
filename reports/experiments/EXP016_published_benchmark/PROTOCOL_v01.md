# EXP016 — prespecified published-method benchmark, protocol v01

**Status:** Stage A frozen protocol; written before any Stage B outcome was computed.
**Date:** 2026-12-22 (Asia/Shanghai)
**Task:** docs/tasks/TASK018_published_method_benchmark.md
**Scope:** narrow unfreeze for a prespecified benchmark of three locally installed published spatial-domain methods against frozen MarginMRF edge-level estimands. No other analysis is unfrozen. Draft v01 is not edited in TASK018; its corrections are deferred to TASK019.

## 0. Stage gate

Stage A (this session) writes this protocol and runs a single-section HER2ST A1 smoke test per method. Stage A reports status, runtime, memory, output shape, seed control and failure modes, and stops. **Stage B is not run, no full-benchmark AUC/ARI/contrast is computed or inspected, and Stage B requires explicit lead approval after review of this protocol and the Stage A smoke report.**

No package installation, no downloads, no histology acquisition, no hyperparameter tuning, no seed shopping, no MarginMRF refit.

## 1. Methods in scope and exclusions

Included (already installed; versions recorded from the local installation):
- BayesSpace 1.18.4 (R 4.5.0; Bioconductor package, R command line).
- SpaGCN 1.2.2 (Python 3.12.7), run **without histology**.
- GraphST 1.1.1 (Python 3.12.7), CPU.

Installed-source identity is recorded by version and by the SHA-256 of the relevant installed source files in the Stage A report.

Excluded explicitly (and must remain stated in any final benchmark section):
- **Cottrazm** and **TUSCAN**: no local H&E images; packages not installed. Both require histology and were not run.
- **Synora** and **SPIAT**: cell-level coordinates/phenotypes required for the primary intended use; only spot-level Visium data are available locally. Neither was run.
- **spatial-domain benchmark papers** are not candidate methods and were not benchmarked.

This is therefore a **three-method benchmark**, not a comprehensive benchmark of the field. No statement of "state of the art", universal superiority or a winner is permitted.

## 2. Frozen cohorts, units and labels

Only the main label definitions accepted in TASK016/TASK017 are benchmarked; sensitivity label sets are not benchmarked (CRC S1 remains a MarginMRF sensitivity result only). No sensitivity label-set contrast is promoted to a benchmark endpoint.

- **HER2ST pilot:** 8 pathologist-annotated sections (A1, B1, C1, D1, E1, F1, G2, H1), **section unit**, primary label = invasive cancer vs all other labels. The 346 fit spots of A1 are all labelled evaluation spots; the per-section edge set is the same unordered grid4 edge set used by TASK016 (spacing_um=200). Section-level boundary AUCs are descriptive (n=8, no p values, no CI-based inference).
- **External:** **OSCC primary** (10 patients, 12 sections), **CRC primary** (6 patients, 12 sections), **breast S2** (6 patients, 6 sections), all with the epithelial_primary panel. Patients are the unit; patient-first aggregation means section AUCs are averaged within patient and patient means are then summarised across patients. **No pooling across cohorts.** Sections are nested within patient and are never treated as independent patients.
- The external breast S2 definition is tumour-containing categories counted as tumour (per the frozen external protocol); it is analysed separately and is not the primary-label breast analysis. Breast primary (n=1) is not part of this benchmark.

## 3. Matched inputs

All methods for a given section receive the **same fit spots, same selected genes, same log-normalised expression and same coordinates** as the frozen MarginMRF evaluation. Labels never enter fitting, K, seed selection or failure handling.

- **HER2ST preparation:** use scripts/17_run_her2st_pilot.py::_prepare_section(section, configs/EXP006_config_v01.json) exactly as frozen. For A1 this yields **346 spots × 2,005 genes** (top-2,000 variable genes with marker retention), log1p-normalized counts after library-size normalization to 10,000 (as frozen) and coordinates in micrometres (200 µm array grid). Spot order is the frozen fit-spot order. array_row/array_col are the integer grid row/column from that same preparation (gy/gx); the square grid4 adjacency is the frozen HER2ST geometry.
- **External preparation:** use the frozen EXP011 fit-spot tables and the frozen epithelial_primary panel; the same log1p-normalized selected matrix and coordinates per section. Do not reselect HVGs per method. For external sections the geometry is the six-neighbour Visium hex graph used by the frozen external evaluation.
- The 8 HER2ST annotated sections, 30 external sections (12 OSCC + 12 CRC + 6 breast S2) and 22 patients are the frozen evaluation units. Section and patient identifiers, fit-spot counts, label counts and edge counts come from the frozen TASK016 reference tables; they are inputs, not outcomes.

Any method-specific adaptation is listed here before any outcome is seen. No additional normalisation, gene filter or transformation is allowed except the documented single adaptation below.

## 4. Method configurations (outcome-blind)

Defaults are the installed package defaults unless a value is explicitly fixed below. The reasons for fixed values are documented and refer to the frozen design (K), to matched inputs, or to seed control — never to scores.

### 4.1 BayesSpace 1.18.4

- Input: a SingleCellExperiment with assay logcounts = the matched spots × genes log-normalised matrix transposed to genes × spots; colData includes integer array_row and array_col from the frozen grid coordinates (array_row=gy, array_col=gx) plus frozen spot IDs. No extra filtering.
- set.seed(0) before preprocessing/clustering.
- Preprocess (amended by amendment 007): spatialPreprocess(sce, platform="ST" for HER2ST; "Visium" for external sections, n.PCs=15, n.HVGs=nrow(sce), skip.PCA=TRUE, log.normalize=FALSE, assay.type="logcounts", BSPARAM=ExactParam(), BPPARAM=SerialParam()); then scater::runPCA(sce, subset_row=rownames(sce), ncomponents=15, exprs_values="logcounts", BSPARAM=ExactParam()) on ALL matched genes; set rowData(sce)$is.HVG=TRUE for all matched genes.
  - Explanation: platform="ST" is used for HER2ST because its frozen geometry is the square grid4 lattice (not Visium hex). scran getTopHVGs with n.HVGs=nrow(sce) does not return all genes: on A1 it retained only the 785 genes with positive biological variance, so I use BayesSpace's documented skip.PCA path and run the same scater::runPCA on all 2,005 matched genes. log.normalize=FALSE because the matched matrix is already log-normalised in logcounts.
  - Verify after preprocessing that all matched genes are retained (sum(rowData(sce)$is.HVG)==nrow(sce)==2,005) and ncol(reducedDim(sce,"PCA"))==15; otherwise record failure rather than silently changing the gene set.
- Cluster: spatialCluster(sce, q=K, use.dimred="PCA", d=15, platform=<same>, model="t", precision="equal", init.method="mclust", nrep=50000, burn.in=1000, thin=100). K=4 primary and K=2 sensitivity separately; no choice between them.
- Output: hard labels colData(sce)$spatial.cluster. BayesSpace does not return a retained soft domain assignment from this call; **no soft score is fabricated** for BayesSpace.
- Failure: missing/invalid array_row/array_col, PCA/HVG mismatch, Mclust initialization error, non-positive-definite error or missing output labels → record failed with stage/reason; no fallback tuning.

### 4.2 SpaGCN 1.2.2

- Input: AnnData with X = matched log-normalised spots × genes matrix (dense float32 in memory; 346 × 2,005 for A1), spot IDs as obs_names, gene names as var_names; x=coords[:,0], y=coords[:,1] in the frozen coordinate units (µm). **No histology image** (histology=False).
- Adjacency: calculate_adj_matrix(x=coords[:,0], y=coords[:,1], histology=False) (default Euclidean-distance matrix). Length scale: use the package's coordinate-scale-aware official helper search_l(p=0.5, adj=adj, start=0.01, end=1000, tol=0.01, max_run=100) from SpaGCN.util. The alternative helper find_l() has a hard-coded [0.5, 2.0) grid in the same coordinate units; on A1 (200-µm spacing) it gives P=0 at every tested l and returns None, so it is a unit mismatch, not a failure of the model. The target p=0.5 (average Gaussian neighbour weight) is the official ez_mode default. This selection is outcome-blind; record the recommended l. No l is tuned against outcomes.
- Seeds, set in the child process before model initialization/training: random.seed(0), numpy.random.seed(0), torch.manual_seed(0), torch.cuda.manual_seed_all(0); device is CPU. (PYTHONHASHSEED=0 is set by the launcher.)
- Fit: SpaGCN(); set_l(l); train(adata, adj, num_pcs=50, lr=0.005, max_epochs=2000, weight_decay=0, opt="admin", init_spa=True, init="kmeans", n_clusters=K, tol=1e-3); predict() returns (domain_label, prob).
  - Explanation: init="kmeans", n_clusters=K is a documented SpaGCN initialization option and is used to fix the frozen K; it does not select K from outcomes. Other listed values are the installed defaults. num_pcs=50 is the installed default; A1 has 346 spots and 2,005 genes so 50 PCs are admissible.
  - Secondary native soft domain assignment: q=prob (shape spots × K; uncalibrated DEC responsibilities). Report soft D = 1 − Σ_k q_ik q_jk only for SpaGCN; do not call it calibrated probability.
- Failure: adjacency/find_l failure, PCA/training error, len(unique(domain_label)) inconsistent with K, non-finite prob, or missing output → record failed/invalid_output with stage and reason; no retune.

### 4.3 GraphST 1.1.1

- Input: AnnData with X = matched log-normalised spots × genes matrix (dense), obs_names, var_names; adata.obsm["spatial"]=coords; set adata.var["highly_variable"]=True for exactly the matched genes so GraphST skips its own HVG selection. Then apply only GraphST's documented non-centred scaling step: scanpy.pp.scale(adata, zero_center=False, max_value=10). No re-normalisation, no re-selection of HVGs.
  - Explanation: this is the scaling step in GraphST's own preprocess(); the installed interface explicitly skips preprocessing when highly_variable exists, so applying that single documented step preserves the matched gene set while retaining GraphST's native input scaling.
- Seed: GraphST.GraphST(adata, device="cpu", random_seed=0, epochs=600, deconvolution=False, datatype="10X"); all other parameters at installed defaults; call .train().
  - GraphST's constructor calls its fix_seed(0) (Python, NumPy, Torch, CUDA). For the final partition call the installed GraphST.clustering(adata, n_clusters=K, method="mclust", refinement=False) with defaults (key="emb", n_clusters=K, mclust). The installed clustering() wrapper calls its mclust_R() without exposing a seed; inspection of installed utils.py shows mclust_R fixes the R seed to its default 2020. This default is recorded as the only available reproducible clustering seed; it is not tuned.
- Output: hard domain labels adata.obs["domain"] from the mclust classification; GraphST does not retain soft assignments through the installed wrapper, so **no soft score is fabricated** for GraphST.
- Failure: missing highly_variable/spatial, training error, mclust error, missing/incorrect output labels → record failed/invalid_output, no retry or tuning.

### 4.4 Compute environment (outcome-blind)

- CPU only; no GPU. `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `PYTHONHASHSEED=0`, `KMP_DUPLICATE_LIB_OK=TRUE`; in Python workers also `torch.set_num_threads(1)` before model construction. R preprocessing uses `SerialParam()` as specified above. This fixes the thread environment for reproducibility and runtime measurement; it does not depend on outcomes.
- Host: macOS arm64, 16 logical CPUs, 128 GiB RAM; Python 3.12.7; R 4.5.0. Reported wall time includes interpreter/package import overhead.

### 4.5 Existing frozen comparators (no refit)

- **MarginMRF D (q_aniso, edge):** HER2ST per-section values from results/metrics/EXP008_her2st_metrics.csv with the frozen filter scope=her2st, label_set=primary, level=edge, q_source=q_aniso, edge_score=D_disagreement, aggregation=edge; external patient-mean D values from results/metrics/EXP013_absolute_values_v01.csv (D_auc) for the three specified rows (label_set=primary for OSCC/CRC; label_set=S2 for breast; panel=epithelial_primary).
- **Best frozen gradient baseline:** the higher of the two named frozen gradient comparators (marker score gradient and m_field gradient), selected from the accepted TASK016 result tables before any Stage B outcome. Frozen mapping: HER2ST → aniso_mfield_gradient (EXP007; section-level boundary_auc_primary); OSCC primary → m_field_grad_auc; CRC primary → m_field_grad_auc; breast S2 → marker_grad_auc (EXP013). These are fixed comparators; they are not re-selected after seeing benchmark results. The broader six-baseline TASK007 panel is not part of the primary comparator set.
- All frozen comparator values are treated as fixed inputs (no new fitting/refitting of MarginMRF).

## 5. Primary and secondary estimands

### 5.1 Primary: hard-label edge disagreement ROC-AUC

For each method × section × K:

1. Obtain a hard domain label for every fit spot, using the method's native clustering output and exactly K labels. Labels are arbitrary identifiers; no mapping to pathology categories is used for this primary score.
2. For each frozen evaluation edge (i,j), define s_ij = 1[domain_i != domain_j] (hard-label edge disagreement) and y_ij = 1[primary_label_i != primary_label_j] on the **same** annotation-derived label-change edges used by TASK016.
   - HER2ST: the unordered grid4 edges with both endpoints in the 346-spot A1 evaluation set (same construction as grid4_edges in the frozen EXP008 code; per section; n=638 for A1), primary label only.
   - External: the six-neighbour Visium hex edges with both endpoints labelled under the specified label set, using the frozen build_hex_graph edge construction; label truth is the endpoint label difference. Only the three specified label sets above are used.
3. Primary AUC = sklearn.metrics.roc_auc_score(y_ij, s_ij) (same ROC-AUC implementation as frozen MarginMRF evaluation), with ties handled by that function. Edges involving excluded/unlabelled spots are excluded exactly as in the frozen reference; no edges are added or dropped for benchmark convenience.
4. Section padding may be an empty domain label (all spots same domain) → the method's score is constant on some/all edges. Compute the AUC only if both edge classes are present and the score has both values; otherwise record status=undefined_single_score_class for that section and never impute or replace.

**Smoke-stage rule:** Stage A computes **no** AUC/ARI, no contrast, and does not inspect any label-outcome association. It only records input/output shape, status, runtime, memory, seed repeatability and failure messages for A1.

### 5.2 Secondary outcomes (separate, never substituted for the primary)

- **Soft D (SpaGCN only, when available):** from prob q_ik, D_soft,ij = 1 − Σ_k q_ik q_jk on the same edges and same truth; uncalibrated model responsibilities, not calibrated probabilities. BayesSpace and GraphST have no retained native soft assignment and are not given fabricated ones.
- **Domain-recovery ARI (descriptive):** adjusted_rand_score(primary_binary_label, hard_domain_label) on the labelled evaluation spots for each section (HER2ST: all 346; external: the labelled spots in the specified label set). Reported separately from the boundary estimand. ARI with K=4 versus a binary label is not tumour-segmentation accuracy.

### 5.3 Comparisons and uncertainty

- **HER2ST (n=8 annotated sections):** for each method and K, report per-section AUCs, mean and median across sections, paired differences (benchmark − MarginMRF D, benchmark − best frozen gradient), number of sections with positive difference. Descriptive only: no p values; no CI-based population claim. A paired section difference is defined only where both values exist.
- **External (patient unit):** for each method and K and cohort, compute patient-mean boundary AUC (mean of section AUCs within patient), cohort mean over patients, and paired differences versus MarginMRF D and versus the frozen best gradient baseline.
  - **Paired patient bootstrap:** within cohort, resample patient IDs with replacement 10,000 times (seed 0); in each draw take the mean of the paired patient differences (benchmark minus comparator); report 2.5th–97.5th percentiles. If a benchmark fails for an eligible section or patient, report the failure and use only complete paired data for that comparison; never impute or replace. For CRC (n=6) and breast S2 (n=6), label results **descriptive (n<8)**; all point estimates, patient values and sign counts are retained. No p-value/null-hypothesis claim.
- Report **every method × cohort × K cell** including failures. No pooling across cohorts, no ranking table with a declared winner, no multiplicity-adjusted confirmatory claim, and no "state of the art"/universal superiority language.
- ARI and soft-D secondary tables must not be used to choose a winner or to override the primary estimand.

## 6. Seeds, retries and failure handling

- One prespecified random seed for model fitting: **0** per method and section where supported (BayesSpace set.seed(0), SpaGCN Python/NumPy/Torch seeds 0, GraphST random_seed=0). The installed GraphST mclust wrapper has a fixed internal R seed 2020 and no user-facing seed in clustering(); that limitation is recorded rather than patched. BayesSpace's RNG seed is set before preprocessing/clustering.
- No seed shopping. Do not rerun a failed or undesired result under another seed, K, preprocessing or hyperparameter. A smoke repeat for seed control is permitted only under the identical seed/settings and is reported as a repeatability check, not an outcome.
- A failed section/method/K is missing with a reason and is not imputed, replaced, or silently dropped. No automatic alternate fallback. A native-preprocessing sensitivity would require a separate lead-approved amendment.
- If a method cannot accept matched inputs without undocumented modification, record it infeasible for the primary analysis; no improvisation.
- Record runtime (wall clock), peak RSS (or platform-equivalent), CPU/thread information, seed, software version, input rows, output rows, n distinct domain labels and status for each smoke attempt.
- Any post-smoke change to this protocol is an explicit amendment, dated and approved by the lead; no silent changes.

## 7. Stage B outputs after lead approval (not produced here)

- experiments/EXP016_published_benchmark/RUN_REPORT.md
- Section-level and patient-level metrics CSVs with method, version, K, seed, runtime, status and failure reason.
- Source-data CSV for a new Fig. 4 panel or Supplementary Fig. 4; lead decides placement after results.
- claim_evidence_ledger_addendum_v01.csv with new BASE claim IDs; do not edit the TASK016 ledger.
- Tests, manifest append, hash verification.

## 8. Projected Stage B workload (to be filled from Stage A measurements)

Stage B requires running all methods on all 38 eligible primary-analysis sections (8 HER2ST + 12 OSCC + 12 CRC + 6 breast S2) at K=4 and K=2: **3 methods × 38 sections × 2 K = 228 section-method fits**, plus metrics/bootstrap. Stage A will report measured single-section runtimes and a transparent projection (measured A1 runtime × 228, with overhead caveats) in STAGE_A_SMOKE_REPORT_v01.md. No Stage B outcome is run here.

## 9. Frozen provenance

- Task: docs/tasks/TASK018_published_method_benchmark.md (2026-12-21).
- Accepted evidence basis: TASK016 claim ledger/architecture/figure plan and TASK017 audit/draft; TASK016 deliverables are not edited.
- Frozen inputs: HER2ST prepared via configs/EXP006_config_v01.json and scripts/17_run_her2st_pilot.py; external via the frozen EXP011 preparation; comparator tables named above.
- This protocol is frozen before Stage A smoke execution. The Stage A smoke report will record what was actually executed; no benchmark outcome is computed at Stage A.


## 10. Stage A pre-outcome amendment 001 (2026-12-22)

The first SpaGCN smoke launch exited before model initialization with macOS OMP Error #15: two OpenMP runtimes (libomp) were loaded in the NumPy/SciPy/Numba/Torch stack. The initial failure record is retained in smoke_logs/SpaGCN_K4_attempt1_omp_failure.json and matching logs. To make the installed stack runnable, the documented macOS workaround KMP_DUPLICATE_LIB_OK=TRUE is added to the Python-worker environment for all Python smoke runs, in addition to the fixed single-thread variables in section 4.4. This is an infrastructure/environment correction only: no method parameter, input, K, seed, endpoint or comparator changed. Any subsequent smoke results are recorded as the same pre-specified attempt under this amended environment. The original protocol hash before this amendment was dcc6b90f7bf95479923cc27f53608fb4040305efc0ae2c4df7dc79b8672fdb91; the amended hash is recorded in each new attempt JSON.


## 11. Stage A pre-outcome amendment 002 (2026-12-22)

After the libomp environment correction (amendment 001), the SpaGCN smoke attempt exited before producing labels. Inspection showed that the installed SpaGCN helper find_l(p=0.5, adj=adj, start=0.5, end=2.0) returns None on A1: the distance matrix is in micrometres (nearest spacing ~200), while find_l searches only l=0.5–2.0, so calculate_p is ~0 throughout. The official same-package search_l helper is designed for raw coordinate units (defaults start=0.01, end=1000); on A1 it returned l=97.6652734375 for p=0.5. The protocol is amended to use search_l(p=0.5, adj=adj, start=0.01, end=1000, tol=0.01, max_run=100) and to record its returned l. This is an outcome-blind unit/implementation correction: no model hyperparameter except the unit-appropriate length-scale search was changed; p=0.5, PCA=50, lr=0.005, max_epochs=2000, init=kmeans, seed=0, and K are unchanged. The failed attempt records are preserved as smoke_logs/SpaGCN_K4_attempt2_findl_or_exit_failure.*; output buffering likely hid the raised None-l error on abnormal exit. Python workers are switched to unbuffered (PYTHONUNBUFFERED=1), faulthandler is enabled and stage prints are flushed. The amended protocol hash is recorded in subsequent attempt JSON.


## 12. Stage A pre-outcome amendment 003 (2026-12-22)

A second infrastructure-only issue was isolated before model training: calling torch.set_num_threads(1) before SpaGCN's numba-compiled pairwise Euclidean adjacency computation reproducibly segfaulted (exit -11); the same adjacency completed when torch thread initialisation was deferred. The worker now imports torch but calls torch.set_num_threads(1) only after the adjacency/search_l step and before model construction (GraphST sets it before its model construction). Seeds, inputs, K, model hyperparameters and endpoints are unchanged. The failed attempt is preserved as smoke_logs/SpaGCN_K4_attempt3_torch_thread_order_failure.*.


## 13. Stage A pre-outcome amendment 004 (2026-12-22)

Import-order probing showed that importing torch as an explicit top-level statement before importing SpaGCN can reproducibly segfault the subsequent numba adjacency calculation; importing SpaGCN first (with anndata already loaded from the common imports) and importing torch afterwards completed the adjacency. The Python smoke worker now imports anndata and SpaGCN at the top of the SpaGCN branch, defines the adjacency and search_l length scale, then imports torch and sets its single thread before model construction. GraphST imports torch inside its own branch. No scientific setting, seed, K or endpoint is changed; this is an infrastructure import-order correction only. The failed attempt is preserved as smoke_logs/SpaGCN_K4_attempt4_import_order_failure.*.


## 14. Stage A pre-outcome amendment 005 (2026-12-22)

After GraphST training completed and the embedding was returned, GraphST.clustering() failed in its unchanged installed mclust_R helper because rpy2 3.6.8 replaced numpy2ri.activate() with a function that raises DeprecationWarning. To use the installed GraphST/mclust path without installing packages, the Python worker installs a runtime no-op shim for rpy2.robjects.numpy2ri.activate only; rpy2's numpy2rpy conversion was checked and still converts a test numpy matrix correctly to an R matrix. GraphST's clustering algorithm, mclust call, seed (R seed 2020 fixed by mclust_R) and all data are unchanged. This is a library-compatibility shim only. A second implementation correction in the same step: GraphST's train() return value is now assigned (adata = model.train()) because the installed train() returns the AnnData carrying obsm['emb']; this is the documented tutorial usage, not a model change. No scientific setting changed. Earlier failure records are retained: smoke_logs/GraphST_K4_attempt1_train_return_not_assigned.* and GraphST_K4_attempt2_rpy2_deprecation_failure.*.


## 15. Stage A pre-outcome amendment 006 (2026-12-22)

With the rpy2.activate shim, GraphST.clustering reached the R mclust call but mclust 6.1.2 raised `dimnames(x) <- dn : length of dimnames [2] not equal to array extent` because rpy2's numpy2rpy produces an R matrix with no column dimnames and current mclust expects them. The worker wraps rpy2.robjects.numpy2ri.numpy2rpy for the call to add deterministic column names PC1..PC20 to a 2D numeric embedding matrix only; matrix values, sample order, model, K, seed (mclust_R sets R seed 2020) and all graph input are unchanged. A no-op activate shim (amendment 005) remains. This is an installed-library interface compatibility adapter, not a data transformation.


## 16. Stage A pre-outcome amendment 007 (2026-12-22)

BayesSpace spatialPreprocess with n.HVGs=nrow(sce)=2005 retained only 785 genes (scran getTopHVGs returns only genes with positive biological variance) and the pre-specified retention assertion correctly failed. To keep the matched 2,005-gene set, use BayesSpace's documented skip.PCA=TRUE path (it still sets platform/geometry metadata), then call the same scater::runPCA that spatialPreprocess uses with subset_row=rownames(sce) (all 2,005 matched genes), ncomponents=15, exprs_values="logcounts", BSPARAM=ExactParam(); set rowData(sce)$is.HVG=TRUE for all matched genes. No gene selection, value transformation, model, d=15, q=K, MCMC settings, seed or endpoint changes. Failed attempt retained at smoke_logs/BayesSpace_K4_attempt3_nHVG_785_not_all_genes.*.
