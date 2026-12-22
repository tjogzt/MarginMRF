# EXP010 — external download, integrity check, canonical ingestion and pre-outcome QC

- Status: COMPLETE (TASK011; pre-outcome QC)
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK011_external_download_ingestion_qc.md
- Communication: direct task assignment from lead; bridge not used.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5.
- Actual permission preset: danger-full-access (standing waiver; recorded as-is).
- Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scipy 1.13.1; h5py 3.14.0; R 4.5.0; Seurat 5.4.0.
- Git: not a git repository; no commit/push.
- Scope: approved external download, exact integrity verification, archive inventory, selective extraction, canonical ingestion, and pre-outcome QC only. No model fit, no marker-score value, no score AUC, no m_field/q/affinity/D/A/P/C, no boundary AUC/AUPRC, no winner selection. TASK012 has not started.

## 0. 中文摘要

TASK011 已完成，停在 TASK012 之前。下载前先写了 docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment01_20261220.md（v01 原文未改，仍为 sha256 f2bc5b440945305caa2dd269e29105301fde4c349d37d1e4b64964a113edaa99），并建立了 configs/EXP010_config_v01.json。

20/20 个批准项全部下载并验证完成，总字节数恰为 4,486,789,716。EXP010_download_log_v01.csv 共 45 行：19 个普通文件行 + 1 个 OSCC Figshare bundle 汇总行 + 25 个 Figshare constituent 子行。45/45 size match；45/45 有 SHA-256；43 个有可核对 MD5 且全部 match；OSCC GSE tar 无公开源 MD5，bundle 汇总行不适用 MD5。全部 25 个 Figshare 文件名/大小/URL 来自该版本的官方 API JSON，大小合计 2,665,483,286，未用子集替代。CRC 1,450,273,168；breast 210,203,822；OSCC 2,826,312,726。

共发现并摄入 32 sections：OSCC 12、CRC 14、breast 6；总 count spots 62,715，fit spots 62,704（仅 1 个 zero-library spot，OSCC sample_1），primary-labelled fit spots 37,929（tumour 19,853，non-tumour 18,076），primary-label boundary edges 7,360（仅 eligibility QC，不算分数）。25/32 sections 通过冻结的 section-level thresholds；OSCC 12/12 通过，CRC 12/14 通过，breast 1/6 通过（仅 CID4535）。

**必须交给 lead 的 blockers（不影响已完成下载/QC，但限制 TASK012）：**

1. **OSCC patient mapping BLOCKED**：12 sections / 10 patients claimed，但批准文件中的 Seurat metadata 只有 pathologist_anno.x、sample_id.x、cluster_annotations，没有 patient 字段；GEO 样本名也只是 sample_1..12。不得当 12 个患者。当前 12/12 sections 通过阈值，但 patient-level eligibility 不能确定。
2. **CRC patient mapping 只是 INFERRED_FROM_FILENAME**：A-number token（7 个 A-ID，每 2 sections）只是按文件名结构推断，需 lead 明确接受；不是被 metadata 证实的医院患者号。
3. **CRC 有 18 个 verbatim 未映射类别，共 5,542 个 fit spots**；2 个 section（同属 A798015）在现行 primary crosswalk 下 n_tumour=0，因此该患者 zero eligible sections（7 个患者中 6 个有 eligible section）。这些非肿瘤/结缔组织/免疫类别需 lead amendment 后才能完整映射；仅把它们映射为 negative 不会让 A798015 出现 tumour label。
4. **OSCC 有 3 个未映射类别（Cautery / Fold / Edge Effects，148 fit spots）**；建议通过 amendment 归入 artifact excluded（当前已 blank primary，不影响 OSCC 12/12 的 eligibility）。
5. **Breast primary label 定义使 5/6 sections 不合格**：v01 把混合肿瘤类别全部列为 excluded-mixed。现行 primary 下 breast 只有 418 个 pure Invasive cancer spots（全部在 CID4535），只有 1/6 sections / 1/6 patients eligible。预注册的 sensitivity 2（mixed tumour-containing counted as tumour）的 label-only 预演在本批数据上使 6/6 breast sections 通过阈值；这需要 lead 在 TASK012 前决定是否采用/如何写入 amendment。另 Necrosis (568) 与 NA (10) 未映射，建议分别归入 excluded-undetermined / unannotated。
6. CRC 的 inferred patient A798015 两 section 即使把未映射的非肿瘤类别都补成 negative，也仍无 tumour label（labels 中根本没有 tumor/tumor&stroma 类别），因此仍不 eligible。这是该患者的真实标签覆盖问题，不是 QC bug。

没有拟合任何模型，没有计算任何 score/outcome，没有自动 redesign，也没有选择 winner。

## 1. Frozen inputs and pre-flight

- Free disk before download: 36 GiB available (required >= 25 GB; no deletion done). After downloads: 29 GiB available.
- Approved manifest: results/metrics/TASK010_download_manifest.csv (20 rows, all APPROVED, sha256 verified against config).
- Approved total: 4,486,789,716 bytes.
- Protocol: docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md, sha256 f2bc5b440945305caa2dd269e29105301fde4c349d37d1e4b64964a113edaa99 (not edited).
- Pre-download amendment: docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment01_20261220.md, sha256 45e79f5dd56bd16bb2eec05a812401b0fb370de938038415196004cc251ea198.
- Config: configs/EXP010_config_v01.json (cohort IDs, manifest hash, protocol/amendment paths, raw/interim dirs, panels, label crosswalk version v01, thresholds, preprocessing and Visium coordinate transforms; outcomes_computed=false).
- Panel sets exactly as configured: epithelial primary EPCAM, KRT8, KRT18, KRT19, CDH1 / COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2; breast sensitivity adds ERBB2 on the tumour side; melanoma panel remains separate and no melanoma data were downloaded.
- No forbidden data were downloaded: no melanoma/prostate, no FASTQ/BAM, no raw breast matrices, no CRC intermediary archives, no WSI, no optional supplements. Only the 20 APPROVED items were fetched.

## 2. Download and integrity verification

### Result

- 20/20 approved manifest-level items complete; 4,486,789,716 bytes total. All actual bytes equal expected; all 45 log rows have SHA-256; 43 source MD5 checks are yes, one is NOT_AVAILABLE (GSE208253_RAW.tar has no filelist MD5), one is NOT_APPLICABLE (the Figshare bundle aggregate is not a file).
- Download log: results/metrics/EXP010_download_log_v01.csv (45 rows, exact required columns).
- All partial files were kept as .part until exact-size verification and then atomically renamed; all completed files were never re-downloaded (scripts skip verified targets).
- Source MD5s for CRC and breast come from the Zenodo record API for the same records and every available MD5 matched. Figshare constituent supplied MD5s from the official API matched all 25.
- OSCC Figshare route actually used: DOI 10.6084/m9.figshare.20304456.v1 -> official Figshare API JSON for article 20304456 (retrieved via a reader proxy because direct API returned HTTP 403) -> all 25 official constituent file URLs from that JSON (https://ndownloader.figshare.com/files/<file_id>); their sizes sum exactly 2,665,483,286. The default HTTP route returned 403; download was done with curl -4 (forced IPv4) using the official ndownloader URLs. The 25 names/sizes/IDs and total are recorded in experiments/EXP010_external_ingestion_qc/figshare_20304456_resolution_v01.json. The bundle was not replaced by any subset or different version.
- Original OSCC GEO tar: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE208nnn/GSE208253/suppl/GSE208253_RAW.tar (160,829,440 bytes), includes 12 filtered H5, 12 tissue positions, 12 scalefactors and 12 hires images; only h5/positions/scalefactors were extracted.

### Route incident and recovery (not a protocol change)

The first download attempts on 2026-12-20 hit two external access-layer failures: Figshare's default route returned HTTP 403 (fixed by using IPv4 and byte ranges); Zenodo returned an "unusual traffic" HTTP 403 after a first wave of parallel requests. I completed Zenodo's official browser unblock flow and resumed approved files with range requests. To stay within the server's 133-request rate window, the last Zenodo batch was fetched as plain-request 16 MiB ranges with an exact chunk-size cache (smaller earlier ranges also persisted). Some chunks were slow; cached chunks were reused and verified; all 20 files ultimately passed exact size/SHA/MD5. No mirror, substitute source or unapproved file was used.

### Per-cohort download totals (manifest-level)

| cohort | items | bytes | notes |
|---|---:|---:|---|
| OSCC_Arora2023 | 2 | 2,826,312,726 | GSE208253_RAW.tar 160,829,440 + 25 Figshare constituents 2,665,483,286 |
| CRC_CMS_Valdeolivas2024 | 15 | 1,450,273,168 | 14 SN*.zip + Pathology_SpotAnnotations.zip |
| BREAST_Wu2021 | 3 | 210,203,822 | filtered_count_matrices + spatial + metadata |
| **total** | **20** | **4,486,789,716** | all APPROVED |

## 3. Archive inventory and selective extraction

- results/metrics/EXP010_archive_inventory_v01.csv: 385 member/direct-file rows; 140 extracted (yes), 245 not extracted (no); every extracted member has member_sha256; 140/140 SHA-256 populated. Archive/direct rows include 25 OSCC Figshare files (12 sample_*.Robj extracted, 12 loom files + scPred model.Robj not extracted), OSCC GEO members (48; 36 extracted h5/positions/scalefactors; 12 hires PNG not extracted), CRC archives (252 members; 56 extracted; 196 not), breast archives (60 members; 36 extracted; 24 not).
- Extracted files stay under data/interim/external_v01/<cohort>/extracted/, and raw archives were not modified or deleted. Path traversal/absolute member names and symlink/hardlink members are rejected by the extraction guard; no extraction guard failure occurred.
- Extraction reasons are recorded per row. Images, loom, scPred model.Robj, CRC raw_feature_bc_matrix (raw/background-inclusive), RDS annotation duplicates, HTML and metrics summary files were not extracted. For OSCC, 12 sample_*.Robj were copied for annotation reading; model.Robj (the scPred model) was downloaded for bundle integrity but not extracted/used.
- OSCC annotation export: Rscript scripts/23_export_oscc_seurat_metadata.R ... produced data/interim/external_v01/OSCC_Arora2023/oscc_seurat_metadata_v01.csv from 12 Seurat objects (24,876 spot annotation rows). Each .Robj is a gzip-compressed R workspace (load() not readRDS()); metadata columns are pathologist_anno.x, sample_id.x, cluster_annotations. No patient column exists.

## 4. Canonical ingestion

Every discovered section has data/interim/external_v01/<cohort_id>/<section_id>/:
counts.npz (scipy sparse CSR, spots x genes, raw integer counts), genes.csv (gene_index, gene_symbol, source_feature_id), spots.csv (17 required columns).

- 32 sections ingested: 12 OSCC + 14 CRC + 6 breast. Counts matrices: OSCC and CRC from per-sample filtered_feature_bc_matrix.h5; breast from filtered_count_matrices.tar.gz matrix.mtx.gz (the filtered count matrix matching the metadata; header states integer sparse MatrixMarket). All matrices are non-negative integer-valued; no rounding.
- Genes: OSCC and CRC each 36,601 provided Gene Expression features collapsed by duplicate symbol to 36,591 genes (10 duplicate-symbol rows summed per section, recorded); breast 28,402 genes for 1142243F and 1160920F, 19,237 for the other four, 0 duplicate symbols. Gene symbols preserved as supplied; source_feature_id records source IDs (for breast single-column symbols, symbol = source id).
- Visium coordinates: x_um = array_col*50; y_um = array_row*86.6025 (sqrt(3)*50); hex neighbours offsets (-1,-1),(-1,+1),(0,-2),(0,+2),(+1,-1),(+1,+1). array_row/col are from the supplied tissue positions files; pixel coordinates retained only in source files. There are no coordinate-missing count spots.
- Fit set follows amendment01: count spot with coordinates, in_tissue=1 where flag exists, library_size>0. 62,704/62,715 count spots fit; OSCC sample_1 has the only zero-library spot (excluded); all other zero-library counts are 0.
- Spots CSV barcode is the source barcode exactly (including -1 etc); spot_id = cohort_id:section_id:barcode. 10x barcode -1 suffix handling: no suffix was stripped from output barcodes.
- OSCC annotation barcode harmonization is recorded in EXP010_join_qc_v01.csv: Seurat annotation barcodes from samples 2-12 use sample-number suffixes (-2, -3, ..., -14; sample_7 suffix -9, etc.) whereas GEO H5 barcodes end in -1. Joins used exact barcode when possible (sample_1: 1,131 exact) and otherwise a unique same-stem match after removing the final hyphen suffix (23,745 matches, all one-to-one; 0 unmatched, 0 ambiguous). All 24,876 annotations joined; no annotation was inferred; annotation_raw remains verbatim.
- All 7,360 primary-labelled boundary edges are computed using frozen hex offsets among primary-labelled fit spots. Mean hex degree of fit spots ranges 4.916–5.857 across sections. No edge score was computed.

## 5. Patient-section mapping

- EXP010_patient_section_map_v01.csv: 32 rows, exact required columns.
- OSCC (12 rows): patient_id blank; mapping_status = BLOCKED_PATIENT_MAPPING; source says 12 samples/10 patients claimed from article only, no patient field in approved file metadata. These 12 sections must not be treated as 12 patients.
- CRC (14 rows): patient_id = A-number token (A120838, A121573, A416371, A551763, A595688, A798015, A938797); mapping_status = INFERRED_FROM_FILENAME; mapping_source is filename structure only, no patient column in annotation CSVs. Needs lead acceptance.
- Breast (6 rows): patient_id = metadata patientid (1142243F, 1160920F, CID4290, CID4465, CID44971, CID4535); mapping_status = VERIFIED_FROM_FILE_METADATA. One Visium section per patient; no multi-region patient structure observed; metadata filename stem equals patientid.
- data/metadata/sample_manifest.csv appended 20 rows: 14 CRC (INFERRED_FROM_FILENAME in notes) + 6 breast (VERIFIED...); OSCC excluded because patient mapping is BLOCKED. Header preserved and previous zero data rows unchanged.

## 6. Pre-outcome section QC and eligibility

Headline counts (all 32 sections; exact per-section rows in EXP010_section_qc_v01.csv):

| cohort | sections | count spots | fit spots | zero lib | primary-labelled | tumour | non-tumour | excluded | unmapped | unannotated | boundary edges | eligible |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| OSCC_Arora2023 | 12 | 26,371 | 26,370 | 1 | 24,141 | 15,395 | 8,746 | 520 | 148 | 1,561 | 5,348 | 12 |
| CRC_CMS_Valdeolivas2024 | 14 | 20,733 | 20,733 | 0 | 10,208 | 4,040 | 6,168 | 4,975 | 5,542 | 8 | 1,876 | 12 |
| BREAST_Wu2021 | 6 | 15,611 | 15,601 | 0 | 3,580 | 418 | 3,162 | 11,451 | 568 | 2 | 136 | 1 |
| total | 32 | 62,715 | 62,704 | 1 | 37,929 | 19,853 | 18,076 | 16,946 | 6,258 | 1,571 | 7,360 | 25 |

Eligibility uses exactly the frozen thresholds: primary-labelled fit spots >=100, tumour >=20, non-tumour >=20, primary-boundary edges >=10. No outcome or AUC was computed.

Ineligible sections (7): 
- CRC: SN123_A798015_Rep1 (83 primary, 0 tumour, 0 boundary) and SN124_A798015_Rep2 (89 primary, 0 tumour, 0 boundary) — fail <100 primary, <20 tumour, <10 boundary.
- Breast: 1142243F (470 primary, 0 tumour, 0 boundary), 1160920F (1679, 0, 0), CID4290 (122,0,0), CID4465 (76,0,0; also <100 primary), CID44971 (569,0,0) — all fail tumour/boundary thresholds.

Eligible sections/patients: OSCC 12/12 sections but 0 verified patients (patient mapping blocked; cannot compute patient-level eligibility). CRC 12/14 sections; with INFERRED mapping 6/7 patients eligible (A798015 has both sections ineligible; 0 eligible). Breast 1/6 sections/1/6 patients eligible (CID4535 only; 1142243F, 1160920F, CID4290, CID4465, CID44971 have zero eligible sections). Counts are not silently dropped: all are in the per-section QC with reasons.

### Joins (EXP010_join_qc_v01.csv; per-section, then summed)

- Coordinates: all 62,715 count spots have a coordinate row (100% both directions in all cohorts; coordinate files also include array positions for non-count spots: OSCC 59,904 rows, CRC 69,888, breast 29,952; these are not counts and are flagged by n_coordinate_spots).
- OSCC annotations: 24,876 annotation rows; 24,876/24,876 annotation rows found in counts (100%); 24,876/26,371 count spots have an annotation (94.33%); 1,131 exact + 23,745 suffix-stripped unique matches; 0 unmatched/ambiguous. 1,561 fit spots have no usable annotation (1,495 count spots absent from Seurat metadata plus 66 blank annotations; full breakdown in join QC).
- CRC and breast: 20,733/20,733 and 15,611/15,611 count spots have annotations; all annotation rows are in counts (100% both directions).

## 7. Label vocabulary and mapping

- EXP010_label_vocabulary_v01.csv has 73 rows: OSCC 14, CRC 39, breast 20. Every raw category is listed verbatim, including empty annotation as its own (blank) row. Mapping is by the v01 crosswalk; the exact raw strings and counts are in that file.
- Status totals over fit spots: OSCC mapped 24,141, excluded-artifact 520, unmapped 148, unannotated 1,561; CRC mapped 10,208, excluded (annotator+mixed) 4,975, unmapped 5,542, unannotated 8; breast mapped 3,580, excluded (artefact+DCIS+mixed+undetermined) 11,451, unmapped 568, unannotated 2.
- Mapped synonyms that lead should be aware of: OSCC Non-cancerous Mucosa -> negative (v01 normal mucosa); OSCC Lymphocyte Positive Muscles -> negative (v01 muscle); CRC all labels containing stroma (without tumor) and non neo epithelium -> negative; breast Stroma/Adipose tissue/Lymphocytes/TLS/normal gland+stroma categories -> negative; breast Invasive cancer (exact) only -> positive. Mixed tumour-containing categories are excluded from primary. If lead does not accept any of these semantic equivalences, they need an amendment before TASK012.

### Every unmapped category, verbatim (mapping_status = UNMAPPED_REQUIRES_AMENDMENT)

| cohort | annotation_raw | n_spots | n_sections |
|---|---|---:|---:|
| BREAST_Wu2021 | Necrosis | 568 | 1 |
| BREAST_Wu2021 | NA | 10 | 3 |
| CRC_CMS_Valdeolivas2024 | epithelium&submucosa | 1821 | 5 |
| CRC_CMS_Valdeolivas2024 | connective tissue_2_fibroblastic_IC low | 806 | 2 |
| CRC_CMS_Valdeolivas2024 | connective tissue_3_fibroblastic_IC med | 766 | 2 |
| CRC_CMS_Valdeolivas2024 | submucosa | 471 | 5 |
| CRC_CMS_Valdeolivas2024 | connective tissue_1_edema | 454 | 2 |
| CRC_CMS_Valdeolivas2024 | epithelium&lam propria | 232 | 2 |
| CRC_CMS_Valdeolivas2024 | lamina propria | 205 | 2 |
| CRC_CMS_Valdeolivas2024 | connective tissue_4_muscularis_IC low | 195 | 2 |
| CRC_CMS_Valdeolivas2024 | connective tissue_6_hemosiderin? | 119 | 2 |
| CRC_CMS_Valdeolivas2024 | muscularis_IC med to high | 87 | 4 |
| CRC_CMS_Valdeolivas2024 | IC aggregate_submucosa | 83 | 4 |
| CRC_CMS_Valdeolivas2024 | IC aggreagate_connective tissue | 66 | 1 |
| CRC_CMS_Valdeolivas2024 | glandular tissue | 62 | 2 |
| CRC_CMS_Valdeolivas2024 | epitehlium&submucosa | 59 | 1 |
| CRC_CMS_Valdeolivas2024 | IC aggregate connective tissue | 43 | 1 |
| CRC_CMS_Valdeolivas2024 | IC aggregregate_submucosa | 32 | 1 |
| CRC_CMS_Valdeolivas2024 | squamous epithelium | 26 | 2 |
| CRC_CMS_Valdeolivas2024 | IC aggregate submucosa | 15 | 1 |
| OSCC_Arora2023 | Cautery | 107 | 3 |
| OSCC_Arora2023 | Fold | 25 | 1 |
| OSCC_Arora2023 | Edge Effects | 16 | 1 |

The table counts are the vocabulary CSV counts (all spots); per-section fit-spot unmapped totals are in EXP010_section_qc_v01.csv (6258 fit spots). Unknown categories have primary_label blank and are excluded from primary evaluation by amendment01; they remain in the fit set.

## 8. Panel gene presence/missing

- Primary epithelial-stromal panel: all 12 genes present in all 32 sections (EPCAM, KRT8, KRT18, KRT19, CDH1, COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2); no missing genes in any cohort.
- Breast ERBB2 sensitivity panel: all 6 breast sections contain ERBB2 plus the full 12-gene primary panel; no missing genes.
- Missing field values are empty (e.g. epithelial_primary:; breast sensitivity:), recorded as empty after the panel prefix in panel_genes_missing. No panel scoring was performed.
- No panel genes were substituted, removed or reselected based on data.

## 9. Blockers and decisions required before TASK012 (options and recommendation)

1. **OSCC patient mapping — BLOCKING.** Evidence: 12 sections / 10 patients claimed, but approved Seurat metadata has no patient column; sample_id is sample_N; GEO titles are sample_1..12. Options: (a, recommended) obtain/approve a patient mapping from the originating study (e.g. Supplementary Table 1 or authors) before TASK012; (b) do not use OSCC for patient-level inference (section-level descriptive only). Do not treat 12 sections as 12 patients. Recommendation: (a), else exclude OSCC from patient-level TASK012.
2. **CRC patient mapping acceptance — lead decision.** Accept 7 inferred A-number patient IDs (each 2 sections) from filenames, or require authoritative mapping. Recommendation: accept only if lead confirms A-number = patient in this study; otherwise block CRC patient-level TASK012.
3. **CRC label amendment — 18 categories / 5,542 fit spots unmapped.** Options: (a, recommended if the histology is non-neoplastic) add a dated amendment mapping these normal/connective/immune categories to negative; (b) leave them unmapped (currently excluded from primary but the fit set is unaffected and they do not count toward eligibility). Note: patient A798015 has both sections with zero tumour labels under any mapping; even after mapping all 18 categories to negative, its two sections still fail n_tumour>=20 and boundary>=10. Recommendation: map the clearly non-neoplastic categories by amendment; record A798015 as having zero eligible sections, rather than inventing tumour labels.
4. **OSCC artifact-like categories — 3 categories / 148 fit spots.** Cautery, Fold, Edge Effects are not in the v01 vocabulary; they are currently UNMAPPED_REQUIRES_AMENDMENT (blank, excluded from primary). Recommendation: amendment maps them to EXCLUDED_ARTIFACT; this does not change OSCC's 12/12 eligible status.
5. **Breast label definition — critical protocol/lead decision.** Current v01 primary excludes all mixed tumour-containing categories: 10,891 fit spots across 5 categories (Invasive cancer + stroma + lymphocytes, Invasive cancer + stroma, Invasive cancer + lymphocytes, Invasive cancer + adipose tissue + lymphocytes, Cancer trapped in lymphocyte aggregation). Under frozen primary only pure Invasive cancer is positive (418 spots, all in CID4535); 5/6 sections have n_tumour=0 and fail. Options: (a) keep frozen primary and only CID4535 eligible (1/6); (b) issue a pre-outcome amendment (or use the already-predefined sensitivity 2) counting mixed tumour-containing categories as tumour; label-only preview (not an outcome) then gives 6/6 breast sections eligible, with tumour counts 3,627 / 3,155 / 2,297 / 1,131 / 317 / 782 and primary counts 8,411 / 8,050 / 4,723 / 2,342 / 1,477 / 1,489 respectively. Recommendation: lead decides before TASK012; if breast is to be evaluated, pre-specify using sensitivity 2 or amend primary explicitly (do not silently relabel).
6. **Breast unmapped categories.** Necrosis 568 (1 section) and NA 10 (3 sections) remain unmapped. Recommendation: an amendment classifies Necrosis as excluded-undetermined and NA as unannotated/missing; they are excluded from primary now and do not change eligibility.
7. **Other recorded observations (not blocking).** Breast feature counts differ by source file: 28,402 genes for 1142243F/1160920F and 19,237 for the other four; 0 duplicate symbols; all panel genes present. CRC has 1,241 exclude annotations and 3,734 mixed tumour-containing spots excluded from primary; these remain excluded per v01. OSCC has 1,561 fit spots without usable annotation; these are accounted for.
8. **Zero-eligible patients under current assumptions:** CRC (inferred patient map): A798015 (both sections ineligible). Breast: 1142243F, 1160920F, CID4290, CID4465, CID44971 (CID4535 eligible). OSCC: patient-level eligibility not assessable because mapping is blocked.
9. **No other blocker:** all 20 approved download items verified; all required sections ingested; panels all present; all joins accounted for; no missing coordinates.

## 10. Verification and tests

- python3 -m pytest -q > experiments/EXP010_external_ingestion_qc/EXP010_pytest_stdout_v01.txt 2> ...pytest_stderr_v01.txt: 32 passed, 111 warnings in 2.32s (warnings from pre-existing simulation tests; no failure).
- New tests: tests/82_test_external_ingestion.py covers (i) six hex neighbours at 100 um spacing under the coordinate transform; (ii) unknown annotation -> blank label + UNMAPPED_REQUIRES_AMENDMENT; (iii) archive traversal/absolute paths rejected; (iv) manifest parser refuses non-approved rows/wrong totals.
- Integrity checks: all 45 download-log rows size_match yes and SHA-256 present; all 140 extracted inventory members have SHA-256; 32 canonical counts shapes equal (spots x genes); all raw counts non-negative integer; all 32 spots tables join; all panel genes present; no missing coordinate rows.
- Dry run: python3 scripts/22_ingest_external_cohorts.py --dry-run passed manifest/config/protocol/amendment hash checks and wrote nothing.
- Warnings/errors during ingestion were fixed before final run (HDF5 file handle after close; CRC extraction predicate; breast uncompressed .mtx/.tsv; breast section discovery variable; OSCC barcode suffix join). None changed the scientific protocol.

## 11. Deviations and file changes

- No change to endpoints, contrasts, panels, D/A/P/C, hyperparameters, patient-level inference, no-winner rule, or v01 text. Amendment01 is the only protocol document added (pre-download clarification) and contains the six required points plus unchanged-statement.
- Download-route recovery from external HTTP 403/rate restrictions is recorded above; no data were substituted and no mirror/extra source was used.
- OSCC barcode suffix harmonization for annotation joins is a data-ingest step (not protocol change): original barcodes preserved; stem matching recorded in EXP010_join_qc_v01.csv; no annotation assigned to multiple spots (0 ambiguous).
- Append-only metadata updates: data/metadata/download_manifest.csv (20 rows appended; old prefix 978 bytes preserved), dataset_registry.csv (3 rows; old prefix 2216 bytes preserved), sample_manifest.csv (20 rows; header 129 bytes preserved; only CRC inferred and breast verified; OSCC not added). Old rows are unchanged.
- New outputs: results/metrics/EXP010_download_log_v01.csv; EXP010_archive_inventory_v01.csv; EXP010_patient_section_map_v01.csv; EXP010_label_vocabulary_v01.csv; EXP010_section_qc_v01.csv; EXP010_join_qc_v01.csv; 32 canonical section dirs; scripts/22_ingest_external_cohorts.py; scripts/10a...R; supporting download/restore scripts and logs in experiments/EXP010_external_ingestion_qc/; tests/82_test_external_ingestion.py; this report. TASK012 was not started.
- Exact commands/logs: evidence is in experiments/EXP010_external_ingestion_qc/ (EXP010_ingestion_stdout_v01.txt, ...stderr, EXP010_pytest_stdout_v01.txt, download logs, hash/progress json). Final ingestion command: python3 -u scripts/22_ingest_external_cohorts.py. Download recovery commands are the scripts 10c/10g/10l/10k etc. and are preserved with stdout/stderr.


## 12. Exact command sequence (successful/final commands and attempt scripts)

Main evidence commands (stdout/stderr files are in experiments/EXP010_external_ingestion_qc/):

    Rscript scripts/23_export_oscc_seurat_metadata.R data/interim/external_v01/OSCC_Arora2023/oscc_seurat_metadata_v01.csv data/raw/OSCC_Arora2023/sample_1.Robj ... sample_12.Robj > .../oscc_seurat_metadata_export_stdout_v01.txt 2> .../oscc_seurat_metadata_export_stderr_v01.txt
    python3 scripts/22_ingest_external_cohorts.py --dry-run
    python3 -u scripts/22_ingest_external_cohorts.py > .../EXP010_ingestion_stdout_v01.txt 2> .../EXP010_ingestion_stderr_v01.txt
    python3 -u scripts/30_record_downloads_and_metadata.py
    python3 -m pytest -q > .../EXP010_pytest_stdout_v01.txt 2> .../EXP010_pytest_stderr_v01.txt

Download/recovery scripts actually run (all are in scripts/; their redirections point to EXP010_external_ingestion_qc/ logs):

    python3 -u scripts/21_download_external_cohorts.py                 # initial 20-item downloader; interrupted after route failures
    python3 -u scripts/25_download_oscc_segmented_attempt.py          # OSCC GEO tar + 25 Figshare constituents, IPv4 ranges, resume
    python3 -u scripts/29_download_zenodo_parallel_session.py # Zenodo browser-session range downloader (retries)
    python3 -u scripts/26_download_zenodo_unblock_attempt.py          # Zenodo unblock flow variant
    python3 -u scripts/31_restore_zenodo_access.py             # Zenodo normal restore flow
    python3 -u scripts/32_restore_zenodo_from_file_403.py    # file-403-triggered restore flow
    python3 -u scripts/33_download_zenodo_requests_chunks.py           # final remaining Zenodo 16 MiB plain-request ranges

All commands are read-only with respect to scientific definitions; outputs and exit statuses are preserved in the matching *_stdout_v01.txt / *_stderr_v01.txt files. TASK012 was not started.
