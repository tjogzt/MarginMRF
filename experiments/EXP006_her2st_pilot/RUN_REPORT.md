# RUN_REPORT — TASK006 / EXP006 HER2ST real-data pilot

- Date: 2026-12-20 (Asia/Shanghai)
- Task file: docs/tasks/TASK006_exp006_her2st_pilot.md
- Status: COMPLETE — the initial decryption blocker was resolved; no unresolved blocker.
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4
- Permission preset actual: danger-full-access; approval prompts disabled; standing user waiver applies
- Platform: macOS (arm64), Python 3.12.7
- Git: workspace is not a git repository (git status: not a repository); no commit or push attempted
- Workspace: /Users/taozhu/my researches/MarginMRF (all paths below relative to it)

## 0. 中文摘要

TASK006 已完成：36 个 HER2ST sections × 2 models = 72 fits 全部成功。8 个 pathologist-annotated sections 的 primary-label boundary AUC 为 anisotropic mean 0.6084、isotropic mean 0.5994；paired anisotropic−isotropic mean difference +0.0089，median difference −0.0079，fraction positive 0.375（3/8：A1、F1、H1）。因此**这个 pilot 不能声称存在稳健的 anisotropic 优势**：8 个 section 中 5 个 anisotropic 更低，mean 的正值主要由 H1 与 F1 拉高；n=8，纯描述，没有 p 值，也没有 bootstrap。

Tumor AUC 两模型几乎相同（0.6727 vs 0.6722；mean paired difference +0.0005）。Sensitivity label（invasive + cancer in situ）的 boundary AUC 为 0.6214 vs 0.6093（mean paired difference +0.0121；4/8 positive）。

Anisotropic tau profile 在 36/36 个 sections 均为 finite：median 139.17 um，range 6.47–230.53 um；isotropic 为 median 139.21 um，range 6.36–240.63 um。这些是 200 um array spacing 下的 apparent width，不是经校准的物理 margin width；EXP004 已显示此 spacing 的 tau floor bias 很大。

按预先固定的“anisotropic primary boundary AUC 最低”定义，最差 section 为 H1（anisotropic 0.5030，isotropic 0.4062）：其 invasive cancer 仅 90/613 = 14.7%（8 个 annotated sections 最低），primary boundary_true 仅 52/613 = 8.5%，且存在 97 个 cancer in situ、169 个 connective tissue、83 个 undetermined 等大量非 invasive 热点；boundary_prob 对 boundary_true 几乎没有排序能力（均值 0.106 vs 0.117）。把 in situ 并入 positive 后 sensitivity boundary AUC 升至 0.5973。低 prevalence、稀疏 boundary 与 in situ 丰富的 label 结构是主要解释，但不能仅凭 8 个 section 做因果归因。

**Blockers:** 无未解决 blocker。开头的加密 blocker 已按 lead 澄清解决：Zenodo description 的密码只能解 count matrices/images；meta.zip 与 spot-selections.zip 的第二个密码来自获准访问的 almaan/her2st README Data access（https://raw.githubusercontent.com/almaan/her2st/master/README.md，访问日期 2026-12-20）。所有密码只在内存中使用，没有写入项目文件、报告、命令文本或日志。

---

## 1. Blocker 历史与解决过程（保留）

### 1.1 初次阻塞（已存档）

初版 RUN_REPORT 为 BLOCKED 状态，原文件完整保存在 experiments/EXP006_her2st_pilot/RUN_REPORT_blocked_v01.md（sha256 f1002ee4038e356b91469cd206160cda90575267e187d310df724584c362f0d7）。

初次过程：三个 approved zip 均下载且 md5 匹配；count-matrices.zip 可解（36 个 gzip，全部 gzip -t 通过），但 Zenodo description 提供的唯一密码对 meta.zip / spot-selections.zip 的 PBKDF2-HMAC-SHA1 password-verification 与 HMAC 都不匹配；7z 17.05 报 wrong password，bsdtar 3.7.7 报 Incorrect passphrase，Python zipfile 报 unsupported compression method 99（WinZip AES-256，method 99）。因此当时停止，没有建模、没有生产 AUC/tau 数字。

### 1.2 Lead 的澄清与授权

Lead 确认 HER2ST 有两个公开密码：Zenodo description 的密码用于 count matrices 和 images；meta.zip 与 spot-selections.zip 的密码来自作者仓库 almaan/her2st README 的 Data access 一节。Lead 仅批准访问以下 README 文件（不批准 clone 或其它网络内容）：

https://raw.githubusercontent.com/almaan/her2st/master/README.md

- Access date: 2026-12-20
- 在单个进程内读取 README → 解析 "meta data and spot selection" 对应的密码 → 直接用该密码计算 PBKDF2 password-verification 与 HMAC；两者均为 PASS。
- 密码从未出现在命令文本、stdout、stderr、日志、项目文件或本报告中；本报告只记录来源 URL 与访问日期。
- 验证通过后，先逐一确认下列 8 个文件存在且大小恰为 0 bytes，然后才删除（未删除其它文件）：
  data/raw/HER2ST/A1_labeled_coordinates.tsv, B1_labeled_coordinates.tsv, C1_labeled_coordinates.tsv, D1_labeled_coordinates.tsv, E1_labeled_coordinates.tsv, F1_labeled_coordinates.tsv, G2_labeled_coordinates.tsv, H1_labeled_coordinates.tsv
- 用系统 7z 解密解压到 data/raw/HER2ST/meta/ 与 data/raw/HER2ST/spot-selections/：分别 8 与 36 个文件，全部非零；meta header 为 Row.names,x,y,pixel_x,pixel_y,label；selection header 为 x,y,new_x,new_y,pixel_x,pixel_y,selected。没有重新下载或重复解压 count matrices（已解的 36 个保持原位）。

### 1.3 网络与包

- Zenodo API / record page：用于 record 4751624 的 metadata、description 和三个 approved 文件下载。
- GitHub raw README：仅在 lead 明确批准后读取一次（上面的 URL），用于 meta/spot 密码。
- 没有下载 images.zip、code.zip，没有 clone 仓库，没有其它网络内容。
- 没有安装或升级任何 package。解压使用已有 /opt/homebrew/bin/7z；密码校验使用已有标准库 + cryptography 45.0.3。

---

## 2. 下载 provenance、dataset registry、download manifest

### 2.1 Approved downloads

授权：用户明确批准仅从 Zenodo record 4751624 下载下列三个文件到 data/raw/HER2ST/，不下载 images.zip 或 code.zip。Record DOI 10.5281/zenodo.4751624；licence CC BY 4.0；source paper DOI 10.1038/s41467-021-26271-2。

| file | bytes | md5 | match |
| --- | ---: | --- | --- |
| data/raw/HER2ST/count-matrices.zip | 37242266 | d0dd522b61892435d21ac437af289ae5 | yes |
| data/raw/HER2ST/meta.zip | 62598 | 57d358398d7f8cc1410398aa032ff029 | yes |
| data/raw/HER2ST/spot-selections.zip | 212185 | edd47d57c97d9563ca9f3ccc70767c7b | yes |

- Download date: 2026-12-20. All three md5 match the user-provided values and Zenodo metadata.
- Raw data live only under data/raw/HER2ST/; they are not copied into results/ or zipped for sharing.

### 2.2 dataset_registry update

data/metadata/dataset_registry.csv now has 7 rows (HER2ST + HEST-1k + SIM-EXP001–005); only HER2ST was changed:
- accession: 10.5281/zenodo.4751624
- source_url_or_doi: https://doi.org/10.1038/s41467-021-26271-2
- licence: CC BY 4.0
- download_date: 2026-12-20
- annotation_type: pathologist_on_8_sections
- notes: pilot dataset; Zenodo 4751624 md5s for count-matrices.zip/meta.zip/spot-selections.zip; raw sequencing EGA EGAD00001008031
- n_patients=8 and n_sections=36 unchanged; genome_build remains to_verify (not changed by this task); no other row touched; no SIM-EXP006 row added.

### 2.3 download_manifest update

data/metadata/download_manifest.csv records the three file rows with: file, accession, licence, size_bytes, md5, status (no password, no tokenized URL). Its url_or_doi value is the public record page https://zenodo.org/records/4751624. To carry these fields while preserving the existing schema, four columns were appended (file, licence, size_bytes, md5); the old planned HER2ST placeholder row was replaced by three downloaded_md5_verified rows and the HEST-1k row was untouched. This is a schema/row-shape deviation from the prior two-row manifest and is explicitly recorded here. No file-level checksum had been recorded for HER2ST previously.

---

## 3. Data inspection snapshot

Full pre-modelling note: experiments/EXP006_her2st_pilot/DATA_INSPECTION_v01.md. Audit CSVs: results/metrics/EXP006_her2st_data_audit_v01.csv (36 rows x 26 columns) and results/metrics/EXP006_her2st_label_counts_v01.csv (41 rows).

### 3.1 Inventory and join audit

- 36 count matrices (A1..H3) and 36 selection files; 8 annotation files: A1, B1, C1, D1, E1, F1, G2, H1.
- Count-matrix spots: 176–712 per section (total 13620); genes: 14861–15842 per section.
- Spot-selection rows: 177–712 per section (total 13653); every row has selected=1 (no selected=0).
- Join key: count matrix row id equals str(int(selection.x))+"x"+str(int(selection.y)). Matched selected spots exactly = 13620; selected rows not in count matrix = 33 (0.24%); count rows not in selection = 0. Rule: analysis set = matched selected count spots; selection-only rows are dropped, not imputed.
- Duplicate spot ids = 0; duplicate gene names = 0 across all 36 → no de-duplication.
- Zero-library spots: exactly 1, only in D5 (raw n=306 → n_spots_used=305). Rule fixed before modelling: exclude zero-library spots from normalisation, HVG, model and summaries; no imputation. Total n_spots_used = 13619.
- Count value max 465; per-spot library total 0–47186 (0 is the D5 zero spot); sparsity (zero fraction) 0.7154–0.9428.
- Coordinates: count-index integer array grid x,y; coords_um = [x*200, y*200] using the task-provided 200 um ST array spacing. new_x/new_y match metadata x/y to 3 decimals and are used only to join annotation rows; pixel coords are not used for model distances.

### 3.2 Annotated label / boundary audit (only labeled spots entering evaluation)

Primary = invasive cancer positive, all other labels negative. Sensitivity = invasive cancer + cancer in situ positive, all other labels negative. Boundary_true uses only the labeled spots entering evaluation: a spot is boundary_true iff a supplied 4-neighbour grid neighbour has the opposite label; unlabelled neighbours never contribute.

| section | meta_rows | meta_matched_selection | labeled_matched_count | primary positive | primary boundary_true | sens positive | sens boundary_true |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A1 | 348 | 348 | 346 | 282 | 49 | 303 | 75 |
| B1 | 295 | 295 | 295 | 63 | 31 | 63 | 31 |
| C1 | 177 | 177 | 176 | 127 | 41 | 127 | 41 |
| D1 | 309 | 309 | 306 | 139 | 68 | 139 | 68 |
| E1 | 587 | 587 | 587 | 340 | 195 | 340 | 195 |
| F1 | 692 | 691 | 691 | 577 | 175 | 577 | 175 |
| G2 | 475 | 467 | 467 | 140 | 148 | 160 | 190 |
| H1 | 613 | 613 | 613 | 90 | 52 | 187 | 103 |

- Totals: labeled_matched_count=3481; primary positive=1758; primary boundary_true=759; sensitivity positive=1896; sensitivity boundary_true=878.
- Join losses are explicit: meta rows not matched to count spots: A1 2, C1 1, D1 3, F1 1, G2 8. F1/G2 mismatches are NaN-coordinate rows (1 immune infiltrate; 8 adipose tissue). The 33 selection-only spots are counted per section in n_selected_not_in_count.
- Label categories: invasive cancer, cancer in situ, connective tissue, adipose tissue, breast glands, immune infiltrate, undetermined. Undetermined is negative under both definitions. Per-label and per-section n_meta / n_used_matched_count are in EXP006_her2st_label_counts_v01.csv.
- Pre-registered panel: all 12 genes present in all 36 sections (0 missing): tumor EPCAM, KRT8, KRT18, KRT19, CDH1, ERBB2; stromal COL1A1, COL3A1, DCN, LUM, ACTA2, PDGFRA. No substitution; ERBB2-only sensitivity was NOT run.

---

## 4. Preprocessing, model, evaluation settings

- Config: configs/EXP006_config_v01.json; runner: scripts/17_run_her2st_pilot.py; audit: scripts/16_audit_her2st_annotations.py.
- Per section on the used matched spots: library-size normalise each spot to 10000, log1p; top 2000 genes by variance (ddof=0) of log-normalised values within section (stable argsort), then always add all 12 panel genes. n_genes_used 2001–2007; 12/12 panel genes found per section.
- Marker score: scores.marker_score on the log-normalised selected-gene matrix (per-gene z-score across spots; mean tumor panel minus mean stromal panel).
- MarginMRF hyperparameters same as simulation: n_domains 4, beta0 0.45, kappa 1.5, lambda_couple 0.6, n_iter 40, knn_k 6, seed 0. Models differ only anisotropic vs isotropic. All 36 sections × 2 = 72 fits attempted.
- Tau: estimate_signed_distance on m_field with spacing 200 um (profile), then fit_tau_profile(s_max_um=800). Recorded tau_profile_um, tau_v0_um, n_band, profile_status. Tau_v0 median was 977 um and 70/72 values >800, so v0 is recorded diagnostically only; headline tau uses tau_profile_um.
- Boundary truth is 4-neighbour array-grid adjacency among the labeled evaluation spots only (no unlabelled neighbour; grid available so no knn fallback). This rule was fixed in DATA_INSPECTION before model fitting.
- AUCs: roc_auc_score(y_true, score) directly; boundary_prob vs boundary_true; m_field vs positive label. No sign flipping. All 16 annotated model rows have eval_status_primary=ok and eval_status_sensitivity=ok; no class absent; paired n=8 for all four metrics.
- Paired differences are anisotropic minus isotropic across 8 sections: mean, median, fraction positive. n=8 descriptive only; no p values, no bootstrap.

---

## 5. Annotated evaluation

### 5.1 Primary label — per annotated section

| section | n_eval | primary positive | primary boundary_true | aniso boundary AUC | iso boundary AUC | aniso−iso | aniso tumor AUC | iso tumor AUC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A1 | 346 | 282 (81.5%) | 49 (14.2%) | 0.7127 | 0.6744 | +0.0383 | 0.6186 | 0.6180 |
| B1 | 295 | 63 (21.4%) | 31 (10.5%) | 0.7656 | 0.8233 | -0.0577 | 0.6480 | 0.6492 |
| C1 | 176 | 127 (72.2%) | 41 (23.3%) | 0.6556 | 0.6596 | -0.0040 | 0.7339 | 0.7287 |
| D1 | 306 | 139 (45.4%) | 68 (22.2%) | 0.5782 | 0.6134 | -0.0353 | 0.7458 | 0.7467 |
| E1 | 587 | 340 (57.9%) | 195 (33.2%) | 0.5959 | 0.6088 | -0.0129 | 0.7809 | 0.7800 |
| F1 | 691 | 577 (83.5%) | 175 (25.3%) | 0.5358 | 0.4776 | +0.0582 | 0.6705 | 0.6705 |
| G2 | 467 | 140 (30.0%) | 148 (31.7%) | 0.5202 | 0.5322 | -0.0119 | 0.5362 | 0.5358 |
| H1 | 613 | 90 (14.7%) | 52 (8.5%) | 0.5030 | 0.4062 | +0.0968 | 0.6477 | 0.6483 |

### 5.2 Paired AUC summary (n=8; descriptive only)

| metric | n_paired | mean aniso | mean iso | mean diff | median diff | fraction positive |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| boundary_auc_primary | 8 | 0.6084 | 0.5994 | +0.0089 | -0.0079 | 0.375 |
| tumor_auc_primary | 8 | 0.6727 | 0.6722 | +0.0005 | +0.0002 | 0.500 |
| boundary_auc_sensitivity | 8 | 0.6214 | 0.6093 | +0.0121 | +0.0020 | 0.500 |
| tumor_auc_sensitivity | 8 | 0.7000 | 0.6999 | +0.0002 | -0.0005 | 0.375 |

Primary boundary difference range: −0.0577 (B1) to +0.0968 (H1). Anisotropic was higher on A1, F1, H1 only (3/8); lower on B1, C1, D1, E1, G2. The +0.0089 mean difference is not a robust signal.

### 5.3 Sensitivity label — per annotated section

| section | sensitivity positive | sensitivity boundary_true | aniso boundary AUC | iso boundary AUC | aniso tumor AUC | iso tumor AUC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A1 | 303 | 75 | 0.6688 | 0.5938 | 0.7101 | 0.7117 |
| B1 | 63 | 31 | 0.7656 | 0.8233 | 0.6480 | 0.6492 |
| C1 | 127 | 41 | 0.6556 | 0.6596 | 0.7339 | 0.7287 |
| D1 | 139 | 68 | 0.5782 | 0.6134 | 0.7458 | 0.7467 |
| E1 | 340 | 195 | 0.5959 | 0.6088 | 0.7809 | 0.7800 |
| F1 | 577 | 175 | 0.5358 | 0.4776 | 0.6705 | 0.6705 |
| G2 | 160 | 190 | 0.5740 | 0.5661 | 0.6213 | 0.6207 |
| H1 | 187 | 103 | 0.5973 | 0.5320 | 0.6898 | 0.6913 |

Sensitivity boundary AUC mean: aniso 0.6214 vs iso 0.6093 (mean diff +0.0121, median +0.0020, 4/8 positive). Sensitivity tumor AUC is essentially equal (0.7000 vs 0.6999).

---

## 6. Tau distribution across 36 sections (apparent width; spacing caveat)

Tau is estimated from the signed-distance profile on the 200 um array grid. **It is an apparent width, not a calibrated physical margin width.** EXP004 showed a large floor bias at this spacing and the real-data grid/preprocessing is different from the simulation; do not interpret either the median or the low range as a biological margin estimate.

| model | n_sections | n_finite | median | min | max | q25 | q75 | median tau_v0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| anisotropic | 36 | 36 | 139.17 | 6.47 | 230.53 | 112.00 | 159.14 | 977.00 |
| isotropic | 36 | 36 | 139.21 | 6.36 | 240.63 | 112.44 | 154.51 | 983.61 |

- Headline per lead clarification: anisotropic primary; 36/36 finite, median 139.17 um, range 6.47–230.53 um.
- Anisotropic min: C6 6.47 um; max: C1 230.53 um. Isotropic min: C6 6.36 um; max: C4 240.63 um. C6 is a strong floor-like outlier and should not be read as a calibrated tiny margin without follow-up.
- tau_v0_um is the unprofiled v0 estimate: median 977 um, 70/72 values > s_max 800; it is recorded but not used for the headline tau summary.
- n_band (anisotropic) median 204, range 99–470; all profile_status=ok.
- Per-section tau table (all 36):

| section | annotated | n_spots | aniso tau | iso tau | aniso n_band | iso n_band |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A1 | yes | 346 | 113.69 | 114.12 | 231 | 231 |
| A2 | no | 325 | 118.34 | 114.94 | 201 | 201 |
| A3 | no | 359 | 151.50 | 150.41 | 198 | 199 |
| A4 | no | 343 | 101.07 | 100.39 | 207 | 206 |
| A5 | no | 332 | 143.44 | 145.59 | 165 | 165 |
| A6 | no | 360 | 118.62 | 119.43 | 228 | 228 |
| B1 | yes | 295 | 67.79 | 72.28 | 162 | 161 |
| B2 | no | 270 | 202.76 | 195.84 | 194 | 194 |
| B3 | no | 298 | 118.90 | 119.04 | 187 | 188 |
| B4 | no | 283 | 211.79 | 212.59 | 200 | 201 |
| B5 | no | 289 | 144.53 | 144.90 | 175 | 173 |
| B6 | no | 277 | 138.41 | 136.73 | 199 | 199 |
| C1 | yes | 176 | 230.53 | 236.29 | 100 | 103 |
| C2 | no | 187 | 166.67 | 166.82 | 103 | 104 |
| C3 | no | 180 | 170.15 | 171.77 | 99 | 99 |
| C4 | no | 184 | 219.95 | 240.63 | 124 | 124 |
| C5 | no | 181 | 139.94 | 148.55 | 108 | 109 |
| C6 | no | 178 | 6.47 | 6.36 | 101 | 101 |
| D1 | yes | 306 | 178.17 | 181.59 | 193 | 196 |
| D2 | no | 303 | 142.45 | 145.83 | 144 | 146 |
| D3 | no | 301 | 171.71 | 172.08 | 190 | 190 |
| D4 | no | 302 | 128.45 | 130.29 | 212 | 213 |
| D5 | no | 305 | 152.72 | 138.08 | 211 | 212 |
| D6 | no | 315 | 99.64 | 98.57 | 215 | 216 |
| E1 | yes | 587 | 144.61 | 148.75 | 388 | 389 |
| E2 | no | 572 | 141.73 | 140.25 | 398 | 399 |
| E3 | no | 570 | 120.09 | 115.70 | 380 | 380 |
| F1 | yes | 691 | 97.51 | 99.73 | 470 | 473 |
| F2 | no | 695 | 106.86 | 104.53 | 464 | 469 |
| F3 | no | 712 | 72.71 | 74.60 | 434 | 434 |
| G1 | no | 441 | 214.79 | 218.88 | 285 | 286 |
| G2 | yes | 467 | 156.63 | 148.53 | 300 | 301 |
| G3 | no | 463 | 137.12 | 140.28 | 313 | 311 |
| H1 | yes | 613 | 90.56 | 88.75 | 468 | 468 |
| H2 | no | 603 | 106.93 | 107.42 | 425 | 425 |
| H3 | no | 510 | 134.00 | 138.18 | 348 | 348 |

---

## 7. Worst section and low-AUC failure modes

**Worst by the pre-specified definition (lowest anisotropic primary boundary AUC): H1, AUC 0.5030.**

- n_eval=613; primary positive=90 (14.7%, lowest of the 8; median across the 8 = 51.7%); primary boundary_true=52 (8.5%, lowest; median 22.7%).
- Label mix: invasive 90, cancer in situ 97, connective tissue 169, adipose tissue 112, breast glands 39, immune infiltrate 23, undetermined 83.
- boundary_prob distribution: mean 0.106 for boundary_true vs 0.117 for non-boundary (AUC 0.5030) — essentially no separation. Isotropic boundary AUC 0.4062.
- Sensitivity label (adds cancer in situ: positive 187, boundary_true 103) gives boundary AUC 0.5973. Tumor AUC primary 0.6477.
- Interpretation: a small invasive compartment (14.7%), only 52 primary boundary spots and an in situ-rich/stroma-rich label landscape; the primary invasive-boundary signal is weak. These are context, not a causal claim. Note F1 also has low boundary AUC (0.5358) despite 83.5% positive, so low prevalence is not the only contributor.

Other disappointing / failure-mode sections (printed plainly):
- anisotropic primary boundary AUC < 0.55: H1 0.5030, G2 0.5202, F1 0.5358.
- anisotropic lower than isotropic: B1 (0.7656 vs 0.8233, −0.0577), C1 (0.6556 vs 0.6596), D1 (0.5782 vs 0.6134), E1 (0.5959 vs 0.6088), G2 (0.5202 vs 0.5322).
- isotropic boundary AUC < 0.5: F1 0.4776, H1 0.4062.
- Lowest tau profile: C6 6.47 um anisotropic (6.36 isotropic) — floor-like; treat with caution.
- tau_v0 > 800 in 70/72 fits, so v0 is uninformative near the s_max boundary and is not used for headline tau.
- No numerical fit failure: fit_status=ok 72/72, profile_status=ok 72/72, tau_status=ok 72/72, s_est_status=ok 72/72, eval_status ok 16/16 for both definitions. No class-absent statuses occurred.
- Absolute boundary AUC (mean 0.608) is far below the simulated boundary AUC (~0.94 in EXP003/EXP005); this pilot is not a benchmark claim and the pathologist label/boundary mismatch plus domain shift need follow-up.

---

## 8. Warnings

Final run: no stderr, exit 0, elapsed 20.237 s (script reported). warnings captured: 8820 total, all RuntimeWarning from matmul:
- divide by zero encountered in matmul: 2940
- overflow encountered in matmul: 2940
- invalid value encountered in matmul: 2940

Stored in experiments/EXP006_her2st_pilot/EXP006_warnings_v01.csv. These are the known Apple Accelerate/sklearn matmul RuntimeWarnings already seen in prior simulation runs; all output metrics were finite and all fit/profile statuses ok. Final run stdout/stderr: experiments/EXP006_her2st_pilot/EXP006_run_stdout_v01.txt (1274 bytes), EXP006_run_stderr_v01.txt (0 bytes).

Implementation debugging before the final run (no result output files were written during these failed attempts): the first dry run hit AttributeError (numpy array .to_numpy on in_sel); the next dry run hit an AssertionError because G2/F1 metadata contain NaN-coordinate rows and their rounded-key duplicates are all NaN; then the metric DataFrame column order was reindexed to the documented required columns. The audit also had a meta_matched_selection column that was corrected to count pre-count-filter matches. All fixes were completed and dry run passed before the real run; no scientific code was changed to match numbers.

---

## 9. Outputs and hashes

results/OUTPUT_MANIFEST.csv now has 46 rows (previous 34 + 12 EXP006 rows). The previous 34 rows were compared before/after and are unchanged; all 46 file hashes verify. Previous manifest sha256 was 0a7568260c80b3d4bba87dbecd59d9051b2a24a2e6383856a26efa571747bd3d; after append it is 9176f67cf5d25e5fa3c7feeb5d7bb5cb434d444872aa96d29aa6a98d727dbe45. No EXP001–EXP005 output was overwritten.

| sha256 | file |
| --- | --- |
| e12f26346ee20a2ab8170b3a10f3d7d3ac1f8f52316b1a28153f915609e7ecb8 | results/metrics/EXP006_her2st_pilot_metrics.csv |
| 0aa8a4a01d0dde388a77e49d8f9e69e1562b7200060656bcb137047d7266e3ad | results/metrics/EXP006_her2st_annotated_summary_v01.csv |
| c5a3d6fffd396cbe50347e5d291c03db179c3606c37b54f8deb8260467e43fdc | results/metrics/EXP006_her2st_tau_summary_v01.csv |
| 90080b9d573930cc31d3e00c54e8a5bc4b5e0e959ff9c905abf21a8194600953 | results/metrics/EXP006_her2st_data_audit_v01.csv |
| 29ded502adafb006b182370c881e7bf336ac32bd2848f26acae278c1e6f5ac7d | results/metrics/EXP006_her2st_label_counts_v01.csv |
| cd7deabe907b1df60db1a712d18d186f088cc7bf4d3bbc80e33392b3d845076e | results/figures/main/FigEXP006_her2st_example_v01.pdf |
| 0deca3522091b1ad16049203a8f62a35f8b3169f1918e8139965f78102b2ce33 | results/figures/main/FigEXP006_her2st_example_v01.png |
| 2490c55621ad72cc17ec136b25fc831d2defa7f3309bf32824d9f3ea3aaf8d94 | results/figures/source_data/FigEXP006_her2st_example_v01_source_data.csv |
| ccc2cd6e8a54023515d6f330455740c34399a9f2621dcc79124f7017ef1602b8 | results/figures/main/FigEXP006_her2st_paired_v01.pdf |
| fa70183e69d442ae56a16817d412199e2c46f9bccb70b9c52a459fc5a0ccdffd | results/figures/main/FigEXP006_her2st_paired_v01.png |
| ef56c3ec67727bbe225b24cc0aa4682c921444ca1401231f3d0d7765566f6154 | results/figures/source_data/FigEXP006_her2st_paired_v01_source_data.csv |
| ad48fb63aa0a4578f68eb73694f8e8cf64605783be381723b7902268f9d64899 | experiments/EXP006_her2st_pilot/EXP006_warnings_v01.csv |

Other created/supporting files (not in the output manifest): configs/EXP006_config_v01.json; scripts/16_audit_her2st_annotations.py; scripts/17_run_her2st_pilot.py; src/marginmrf/06_her2st_graph_helpers.py; tests/94_test_her2st_boundary.py; experiments/EXP006_her2st_pilot/DATA_INSPECTION_v01.md; RUN_REPORT_blocked_v01.md; run stdout/stderr and pytest logs. Data metadata changes: data/metadata/dataset_registry.csv and data/metadata/download_manifest.csv. Raw data: data/raw/HER2ST/count-matrices/*.tsv.gz (36), meta/*.tsv (8), spot-selections/*.tsv.gz (36), and the three approved zips.

### Figure notes

- FigEXP006_her2st_example_v01: section chosen by pre-stated rule — among 8 annotated sections with valid anisotropic primary boundary AUC, sort ascending by (boundary_auc_primary, section_id), take 0-based index (n−1)//2 = 4th lowest. This selects D1 (aniso primary boundary AUC 0.5782). Three panels: pathologist label, m_field, boundary_prob, each with a 1000 um scale bar; Categorical labels use an Okabe-Ito-based palette; source data has one row per evaluated spot plus boundary flags and model scores. The example-from-source AUC recomputation matches (D1 boundary 0.578164, tumor 0.745789).
- FigEXP006_her2st_paired_v01: 2x2 per-section paired AUC dot plots (boundary/tumor × primary/sensitivity), anisotropic blue circles vs isotropic orange squares, grey connecting lines; source data supplied. n=8 annotated.

---

## 10. Tests / validation / exact commands

- python3 scripts/16_audit_her2st_annotations.py
- python3 scripts/17_run_her2st_pilot.py --dry-run
- python3 scripts/17_run_her2st_pilot.py > experiments/EXP006_her2st_pilot/EXP006_run_stdout_v01.txt 2> experiments/EXP006_her2st_pilot/EXP006_run_stderr_v01.txt
- python3 -m pytest -q > experiments/EXP006_her2st_pilot/EXP006_pytest_stdout_v01.txt 2> ...stderr...
- python3 -m pytest tests/94_test_her2st_boundary.py -q (2 passed)
- Full suite: 19 passed, 90 warnings in 1.15s. This includes new synthetic-grid boundary tests: centre-positive 3x3 grid yields boundary_true on centre + 4 edge neighbours; only supplied spots contribute to boundary truth.
- Verified: 72 metric rows, expected 36 x 2; no duplicate section×model; all annotated evaluation values recomputed from figure source for D1 match; positive/boundary counts in metrics match the data audit exactly; all 46 OUTPUT_MANIFEST row hashes verify; all EXP001–EXP005 manifest rows unchanged.
- No invocation of scripts/10_run_baseline_simulation_check.py. pytest.ini restricts collection to tests/. No network use outside approval, no package installs, no other deletes, no git command that writes.

### Deviations / decisions on record

1. Two-password resolution followed lead clarification exactly; README access URL and date recorded above; password not written anywhere.
2. download_manifest schema was extended with file, licence, size_bytes, md5 and the old HER2ST placeholder row replaced by three verified file rows; HEST-1k untouched.
3. Added boundary helper module and synthetic-grid tests; added data audit/label count CSVs and warnings summary beyond the required minimum metrics.
4. Analysis set = selected∩count spots (13620), then excludes the single D5 zero-library spot (final n_spots 13619); n_spots in metrics is post-zero-filter. Selection-only loss and meta losses are recorded, not silent.
5. 4-neighbour orthogonal array adjacency was fixed as the boundary rule before modelling; no unlabeled neighbours; no knn fallback (grid available). The task's "grid neighbour" wording was interpreted as 4-neighbour; this is explicit here.
6. tau headline = tau_profile_um anisotropic; tau_v0 recorded but not used because of its >800 boundary issue. tau is apparent width with a 200 um spacing caveat.
7. No ERBB2-only sensitivity, no hyperparameter tuning, no marker substitutions, no example selection by best performance (rule fixed before results), no p values or bootstrap.
8. Blocker-era report is preserved as RUN_REPORT_blocked_v01.md rather than erased.

---

## 11. Limitations, unresolved blockers, next

- No unresolved blocker.
- This is a feasibility and sanity pilot, not a benchmark claim: n=8 annotated sections (one per patient), pathologist label-derived boundary truth, one marker panel, single seed, one spacing (200 um), no calibration. It is descriptive only.
- The primary boundary AUC is modest (mean ~0.61) and the anisotropic advantage is not robust in this small annotated sample. H1 (low invasive fraction, sparse boundary, in-situ-rich) and the other <0.55 sections should be read plainly as weak.
- Next: baselines and calibration planning with the research lead.
