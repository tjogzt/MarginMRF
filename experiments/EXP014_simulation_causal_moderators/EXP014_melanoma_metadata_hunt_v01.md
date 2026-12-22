# EXP014 parallel metadata line — melanoma (Thrane 2018) spot-annotation source hunt

- Date: 2026-12-21 (Asia/Shanghai)
- Scope: query-only metadata/reuse audit. **No data matrix, image, or archive payload was downloaded or saved**; only HTML/API metadata and small HTTP Range reads of ZIP central directories were inspected.
- Question: can a spot-level pathologist annotation source be found for the Thrane et al. melanoma cohort, from the original supplement, authors' repository, or a third-party reuse?

## Result

**No spot-level pathologist annotation file was found. Melanoma remains BLOCKED for external evaluation.** All examined official and reused data sources contain count matrices and/or images (and derived algorithmic clusters), not a spot-level pathologist label table.

## Sources checked

| source | what was checked | finding |
|---|---|---|
| Original article, Cancer Res 2018, DOI 10.1158/0008-5472.CAN-18-0747 (PMID 30154148) | PubMed/Europe PMC metadata, Methods via indexed text/snippets; AACR article page was Cloudflare-blocked to direct requests | Methods describe a manual pathology annotation of microscopic regions (melanoma, stroma, lymphoid) used for comparison, shown in Supplementary Fig. S1. No supplementary spot-label table was found in search/metadata. Europe PMC reports not in PMC, no supplementary files listed (hasSuppl=0). |
| Spatial Research published-dataset page (Thrane DOI page) | Page HTML text and link list | Page says only "Count matrices"; single link ST-Melanoma-Datasets_1.zip. No annotation file offered. |
| Spatial Research original zip, ST-Melanoma-Datasets_1.zip (6,206,152 B) | ZIP central-directory metadata via HTTP Range (last 200,000 B only; nothing saved) | 8 entries, all ST_mel1_rep1 ... ST_mel4_rep2 count-matrix TSVs. **No annotation/label/region CSV.** |
| Zenodo record 8215682, Thrane_et_al_2018_CAN_RES.zip (942,045,418 B) | Zenodo API metadata + ZIP central-directory via HTTP Range (last 300,000 B only) | 53 entries; Count_data (8 count TSVs) and Images (HE JPG and aligned-spot JPG for 8 samples), plus macOS metadata. **No annotation, label, region or histology table.** Description explicitly says counts, H&E images and aligned spot images only. |
| spatialGE_Data GitHub, FridleyLab/spatialGE_Data/melanoma_thrane.zip (3,400,344 B LFS) | GitHub API metadata + ZIP central-directory via HTTP Range; no archive payload saved | 22 ZIP entries for four samples only (ST_mel1_rep2, mel2_rep1, mel3_rep1, mel4_rep2): four count TSVs, four mapping TSVs, thrane_clinical.csv, plus macOS files. **No annotation file.** |
| BayesSpace vignette data, edward130603/bayesspace inst/extdata/2018_thrane_melanoma | GitHub README (raw text) | Only algorithmic cluster assignments: ST_mel1_rep2 Giotto HMRF CSV and a pre-built SingleCellExperiment for one sample. README says these are Giotto/stLearn cluster assignments, not pathologist labels. |
| Figshare mel_adata, DOI 10.6084/m9.figshare.20460372.v2 | DataCite metadata description | AnnData for Thrane melanoma: expression, spatial coordinates and **cell types computed by RCTD** in adata.obs. This is algorithmic deconvolution, not a pathologist spot annotation. |
| CytoSPACE legacy-ST example (digitalcytometry/cytospace) | GitHub README | A Thrane melanoma specimen + Tirosh scRNA atlas as deconvolution example; outputs are inferred cell fractions. Not a pathologist annotation source. |
| Reuse literature snippets: NoVaTeST (Bioinformatics 2023), sepal (Bioinformatics 2021), ZORA thesis | Search snippets/abstracts | They refer to the detailed pathologist annotation as being in **Supplementary Figure S1** of the original publication; no separate spot-level annotation file is cited. |

## Bottom line

- The original article's pathology description appears to be region/histology-level and illustrated in Supplementary Fig. S1, not a downloadable per-spot table; this matches the TASK010 registry finding.
- No official/author/third-party spot-level **pathologist** labels were found. Algorithmic clusters/deconvolution (BayesSpace Giotto clusters, RCTD cell types, CytoSPACE fractions) are not acceptable gold-standard labels under the frozen protocol.
- Recommended status: keep melanoma as secondary/BLOCKED; no download, no scoring. If lead wants an algorithmic-label analysis, that requires a new pre-specified protocol and is not a pathologist-annotation confirmation cohort.
- No changes were made to data/raw, data/metadata or the accepted EXP011/EXP013 outputs by this metadata line.

## Key URLs

- AACR article page: https://aacrjournals.org/cancerres/article/78/20/5970/631815/Spatially-Resolved-Transcriptomics-Enables
- Spatial Research dataset page: https://www.spatialresearch.org/resources-published-datasets/doi-10-1158-0008-5472-can-18-0747/
- Original counts zip: https://www.spatialresearch.org/wp-content/uploads/2019/03/ST-Melanoma-Datasets_1.zip
- Zenodo record: https://zenodo.org/records/8215682 ; API: https://zenodo.org/api/records/8215682
- spatialGE_Data: https://github.com/FridleyLab/spatialGE_Data
- BayesSpace vignette README: https://github.com/edward130603/bayesspace/blob/ba8b42211ef1581d31a659766559bd6e42be3acc/inst/extdata/README.md
- Figshare: https://doi.org/10.6084/m9.figshare.20460372.v2
- CytoSPACE: https://github.com/digitalcytometry/cytospace
