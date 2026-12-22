# EXP015 / TASK015 B — confirmation-cohort metadata hunt (query-only, no data downloads)

- Date: 2026-12-21 (Asia/Shanghai). Only metadata pages, APIs and one small metadata.csv were read; no expression/coordinate/image data were downloaded.
- Goal: find one untouched cohort with spot-level pathologist labels usable as the frozen-proxy verification field.

## Candidate screen (detail also in results/metrics/EXP015_confirmation_cohort_metadata_hunt_v01.csv)

| cohort | cancer | n patients | spot-level pathology annotation | vocabulary | access path | status |
|---|---|---|---|---|---|---|
| OVARIAN_GSE284100 | high-grade epithelial ovarian cancer (Visium subset) | 4 Visium samples (OMRD_1B, OMRD_3A, OMRD_4B, OMRD_6B); likely 4 patients, patient mapping to confirm | yes: article Methods says spot-level pathology annotations by an experienced pathologist; labels not enumerated in GEO metadata | not enumerated in GEO; paper text refers to pathology annotation of tumour/non-tumour regions | GEO GSE284100; article DOI 10.1158/1078-0432.CCR-25-0512, PMC12485385 | PROMISING (strongest pathologist statement) BUT annotation file not publicly identified; 4 patients only |
| LUNG_KIDNEY_TLS_Zenodo14620362 | lung cancer (5: LC1-LC5) and kidney cancer (3: KC1-KC3) with TLS | 5 lung tumours + 3 kidney tumours; patient-level mapping not stated in record | yes: manual spot annotations in H&E by expert researchers K.S. and S.D.; not explicitly named pathologists (Institute of Pathology, UZH) | TLS, Immune, Tumor, Normal, Unassigned | Zenodo 14620362 (single TLS_VISIUM_USZ.zip); includes h5ad with manual annotations, Space Ranger output, tif slides | ACCESSIBLE; best immediate candidate pending confirmation that annotators are pathologists and that LC1-5 are lung adenocarcinoma; untouched |
| HCC_Zenodo19123188 | hepatocellular carcinoma (pre/post immunotherapy) | 13 patient_id values in metadata.csv (48 region rows; 22 Visium samples) | not confirmed: metadata has numeric region_label codes and patient/response metadata; no pathologist label vocabulary reported | numeric region_label codes only in metadata.csv; no tumour/stroma pathology labels | Zenodo 19123188 (Visium-ST.zip, metadata.csv, HE_Release.zip, CODEX-MIF.zip); preprint DOI 10.1101/2025.06.11.656869 | NOT READY: no validated spot-level pathology labels identified |
| PDAC_CancerRes2026_PMC13795910 | pancreatic ductal adenocarcinoma (diverse cohort) | not extracted (article full text retrieval returned HTTP 500 at check time) | not verified | not verified | Cancer Res 2026 DOI 10.1158/0008-5472.CAN-25-2748; PMC13795910 | SCREENED ONLY: annotation not verified |
| PDAC_MolecularCancer2026_14297 | pancreatic ductal adenocarcinoma subtype progression | 14 (search-result snippet) | not confirmed; spot identities may be deconvolution-derived cell types | not verified | Molecular Cancer 2026 DOI 10.1186/s12943-026-02628-3 | SCREENED ONLY; no pathologist label evidence |
| PROSTATE_Berglund2018 | prostate cancer (multifocal; one patient) | 1 (registry verified: twelve spatially separated biopsies from one cancerous prostate) | pathologist annotations referred to in article comparisons; public spot-level file not verified/found | not verified | Science for Life Laboratory/Spatial Research; counts at spatialtranscriptomicsresearch.org; raw EGA EGAS0000100300; DOI 10.1038/s41467-018-04724-5 | REJECT for patient-level confirmation: one patient (pseudo-replication) |

## Reading
- **Best pathologist statement:** Ovarian GSE284100 — Methods explicitly says spot-level pathology annotations were carried out by an experienced pathologist. However, the GEO upload filelist has only barcodes/features/matrix + TIFF (7.1 GB RAW tar); no annotation table is listed. Need author/supplemental request before use. Only 4 Visium samples.
- **Best accessible candidate:** Zenodo 14620362 lung/kidney TLS — h5ad contains manual spot annotations (TLS, Immune, Tumor, Normal, Unassigned). The record says expert researchers at the Institute of Pathology annotated H&E; whether they are formally pathologists is not stated. 5 lung + 3 kidney tumours (patient mapping not stated). Requires verification of annotator credential and lung histology before freezing a protocol.
- **HCC candidate:** Zenodo 19123188 has 22 Visium samples and metadata with patient ID/response/state, but region_label codes are numeric and no pathologist vocabulary was found. Not usable as a pathologist-labelled field as-is.
- **PDAC candidates:** screen only; no verified spot-level pathologist annotation/public file yet.
- **Berglund prostate:** 1 patient / 12 biopsies — rejected for patient-level confirmation by pseudo-replication.
- **No candidate currently satisfies all criteria** (untouched + public spot-level pathologist labels + independent patients). Recommend (i) request GSE284100 annotation from authors, or (ii) verify annotator credential for Zenodo 14620362. Do not download either until lead approves.

## Sources
- GSE284100: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284100 ; DOI 10.1158/1078-0432.CCR-25-0512 ; PMC12485385 ; GEO filelist: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284100/suppl/filelist.txt
- Zenodo 14620362: https://zenodo.org/records/14620362 (DOI 10.5281/zenodo.14620362)
- Zenodo 19123188: https://zenodo.org/records/19123188 (preprint DOI 10.1101/2025.06.11.656869)
- PDAC Cancer Res 2026: DOI 10.1158/0008-5472.CAN-25-2748 ; PMC13795910
- PDAC Molecular Cancer 2026: https://doi.org/10.1186/s12943-026-02628-3
- Berglund 2018: DOI 10.1038/s41467-018-04724-5 ; EGA EGAS0000100300 ; PMC6010471
