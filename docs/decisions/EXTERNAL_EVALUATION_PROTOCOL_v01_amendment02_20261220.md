# EXTERNAL EVALUATION PROTOCOL v01 — Amendment 02 (pre-outcome label and mapping decisions)

- Date: 2026-12-20 (Asia/Shanghai)
- Status: FROZEN AMENDMENT — issued after TASK011 ingestion/QC (label vocabulary, eligibility counts and mapping status inspected) and before any model fit, marker score, AUC, m_field, q, affinity, D/A/P/C or boundary outcome was computed on external cohorts.
- Basis: EXP010 RUN_REPORT and EXP010_label_vocabulary_v01.csv (73 rows), EXP010_section_qc_v01.csv, EXP010_patient_section_map_v01.csv.
- This amendment resolves every UNMAPPED_REQUIRES_AMENDMENT category and the three mapping/eligibility blockers raised by TASK011. Protocol v01 and amendment01 are not edited.

## 1. CRC patient mapping — VERIFIED, no longer inferred

Valdeolivas et al. (Sci Rep 2024) Table 1 lists the seven A-numbers as the seven patient samples (S1_Cec A551763, S2_Col_R A595688, S3_Col_R A416371, S4_Col_Sig A120838, S5_Rec A121573, S6_Rec A938797, S7_Rec/Sig A798015), and the text states two serial sections per patient as technical replicates, 14 samples from seven patients. The filename-inferred mapping is therefore upgraded to VERIFIED_FROM_PUBLICATION_TABLE. TASK012 records this provenance per section; no further authoritative mapping is required.

A798015 (S7) is non-neoplastic tissue by design (Table 1 diagnosis: non-neoplastic tissue; text: mainly non-neoplastic, ~5% tumour-signature spots by deconvolution). It has no pathologist tumour label and is not a failed tumour section. It is excluded from tumour-boundary patient summaries, counted in the flow table as NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION, and is not fitted for boundary evaluation. CRC evaluable tumour patients: 6.

## 2. CRC label crosswalk completion (18 categories -> primary negative 0)

All 18 previously unmapped CRC categories are anatomical non-tumour compartments with no tumour component in the name; the pathologist vocabulary reserves tumour content for `tumor` and `tumor&stroma*` categories. They are mapped to primary_label 0:

epithelium&submucosa; epitehlium&submucosa (verbatim typo retained); epithelium&lam propria; glandular tissue; squamous epithelium; submucosa; lamina propria; connective tissue_1_edema; connective tissue_2_fibroblastic_IC low; connective tissue_3_fibroblastic_IC med; connective tissue_4_muscularis_IC low; connective tissue_6_hemosiderin?; muscularis_IC med to high; IC aggregate_submucosa; IC aggregate submucosa; IC aggregregate_submucosa; IC aggreagate_connective tissue; IC aggregate connective tissue.

Notes frozen with this mapping:

- The epithelial negatives (epithelium&*, glandular tissue, squamous epithelium, plus already-mapped non neo epithelium) are normal epithelium. They will score high on the epithelial side of the marker panel by construction. This is retained in primary because v01 defines negative as unambiguous non-tumour, and normal epithelium is the hardest negative for an epithelial-stromal score; removing it after seeing vocabulary counts would soften the test. Sensitivity 1 (tumour vs stroma only, section 5 below) is the pre-specified contrast that excludes them.
- This mapping does not make A798015 eligible (still zero tumour spots) and does not change which CRC sections are primary-eligible; it increases labelled-negative and boundary-edge counts in eligible sections. Eligibility is recomputed and reported under the completed crosswalk before outcomes.

## 3. OSCC and breast artifact/undetermined categories

- OSCC Cautery, Fold, Edge Effects -> EXCLUDED_ARTIFACT (same status as Artifact). No eligibility change.
- Breast Necrosis -> EXCLUDED_UNDETERMINED (necrotic tumour vs treatment effect cannot be determined from the label; not counted negative). Breast NA -> EXCLUDED_UNANNOTATED.

After sections 2-3, no category in any cohort remains UNMAPPED.

## 4. Breast primary label — unchanged; sensitivity 2 is the evaluable breast analysis

The v01 primary definition (positive = pure `Invasive cancer` only; mixed tumour-containing excluded) is NOT changed. Rationale: the definition was frozen before data inspection, and promoting mixed-as-tumour to primary after seeing that only CID4535 is primary-eligible would be an eligibility-driven estimand change. Consequences are accepted and reported plainly:

- Breast primary: 1/6 sections eligible (CID4535), 1/6 patients. Reported as a single-patient descriptive result; no breast primary patient-level summary, bootstrap or sign count is presented as cohort evidence.
- Breast sensitivity 2 (mixed tumour-containing counted as tumour), pre-specified in v01 before any data inspection, is the breast analysis with cohort-level interpretation: label-only counts indicate 6/6 sections pass thresholds. Its estimand is tumour-containing spot vs non-tumour spot, which differs from primary; it is labelled as such everywhere and never pooled with primary results.
- Sensitivity 2 positive categories in breast: Invasive cancer; Invasive cancer + stroma; Invasive cancer + lymphocytes; Invasive cancer + stroma + lymphocytes; Invasive cancer + adipose tissue + lymphocytes; Cancer trapped in lymphocyte aggregation. DCIS remains excluded under sensitivity 2. Sensitivity 3 (DCIS as tumour, mixed still excluded) is reported as frozen; no combined mixed+DCIS label set is created.
- Sensitivity 2 applies to all cohorts for consistency: CRC positive adds tumor&stroma, tumor&stroma_IC low, tumor&stroma_IC med to high, tumor&stroma IC med to high; OSCC has no mixed category, so sensitivity 2 equals primary there and is reported once with that note.

## 5. Sensitivity 1 (tumour vs stroma only) — exact negative sets

Positive as primary. Negative restricted to stromal categories; every other category excluded:

- OSCC negative: Lymphocyte Negative Stroma; Lymphocyte Positive Stroma; Glandular Stroma.
- CRC negative: every category whose normalised name starts with `stroma` (stroma_fibroblastic_*, stroma_desmoplastic_*, stroma desmoplastic_*), plus connective tissue_1_edema, connective tissue_2_fibroblastic_IC low, connective tissue_3_fibroblastic_IC med, connective tissue_4_muscularis_IC low, connective tissue_6_hemosiderin? (fibroblastic/connective-tissue stromal compartment). IC aggregate categories are immune aggregates, not stroma, and are excluded under sensitivity 1 even when their name contains stroma/muscularis.
- Breast negative: Stroma; Stroma + adipose tissue.

## 6. Eligibility under each label set

Frozen thresholds (>=100 labelled spots, >=20 positive, >=20 negative, >=10 boundary edges) are applied separately within each label set (primary, sensitivity 1, 2, 3). A section may be eligible under one label set and not another; the flow table reports all four. Patient eligibility is per label set. Sections eligible under no label set are not fitted.

## 7. OSCC patient mapping — retrieval attempt, then pre-specified fallback

Arora et al. (Nat Commun 2023) state 12 samples from 10 unique patients, citing Supplementary Table 1. Before outcomes, TASK012 Stage A makes one bounded retrieval attempt: the article Supplementary Information PDF (Supplementary Table 1) and GEO GSE208253 sample characteristics. This amendment approves downloading that single supplementary PDF (approx. 8.3 MB) for metadata extraction only.

- If a sample->patient mapping is found: OSCC is analysed at patient level (n=10) exactly as v01 specifies, with provenance recorded.
- If not found: OSCC outcomes are still computed (the fallback is fixed here, before outcomes, so CRC/breast results cannot influence it) and reported as (a) section-level descriptive values for all 12 sections, and (b) unknown-clustering bounds: 12 sections from 10 patients implies either two disjoint same-patient pairs or one same-patient triple. For every scalar summary (patient-mean AUC, patient-mean paired contrast), enumerate all 1,485 two-pair partitions and all 220 triple partitions, average sections within patient first under each, and report the min-max range of the patient-level mean. A contrast is called sign-robust only if the whole range excludes 0. No OSCC bootstrap CI, sign count or p value is reported under the fallback, and 12 sections are never described as 12 patients.
- Author contact for the mapping may proceed in parallel but does not gate TASK012; if a mapping arrives after outcomes, patient-level OSCC results are added as a dated addendum without changing any computed section value.

## 8. Unchanged

Marker panels (including breast ERBB2 sensitivity panel and HER2ST re-scoring under both panels as a separate reference analysis), MarginMRF hyperparameters, D/A/P/C definitions, primary estimand (q_aniso edge AUC), primary contrasts (A-C, D-C, P-D, A-D), baselines, patient-first aggregation, bootstrap rules (seed 0; all patient values shown when n<8), and the no-winner rule are unchanged. No outcome-dependent change to labels, thresholds, panels or endpoints is permitted after TASK012 Stage B begins.
