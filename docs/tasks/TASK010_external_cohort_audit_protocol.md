# TASK010 — External annotated cohort audit and frozen evaluation protocol

## Lead acceptance of TASK009

TASK009 is accepted. No boundary-score winner is selected and no redesign
candidate is advanced.

One interpretation correction is binding for all later writing:

- `combined_weak_independent` must be called a **combined departure regime**,
  not a calibrated realistic regime.
- Its ordering A > D > C > P matches the HER2ST edge ordering, but its
  absolute difficulty does not: score tumour AUC 0.911 and m_field AUC 0.935
  versus HER2ST 0.648 and 0.673; edge AUCs 0.80–0.88 versus HER2ST
  0.56–0.62.
- The supported conclusion is: within the manipulated regimes, no single
  factor reproduced both reversals; combined departures did. This is
  mechanism evidence, not proof that the same factor mixture explains HER2ST.

Do not add more simulation noise levels in TASK010. The next bottleneck is
external validity.

## Objective

Audit candidate external cancer spatial-transcriptomics cohorts with
pathologist spot/region annotations and freeze, before any download or model
run, the cohort registry, label harmonization, marker-score panels, graph
rules, estimands, and download manifest requiring lead approval.

TASK010 is audit and protocol only:

- no data download;
- no model fitting;
- no boundary-score evaluation;
- no marker-panel selection from outcomes;
- no changes to D/A/P/C definitions or hyperparameters.

Public metadata lookup is allowed only to verify accession, file inventory,
license/access route, sample/patient counts, platform, and annotation
availability. If metadata cannot be verified from an accessible source, mark
the field `UNVERIFIED`; do not guess.

## Candidate cohorts supplied by lead

Treat the counts below as lead-supplied starting claims to verify, not as
verified facts.

### Primary candidates

1. **OSCC — Arora et al., Nature Communications 2023**
   - Accession: GEO GSE208253; processed objects also reported on Figshare.
   - Lead-supplied claim: 12 Visium samples from 10 patients; pathologist
     annotations including SCC tumour, lymphocyte-positive stroma,
     lymphocyte-negative stroma, normal mucosa, glandular stroma, muscle,
     keratin, artery/vein, artifact.
   - Key audit questions: exact patient-section mapping; whether spot-level
     annotations are in GEO, Figshare Seurat objects, or supplements; raw
     counts versus normalized matrices; array row/col availability.

2. **Colorectal cancer CMS — Valdeolivas et al., npj Precision Oncology 2024**
   - Source: Zenodo dataset accompanying the paper; code repository
     `alberto-valdeolivas/ST_CRC_CMS`.
   - Lead-supplied claim: 7 patients, two serial Visium sections per patient
     (14 sections); raw ST data plus `Pathology_SpotAnnotations.zip` with
     tumour, stroma, non-neoplastic mucosa and other categories.
   - Key audit questions: exact Zenodo record/DOI and file sizes; whether a
     small processed count matrix can be obtained without the multi-GB raw
     intermediary archive; patient-section mapping; annotation vocabulary.

3. **Breast cancer — Wu et al., Nature Genetics 2021**
   - Accession: GEO GSE176078 for the atlas; Visium specimens reported as
     1142243F, 1160920F, CID4290, CID4465, CID44971, CID4535.
   - Lead-supplied claim: 6 Visium specimens with pathology annotations
     including invasive cancer, DCIS, stroma, adipose, lymphocyte aggregates,
     normal glands and mixed categories.
   - Key audit questions: where Visium counts, coordinates, and spot
     annotations are actually deposited; whether GSE176078 contains the
     Visium data or only scRNA-seq; patient/specimen mapping; mixed-label
     vocabulary.

4. **Melanoma — Thrane et al., Cancer Research 2018**
   - Source: Spatial Research published-datasets page for DOI
     10.1158/0008-5472.CAN-18-0747.
   - Lead-supplied claim: lymph-node metastases from 4 patients, legacy ST,
     pathologist annotation of melanoma, stroma, and lymphoid regions plus
     unannotated areas; replicate sections to verify.
   - Key audit questions: exact section count and patient mapping; whether
     annotations are spot-level files or only region images; count matrix and
     grid-coordinate format; access/license terms.

### Secondary / deprioritized candidates

5. **Prostate — Erickson et al.**
   - Lead-supplied claim: 7 Visium sections with benign/stroma/PIN/Gleason
     annotations, but apparently from one prostatectomy patient and obtained
     upon petition in at least one reuse.
   - Default status: deprioritized because sections are not independent
     patients. Include in registry; do not put on the primary download
     manifest unless audit shows multiple patients and open access.

6. **Prostate — Berglund et al. legacy ST**
   - Lead-supplied claim: 12 sections/positions from one patient.
   - Default status: deprioritized for pseudo-replication; registry only.

7. **HER2ST — existing cohort**
   - Include as the reference cohort in the registry and protocol so external
     cohorts use identical estimands. No re-download.

Do not add new candidate cohorts in TASK010 unless needed to replace a primary
candidate that fails audit; if so, list the replacement as `PROPOSED`, with
the same audit fields, and do not download it.

## Required audit output

Create:

- `reports/_audit/EXTERNAL_COHORT_AUDIT_TASK010.md`
- `results/metrics/TASK010_cohort_registry.csv`
- `results/metrics/TASK010_download_manifest.csv`
- `docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md`

### Cohort registry columns

One row per cohort:

`cohort_id, cancer_type, citation, accession_or_doi, platform,
spot_diameter_um, center_spacing_um, n_patients_claimed,
n_sections_claimed, patient_section_mapping_status, counts_type,
coordinates_type, annotation_level, annotation_vocabulary,
annotation_source, access_route, license_or_terms, estimated_download_size,
verification_status, primary_or_secondary, exclusion_reason`

Use `UNVERIFIED` for any field not checked against a named source. In the
audit report, cite the source used for each verified field by title/accession
and URL or DOI. Do not paste long source text.

### Download manifest columns

One row per file proposed for lead approval:

`cohort_id, file_name, source_url_or_accession, file_size, file_type,
contains_counts, contains_coordinates, contains_annotations,
required_or_optional, approval_status`

Set every `approval_status` to `PENDING_LEAD_APPROVAL`. Prefer the smallest
processed files that contain raw counts, coordinates, and annotations. Flag
any file over 1 GB and any archive that bundles unneeded raw FASTQ/BAM data.
Do not propose FASTQ/BAM downloads.

## Frozen evaluation protocol to write

The protocol document must freeze the following before data inspection.
Deviations later require a dated amendment before outcomes are seen.

### Unit of inference

- Patient is the independent unit.
- Multiple sections/replicates from one patient are averaged within patient
  first; sections are never pooled as independent observations.
- Report cohort-stratified patient-level results. Any cross-cohort summary
  must weight cohorts explicitly and must not pool sections across cohorts.
- Uncertainty: patient-level bootstrap within cohort for contrasts; with
  fewer than 8 patients, also report every patient value and sign counts.
  Do not present narrow CIs as definitive for 4–7 patient cohorts.

### Labels

Primary label:

- positive: unambiguous tumour spots (invasive carcinoma / SCC / melanoma /
  CRC tumour, per cohort vocabulary);
- negative: unambiguous annotated non-tumour spots;
- excluded: artifact, undetermined, unannotated, and mixed
  tumour-containing categories.

Sensitivity labels, pre-specified:

1. tumour versus stroma only;
2. mixed tumour-containing categories counted as tumour;
3. DCIS counted as tumour in breast cohorts (primary: DCIS excluded unless
   the cohort vocabulary makes DCIS inseparable, in which case flag it).

Boundary edge: graph edge whose endpoints have opposite primary labels.
Edges touching excluded spots are excluded from primary evaluation.

### Graph

- Visium: 6-neighbour hexagonal adjacency from array row/column.
- Legacy ST: 4-neighbour grid adjacency.
- Record physical centre spacing per cohort; do not rescale coordinates to a
  common spacing in the primary analysis.
- No distance-threshold graph tuning after seeing outcomes.

### Marker score panels

Panels are fixed from canonical lineage biology before data inspection.
The score construction formula is unchanged from the frozen HER2ST pipeline;
only the gene lists below are cohort-family specific. Record any gene absent
from a cohort count matrix; do not substitute genes after seeing outcomes.

Primary epithelial–stromal panel for breast, CRC, and OSCC:

- epithelial/tumour side: EPCAM, KRT8, KRT18, KRT19, CDH1
- stromal side: COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2

Breast sensitivity panel: primary panel plus ERBB2 on the epithelial side.
The primary breast analysis excludes ERBB2 so the panel is transportable;
HER2ST is re-scored under both panels in the later evaluation task for
comparability, without changing the original HER2ST result.

Melanoma panel:

- melanoma side: PMEL, MLANA, TYR, DCT, MITF, S100B
- stromal side: COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, ACTA2

State explicitly that melanoma tests a lineage-specific score, not the
epithelial panel, and must be reported separately in any pan-cancer summary.

### Scores and contrasts

Later evaluation will compute, with frozen definitions and hyperparameters:

- D disagreement, A affinity-expected, P tumour-state, C current product;
- simple baselines: marker-score gradient and m_field gradient;
- primary contrasts: A−C, D−C, P−D, A−D;
- metrics: edge AUC primary, edge AUPRC and node-adjacency AUC secondary;
- calibration diagnostics per cohort: score tumour AUC, m_field tumour AUC,
  affinity range, domain-inside NMI where computable, boundary prevalence.

No winner selection rule is set in TASK010. The protocol must state that
external results are validation evidence for a later lead decision, not an
automatic redesign trigger.

### Inclusion thresholds

Freeze minimum eligibility for a section to enter evaluation:

- at least 100 primary-labelled spots;
- at least 20 tumour and 20 non-tumour primary-labelled spots;
- at least 10 boundary edges;
- counts, coordinates, and annotations joinable by spot ID without manual
  per-spot editing.

Sections failing thresholds are reported in a flow table, not silently
dropped. Patients with no eligible section are excluded from patient-level
summaries and counted.

## Verification

- Confirm no files were downloaded into `data/` during TASK010.
- Confirm no model code, D/A/P/C definitions, configs, or hyperparameters
  were changed.
- Validate both CSVs parse and contain the exact required columns.
- Run the existing test suite only if any code was touched; otherwise state
  that no code was touched.

## Report back

Report:

1. verified versus unverified status for each primary candidate;
2. which cohorts are ready for download approval and which are blocked, with
   the exact blocker;
3. total proposed download size per cohort;
4. any protocol choice that needs lead decision before download, listed as
   explicit options with a recommendation;
5. confirmation that nothing was downloaded and no outcomes were computed.
