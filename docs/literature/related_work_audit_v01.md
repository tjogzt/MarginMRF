# Primary-literature positioning audit v01 — TASK017

- **Date:** 2026-12-21 (Asia/Shanghai)
- **Status:** writing-only audit; no refit, new outcome analysis, benchmark run, cohort download or package installation.
- **Companion files:** `related_work_audit_v01.csv` (25 verified records, 18 required columns), `related_work_search_log_v01.csv` (62 query/verification rows). Citation keys match `manuscript/main/references_v01.bib`.

## Summary

Tumour-boundary and margin methods already exist, and at least one outputs a continuous boundary score. Cottrazm's BoundaryDefine labels spot-level malignant, boundary and non-malignant states from expression, copy-number information, histology and neighbourhood propagation; TUSCAN segments tumour regions using spatial copy-number profiles; Synora assigns a cell-level BoundaryScore from coordinates and binary tumour/non-tumour labels; SPIAT provides a tumour-margin quality index and bordering-cell identification. These are not the same estimand as an edge-level, topology-indexed boundary ranking, and none was found to hold a domain posterior fixed while systematically varying boundary-score construction.

The defensible positioning is therefore narrow: **within the documented sources and query strings, we did not identify a primary study that (i) fixes a domain posterior, (ii) compares edge-level boundary-score constructions, and (iii) evaluates transportability across aligned simulation and pathology-labelled cohorts.** Existing spatial-domain benchmarks primarily evaluate domain recovery, stability or spatial continuity and report that no single method is best on all datasets. We do not claim priority, state of the art, benchmark superiority or that previous work ignores boundaries.

## Search scope and verification standard

- **Search date:** 2026-12-21 (Asia/Shanghai).
- **Sources:** Europe PMC REST search and NCBI/PMC BioC full-text JSON; OpenAlex Works API; Crossref DOI lookups; publisher pages (Nature Portfolio, PLOS) and PMC; bioRxiv/Europe PMC preprints; official Bioconductor documentation; official GitHub repositories. `web_search` was used only for candidate discovery; method, estimand, label and policy statements were then checked in the primary article or official documentation.
- **Screening:** title/abstract → primary full text or official documentation where available → record extraction. Targeted, criterion-based search, not a PRISMA systematic review. The exact query strings and DOI-verification steps are in `related_work_search_log_v01.csv`.
- **Verification labels:** `yes_fulltext` = methods/results/availability text read in the primary article; `yes_abstract` = primary abstract and metadata checked, detailed methods not independently re-read; `yes_metadata` = primary bibliographic record checked only for a background reference. Counts: 7 full text, 12 abstract-level, 6 metadata-level.
- **Limits:** no Scopus/Web of Science/Embase, no citation-chasing beyond targeted queries, no non-English systematic search, and preprints remain preprints (`li2026synora`, `descoeudres2026benchmark`). Indexing can miss relevant work published under different terminology (for example, 'tumour–stroma interface' or 'invasive front'); absence from this audit is not evidence of non-existence.
- **Boundary truth in our own evaluation:** our 'pathology-derived boundary edges' are label-change edges between pathologist-annotated spots; they are not independently drawn pathologist boundary lines. The literature audit therefore distinguishes annotation-derived edge truth from pathologist line/area annotations.

## 1. Tumour-boundary and margin methods

| Method | What it produces | Boundary/margin estimand and evaluation | Relation to this study |
|---|---|---|---|
| Cottrazm `BoundaryDefine` (Xun et al. 2023) | Spot-level Mal/Bdy/nMal labels after morphological-expression normalisation, CNV-based malignant-core calling and hexagonal layer propagation; downstream deconvolution and subspot reconstruction. | Defines Bdy spots at the interface; compares boundary spots with a pathologist boundary in an HCC example by distance (proportion within one spot); CNV/tumour-signature stratification; no boundary-edge AUC. | Direct boundary precedent. It defines boundary spots but does not rank edges or compare score functions on one fixed posterior. |
| TUSCAN (Zang et al. 2026) | Spot-level tumour-region segmentation from spatial CNP plus H&E and expression. | Tumour-region membership; pathologist-annotated H&E regions; evaluation by ARI; qualitative claims about boundary delineation; no edge-level boundary ranking. | Boundary-adjacent segmentation. It supplies a region label, not an edge score. |
| Synora (Li et al. 2026, preprint) | Per-cell continuous BoundaryScore = mixedness × orientedness, from cell coordinates and binary tumour/non-tumour labels; boundary cells after a user threshold. | Cell-level boundary detection on synthetic ground-truth boundaries; applications to 15 Visium HD datasets and a CODEX dataset; abstract does not report a pathology-edge AUC. | Closest continuous boundary-score precedent. It is cell-level, label-based and not a fixed-posterior transportability comparison. |
| SPIAT (Feng et al. 2023) | Suite of spatial metrics; tumour-margin quality ratio R-BC (bordering tumour cells / total tumour cells), bordering-cell identification by alpha hull; no cutoff offered. | Margin quality / bordering-cell identification from cell geometry in imaging data; benchmarked spatial metrics on spaSim; no pathologist boundary-edge AUC. | Adjacent margin-quality toolkit, not a boundary-score comparison. |
| stLVG (Lou et al. 2025) | Vector-guided multi-slice graph model with distance- and direction/angle-aware weights; shared embeddings, label transfer and niche identification; reports tumour-edge delineation in breast cancer. | Tumour-edge regions via label transfer/niche characterisation; alignment/label-transfer performance; no explicit edge-level boundary score. | Recent angle-aware graph precedent relevant to anisotropic coupling; not a boundary-score transportability study. |

**Implication for the Introduction.** 'No prior work addresses the tumour boundary' is false and must not be written. The prior contribution differs in unit, target and purpose. A careful sentence names Cottrazm/BoundaryDefine and other boundary or margin tools, then states the narrower unresolved question: whether edge-level boundary constructions are transportable when the posterior is held fixed.

## 2. Representative spatial-domain methods

Records include BayesSpace (Bayesian MRF clustering), SpaGCN (graph convolutional network), STAGATE (graph attention autoencoder), GraphST (graph contrastive learning), BANKSY (neighbourhood-augmented clustering), CellCharter (niche clustering), NicheCompass (communication-aware niche embedding) and stLVG (vector-guided graph alignment).

All output spot/cell domain labels, embeddings or niches rather than a per-edge boundary score. Their inputs are expression and spatial coordinates (SpaGCN can also use histology; NicheCompass additionally uses gene-program/signalling representation; stLVG is multi-slice). They differ in training objective and model family; none of the included methods evaluates boundary-edge ranking, and none has a factorial design that holds a domain posterior fixed while changing only an edge-score formula.

## 3. Spatial-domain benchmarks: estimands

| Benchmark | Scale | Primary evaluation | Edge-boundary ranking? |
|---|---|---|---|
| Kang et al. 2025, NAR (`kang2025benchmark`) | 19 methods; 30 real datasets across six technologies; 27 synthetic datasets | Accuracy (ARI, NMI, AMI), Silhouette, stability, generalizability, scalability; domain-specific SVG detection | No. No boundary-edge accuracy is evaluated; conclusion: no single method is best for all datasets and the optimum depends on data/platform. |
| Hu et al. 2024, Genome Biology (`hu2024benchmark`) | 16 clustering, five alignment, five integration methods; multiple real/simulated datasets | Eight clustering-accuracy and spatial-contiguity metrics (including ARI, NMI, AMI, ASW, CHAOS, PAS, SCS), alignment accuracy and 3D reconstruction | No. Boundary edges are not the target; continuity is evaluated at the domain-label level. |
| Descoeudres et al. 2026, bioRxiv preprint (`descoeudres2026benchmark`) | 26 methods; 63 sections from six technologies; >1,000 semi-synthetic datasets | Domain detection across resolution, panel size and architecture; explanatory analysis of performance drivers | Not in abstract; no edge-boundary ranking reported. |

These benchmarks support the literature claim that no single domain-identification method works best everywhere, but they do **not** evaluate the edge-level boundary ranking used here. A 2026 Zenodo software record on colorectal Visium benchmarks (title mentions boundary uncertainty) was screened out because it is a software release without a peer-reviewed primary paper in the accessible record. No included benchmark reports an AUC against pathology-derived boundary edges.

## 4. Cohort source papers used

- **HER2ST** — Andersson et al. 2021, Nature Communications: HER2-positive breast cancer Spatial Transcriptomics; 36 sections in the source. Our pilot uses 8 pathologist-annotated sections. We report sections only and do not convert them to a patient count: the section→patient mapping was not re-audited from the primary source for this draft.
- **OSCC** — Arora et al. 2023, Nature Communications: HPV-negative oral squamous cell carcinoma; 10 patients, 12 sections. Primary-label analysis uses 10 patients.
- **CRC** — Valdeolivas et al. 2024, npj Precision Oncology: source 7 patients/14 sections; 6 patients/12 sections are primary-eligible in our evaluation. CRC S1 is a sensitivity label set; C was highest among D/A/P/C there.
- **Breast** — Wu et al. 2021, Nature Genetics: six primary breast cancers, six Visium sections. The primary-label breast analysis has n=1 patient and is descriptive only; the main breast analysis is S2 (six patients).
- **Accession and licence details:** the per-study values are in the CSV. OSCC Figshare data licence was UNVERIFIED in our registry; that is recorded as a provenance gap, not resolved by this audit.

## 5. Methodological references for Methods

- MRF / spatial interaction: Besag 1974 (`besag1974mrf`); Gibbs distributions and image restoration: Geman & Geman 1984 (`geman1984gibbs`); Potts prior: Potts 1952 (`potts1952potts`).
- Hidden-MRF segmentation and EM precedent: Zhang, Brady & Smith 2001 (`zhang2001hmrf`). This is background; the present model has fixed parameters and no trainable GNN.
- Variational / mean-field inference for graphical models: Jordan et al. 1999 (`jordan1999meanfield`).
- Anisotropic pairwise-penalty precedent: Chen et al. 2019 (`chen2019anisotropic`), an object-based anisotropic MRF for image segmentation. It motivates anisotropic penalties generally; the exact gated weighting and normalisation used here are study-specific and are stated in Methods.

## Answers to the five required audit questions

1. **Which prior methods output a boundary/margin score rather than domains?** Synora gives a continuous per-cell BoundaryScore (mixedness × orientedness) from cell coordinates plus binary tumour/non-tumour labels. SPIAT gives a tumour-margin-quality ratio (R-BC) and identifies bordering cells. Cottrazm BoundaryDefine gives a categorical spot-level boundary class (Bdy). TUSCAN gives tumour-region labels with boundary implicit. The spatial-domain methods output domains/embeddings, not edge scores.
2. **Which evaluate against pathology-derived boundary edges?** None of the included primary studies used pathologist-drawn edge-level boundary ROC as its primary estimand. Cottrazm compares boundary spots with a pathologist boundary by distance in an HCC example; TUSCAN evaluates tumour regions against pathologist-annotated H&E regions by ARI; Synora evaluates synthetic ground-truth boundaries and downstream applications; spatial-domain benchmarks use expert domain labels or simulated domains and metrics such as ARI/NMI/continuity. Our own boundary edges are annotation-derived spot-label changes, not independent boundary line annotations.
3. **Which vary score construction while holding the domain posterior fixed?** None identified. Most methods learn or choose one domain partition and report that output; comparisons are between methods or settings, not between alternative edge-score functions on one unchanged posterior. Some methods report refinement or alternative clustering steps, but these change the domain partition rather than the edge-score formula.
4. **What exact gap remains?** Within the documented search: no primary study was identified that fixes a domain posterior and systematically compares edge-level boundary-score constructions for transportability across aligned simulation and pathology-labelled cohorts. The gap statement should mention existing boundary work, use 'we did not identify' rather than 'first', and keep the claim about this specific factorial estimand. The audit does not support 'existing work does not handle boundaries'.
5. **Which published methods could be benchmarked later using only existing local data?** Feasibility only — no benchmark was implemented or run in TASK017.
   - **Direct candidates with expression + coordinates:** BayesSpace (installed; R/Bioconductor 1.18.4), SpaGCN (installed; Python 1.2.2; use without histology), GraphST (installed; Python 1.1.1; AGPL-3.0) and — after package installation — STAGATE and BANKSY. They need counts and spatial coordinates, which exist locally for HER2ST and the external cohorts; labelled spots are available for domain-recovery comparisons. They output domain labels, so an edge-boundary comparison would first need a pre-specified domain→boundary rule.
   - **Conditional candidates:** CellCharter and NicheCompass (niche/neighbourhood methods; not installed; NicheCompass needs a gene-program representation), stLVG (multi-slice alignment; not installed). They are less direct comparators for single-slice boundary-edge ranking.
   - **Blocked by missing local inputs:** Cottrazm and TUSCAN require H&E histology, and no local histology image files were found (no .png/.jpg/.tif/.svs files in data/raw or data/interim); neither R package is installed. They also involve CNV-related preprocessing. Any image download would need separate approval and licence review. Synora and SPIAT require cell-level coordinates and binary cell phenotypes; local data are spot-level Visium, so they cannot be run directly without a resolution assumption or new data.
   - **Installation/licence blockers:** GraphST is AGPL-3.0; BANKSY's Python repository is GPL-3.0 and its official A*STAR page says academic use is free with a commercial licence required; Cottrazm declares MIT; SpaGCN and STAGATE are MIT; CellCharter is BSD-3-Clause; NicheCompass is BSD-3-Clause; stLVG is MIT; SPIAT is Artistic-2.0; TUSCAN contains an unresolved licence placeholder; BayesSpace's repository licence was not detected by the GitHub API and the article licence was not verified. Installing any of these packages requires separate user approval and was not done here.
   - **Local environment check (read-only):** `pip list` and `installed.packages()` showed GraphST 1.1.1, SpaGCN 1.2.2 and BayesSpace 1.18.4 present. This is metadata only; no method was executed. Candidate runtimes exist (Python with PyTorch/PyG and R), but no benchmark environment was validated for this task.

## Unresolved bibliographic/provenance items

- Synora: preprint (2026) and abstract-level verification only; no code repository located; not a peer-reviewed paper.
- Descoeudres benchmark: preprint and abstract-level verification only.
- Hu et al. 2024 benchmark code availability was not extracted from the accessed full text; it is recorded as not verified rather than guessed.
- Article-level licences were not verified for a subset (BayesSpace, CellCharter, Wu et al. breast, and the historical MRF references); code-repository licences are recorded separately where available. The licence column distinguishes article and code statements and leaves unresolved items explicitly unverified.
- `yes_metadata` historical references were verified bibliographically (DOI/title/authors/venue) but not read in full; they support only general methodological background, not specific claims about this study.
- Search language coverage is English-dominant; no formal PRISMA flow or hand-search of citation lists was done. The paper should say 'a targeted primary-literature audit' and not imply an exhaustive review.
