#!/usr/bin/env python3
# Purpose: Build benchmark methods provenance (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK016 methods provenance checklist (existing artifacts only)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
rows = []
def add(item, src, status, missing, section):
    rows.append(dict(item=item, source_file=src, status=status, missing_information=missing, manuscript_section=section))

add("model_equations_energy_implementation", "src/marginmrf/01_marginmrf_mean_field_model.py; experiments/EXP008_boundary_score_factorial/RUN_REPORT.md",
    "documented_code_only", "No standalone equation appendix or formal model specification outside code/report; equations must be transcribed into Methods.", "Methods §MarginMRF")
add("encoder_fixed_svd_smoothing", "src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py",
    "documented_code_only", "No trained encoder; fixed standardize -> top-6 SVD -> two k6 neighbour smoothing passes; needs explicit wording and no GNN claim.", "Methods §Encoder")
add("graph_construction_fitted_model", "src/marginmrf/01_marginmrf_mean_field_model.py; experiments/EXP011_external_evaluation/RUN_REPORT.md",
    "partial", "Fitted model uses build_knn_graph coords k=6 via cKDTree; external evaluation uses hex offsets; distinction needs to be explicit in Methods.", "Methods §Graphs")
add("graph_construction_evaluation_edges", "scripts/19_run_boundary_score_factorial.py; scripts/34_run_external_cohort_evaluation.py; results/metrics/EXP011_calibration_v01.csv",
    "documented", "Simulation/HER2ST use grid4 evaluation edges; external uses Visium hex; EXP014/EXP015 use Delaunay truth-sign edges. Must not mix estimands.", "Methods §Evaluation edges")
add("anisotropic_weights_equations", "src/marginmrf/01_marginmrf_mean_field_model.py; configs/EXP008_config_v01.json",
    "documented_code_only", "Gate and beta equations live in code; need exact formula and hyperparameters in Methods; no ablation isolating gate terms beyond isotropic/no-GNN history.", "Methods §Anisotropic coupling")
add("affinity_definition", "src/marginmrf/01_marginmrf_mean_field_model.py",
    "documented_code_only", "affinity = mean m0 per KMeans cluster; m0 is percentile-clipped observed score; need formula in Methods.", "Methods §Domain posterior and affinity")
add("dapc_edge_score_formulas", "scripts/19_run_boundary_score_factorial.py; src/marginmrf/01_marginmrf_mean_field_model.py",
    "documented", "D/A/P/C formulas and clipping are in report/code; need equation display; boundary_score is not a calibrated probability.", "Methods §D/A/P/C scores")
add("aggregation_definitions", "scripts/19_run_boundary_score_factorial.py; experiments/EXP008_boundary_score_factorial/RUN_REPORT.md",
    "documented", "mean_k6, max_k6, or_k6, mean_grid4, or_grid4 defined; grid4 isolated-spot handling; primary edge-level analysis uses edge rows not node aggregation.", "Methods §Aggregation")
add("model_hyperparameters", "configs/EXP008_config_v01.json; src/marginmrf/01_marginmrf_mean_field_model.py; experiments/EXP001_simulation_width_recovery/RUN_REPORT.md",
    "documented", "n_domains=4, beta0=.45, kappa=1.5, lambda_couple=.6, n_iter=40, knn_k=6, KMeans n_init=10 fixed; no systematic K/hyperparameter sensitivity study exists.", "Methods §Hyperparameters / limitations")
add("simulation_generator_geometry_tau", "src/marginmrf/03_tissue_margin_simulator.py; src/marginmrf/04_regime_transportability_simulator.py; configs/EXP008_config_v01.json",
    "documented", "Signed distance d<0 inside, tau true is a simulation parameter; exact regimes listed in EXP009 report; different simulator versions (legacy vs exp009) need versioning note.", "Methods §Simulation")
add("fixed_gene_loadings_and_marker_panel", "src/marginmrf/03_tissue_margin_simulator.py; configs/EXP005_config_v01.json",
    "documented", "Fixed loadings seed 20261219; tumor8 [40,46,44,56,32,1,24,53], stromal8 [54,30,16,12,27,10,0,42]; top8 selection rule; loading generator noted.", "Methods §Simulation / marker scores")
add("marker_score_definition", "src/marginmrf/02_boundary_score_constructions.py; experiments/EXP003_score_construction/RUN_REPORT.md",
    "documented", "Per-gene z-score, mean tumour panel minus mean stromal panel; per dataset/section; need explicit source for all panels.", "Methods §Marker scores")
add("preprocessing_simulation", "experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; src/marginmrf/03_tissue_margin_simulator.py",
    "documented", "Simulation noise 0.35; continuous X smoothing; quality λ; fixed loadings; no counts in EXP001/008 except EXP009 expression_realism.", "Methods §Simulation")
add("preprocessing_her2st", "experiments/EXP006_her2st_pilot/RUN_REPORT.md; configs/EXP006_config_v01.json",
    "documented", "10k library normalize + log1p; top 2000 HVG (ddof=0) plus 12 panel genes; 200 µm spacing; 8 annotated sections of 36.", "Methods §HER2ST")
add("preprocessing_external", "experiments/EXP011_external_evaluation/RUN_REPORT.md; configs/EXP011_config_v01.json",
    "documented", "Library-size 10k, log1p, top 2000 HVG, panel genes retained; one transient KeyError fix before outcomes; no numeric post-outcome change.", "Methods §External cohorts")
add("marker_panels_all_cohorts", "configs/EXP006_config_v01.json; configs/EXP011_config_v01.json; experiments/EXP010_external_ingestion_qc/RUN_REPORT.md",
    "documented", "HER2ST 12-gene original panel; external epithelial_primary 12 genes; breast ERBB2 sensitivity adds ERBB2; ERBB2-only not run; panels fixed before outcome.", "Methods §Marker panels")
add("cohort_definitions_and_accessions", "data/metadata/dataset_registry.csv; experiments/EXP011_external_evaluation/RUN_REPORT.md; experiments/EXP010_external_ingestion_qc/RUN_REPORT.md",
    "documented", "HER2ST Zenodo 4751624; OSCC GSE208253 + Figshare 20304456; CRC Zenodo 7760264; breast Zenodo 4739739/GEE176078. Verify exact strings in final paper.", "Methods §Cohorts; Data availability")
add("patient_section_counts", "results/metrics/EXP011_eligibility_v01.csv; results/metrics/EXP011_patient_section_map_v02.csv; experiments/EXP006_her2st_pilot/RUN_REPORT.md",
    "documented", "OSCC 10 patients/12 sections; CRC 7 patients/14 sections, 6 eligible patients/12 sections; breast 6 patients/6 sections, S2 6; HER2ST 8 patients/36 sections, 8 annotated; breast primary n=1.", "Table 1; Methods §Cohorts")
add("label_crosswalks", "results/metrics/EXP011_label_crosswalk_v02.csv; results/metrics/EXP010_label_vocabulary_v01.csv; docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment02_20261220.md",
    "documented", "73-row crosswalk, zero UNMAPPED; primary/S1/S2/S3 definitions; mixed labels excluded or mapped by amendment; need table in supplement.", "Methods §Label definitions; Supplement")
add("oscc_patient_mapping", "results/metrics/EXP011_oscc_supplementary_table1_v01.csv; results/metrics/EXP011_oscc_mapping_provenance_v01.csv",
    "documented", "12 samples to 10 patients from Article Supplementary Table 1; PDF sample_7 label issue documented; GEO has no patient field; mapping accepted.", "Methods §Cohorts / mapping")
add("her2st_annotated_sections", "experiments/EXP006_her2st_pilot/RUN_REPORT.md; results/metrics/EXP006_her2st_label_counts_v01.csv",
    "partial", "8 annotated sections identified; annotated-to-patient mapping not independently audited; registry n_patients=8; never treat all 36 sections as annotated validation.", "Table 1; Methods §HER2ST")
add("evaluation_units_and_boundary_truth", "experiments/EXP011_external_evaluation/RUN_REPORT.md; experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP006_her2st_pilot/RUN_REPORT.md",
    "documented", "Evaluation edges: simulation grid4 exact sign; HER2ST grid4 labelled spots; external Visium hex offsets; truth=label difference. Patient-level inference uses section means; edge-level AUC is primary.", "Methods §Evaluation units")
add("sample_qc_eligibility_thresholds", "experiments/EXP011_external_evaluation/RUN_REPORT.md; results/metrics/EXP011_eligibility_v01.csv; experiments/EXP010_external_ingestion_qc/RUN_REPORT.md",
    "documented", ">=100 labelled fit spots, >=20 positive, >=20 negative, >=10 boundary edges; missing counts in reports; eligibility before outcomes.", "Methods §QC and eligibility")
add("statistics_uncertainty", "experiments/EXP011_external_evaluation/RUN_REPORT.md; experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP013_external_moderator/RUN_REPORT.md",
    # Patient-level percentile bootstrap with frozen seed and resample count.
    "documented", "Descriptive means; 10,000-resample patient bootstrap (seed 0, 95% percentile) for external contrasts; 10,000-resample paired dataset bootstrap for simulation contrasts; no p-values in outcome contrasts; n=8 HER2ST descriptive only.", "Methods §Statistics")
add("multiplicity", "experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP013_external_moderator/RUN_REPORT.md; docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md",
    "missing", "No formal multiplicity correction reported; moderator p-values unadjusted; many exploratory contrasts. State as limitation and avoid confirmatory claims.", "Methods §Statistics; Discussion limitations")
add("seeds", "experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP011_external_evaluation/RUN_REPORT.md; configs/EXP014_config_v01.json; configs/EXP015_config_v01.json",
    # Patient-level percentile bootstrap with frozen seed and resample count.
    "documented", "Simulation seeds 0–9; MarginMRF seed equals simulation seed for paired fits; HER2ST seed0; bootstrap seed0; EXP014/EXP015 seeds0–9; note no seed for fixed solver outside random inits.", "Methods §Random seeds")
add("software_versions_environment", "experiments/EXP001_simulation_width_recovery/RUN_REPORT.md; experiments/EXP011_external_evaluation/RUN_REPORT.md; experiments/EXP015_affinity_mismatch/RUN_REPORT.md",
    "partial", "Reports record Python 3.12.7, numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, sklearn 1.6.1, matplotlib 3.9.3; requirements.txt is unversioned and no lock/container exists; DSH versions vary by task.", "Methods §Software")
add("data_accessions_licences", "data/metadata/dataset_registry.csv; results/metrics/EXP010_download_log_v01.csv; results/metrics/TASK010_cohort_registry.csv",
    "partial", "HER2ST CC BY 4.0; CRC/breast CC BY 4.0; OSCC article CC BY 4.0 but Figshare data licence UNVERIFIED; EGA raw access terms not reviewed; no data redistribution.", "Data availability; Ethics/Licences")
add("code_availability", "manuscript/; scripts/; configs/; results/OUTPUT_MANIFEST.csv",
    "missing", "No public code archive/DOI, no git repository, no code LICENSE file; code is local only; methods/configs exist in workspace; must state availability limitation honestly.", "Code availability; Reproducibility")
add("raw_data_availability", "DATA_POLICY.md; data/metadata/dataset_registry.csv; results/OUTPUT_MANIFEST.csv",
    "partial", "Raw public data reside locally under data/raw and are never redistributed; accessions and download logs exist for external; HER2ST passwords not stored; no public processed data deposit.", "Data availability")
add("analytic_sample_flow", "experiments/EXP010_external_ingestion_qc/RUN_REPORT.md; experiments/EXP011_external_evaluation/RUN_REPORT.md; results/metrics/EXP011_eligibility_v01.csv",
    "documented", "32 external sections ingested; 25 pass primary thresholds; 30 eligible under at least one label set; 2 CRC non-neoplastic sections; exclusions enumerated. Need final CONSORT-like flow in supplement.", "Methods §Samples and exclusions; Table 1")
add("simulation_code_availability_and_defaults", "src/marginmrf/03_tissue_margin_simulator.py; src/marginmrf/04_regime_transportability_simulator.py; src/marginmrf/05_affinity_mismatch_simulator.py; configs/EXP014_config_v01.json",
    "partial", "Three simulator modules exist (legacy, exp009, exp015); mapping of each experiment to simulator/version needs a Methods table; hidden constants exist in code.", "Methods §Simulation")
add("uncertainty_source_for_moderator", "results/metrics/EXP013_moderator_spearman_v01.csv; experiments/EXP013_external_moderator/RUN_REPORT.md",
    "documented", "Spearman rho and two-sided unadjusted p; n=22 pooled mostly; within-cohort n=10/6/6; exploratory hypotheses; no multiple-testing correction.", "Methods §Moderator; Supplement")
add("confirmation_cohort_metadata_search", "experiments/EXP015_affinity_mismatch/EXP015_cohort_metadata_hunt_v01.md; results/metrics/EXP015_confirmation_cohort_metadata_hunt_v01.csv",
    "documented", "Query-only metadata screen; no cohort downloaded; GSE284100 pathologist statement but no public annotation file; Zenodo TLS accessible pending annotator verification; not used for analysis.", "Discussion §Confirmation needs; Data availability")
add("model_complexity_and_no_learning", "src/marginmrf/01_marginmrf_mean_field_model.py; docs/reviewer_attack_log.md",
    "documented", "No GNN weights, no training loop, no optimizer or loss; only KMeans initialization and fixed mean-field passes. Old README/reviewer log wording is outdated and must not be repeated.", "Methods §Model; Discussion")
add("probability_calibration_analysis", "experiments/EXP011_external_evaluation/RUN_REPORT.md; src/marginmrf/01_marginmrf_mean_field_model.py",
    "missing", "No reliability diagram, Brier score, log-loss, calibration intercept/slope or prevalence-matched calibration was computed; boundary scores are rankings only.", "Methods §Calibration; Discussion limitations")
add("boundary_width_ground_truth", "experiments/EXP004_tau_profile/RUN_REPORT.md; experiments/EXP006_her2st_pilot/RUN_REPORT.md",
    "missing", "No independent physical margin-width measurement or calibration standard; tau profile is apparent and biased; do not claim conserved width.", "Discussion limitations; SuppFig1")
add("published_method_benchmark", "experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP011_external_evaluation/RUN_REPORT.md; docs/reviewer_attack_log.md",
    "missing", "No benchmark against published spatial-domain methods (e.g. BayesSpace, Banksy, spatial domain callers) was run; only internal gradient/GMM/KMeans baselines exist.", "Discussion limitations; claim boundary")
add("pre_registered_protocol_versions", "docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md; docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment01_20261220.md; docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment02_20261220.md; configs/EXP014_config_v01.json",
    "documented", "Protocol v01 + two amendments; hashes recorded; TASK014/015 gate conditions recorded; confirm whether final manuscript must report amendments and deviations.", "Methods §Pre-registration and deviations")
add("experiment_manifest_and_hashes", "results/OUTPUT_MANIFEST.csv; experiments/EXP015_affinity_mismatch/RUN_REPORT.md",
    "documented", "Append-only SHA-256 manifest; pre- and post-TASK016 verification; new deliverables appended; no old rows altered.", "Data/Code availability; Supplement")
add("figure_schematic_licensing", "results/figures/source_data; results/OUTPUT_MANIFEST.csv",
    "partial", "Source data exist for quantitative panels; new schematic Fig1 and new plot Fig4 need source-data/attribution design; no third-party figure reuse is planned.", "Figures; Data availability")
add("human_ethics_and_data_use", "docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md; data/metadata/dataset_registry.csv",
    "partial", "Dataset licences recorded for most sources; OSCC Figshare licence unverified; patient consent/ethics statements are in original studies, not independently re-audited; no new human data generated.", "Ethics statement; Data availability")

# Write deterministic output table for provenance tracking.
pd.DataFrame(rows).to_csv(ROOT/"manuscript"/"main"/"methods_provenance_checklist_v01.csv", index=False)
print("wrote methods provenance", len(rows))
