#!/usr/bin/env python3
# Purpose: Build benchmark figure table plan (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK016 figure/table plan (planning only; no new outcome analysis)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ROWS = []

def add(item, kind, question, panels, src, existing, new, unit, claims, risk):
    ROWS.append(dict(item_id=item, main_or_supplementary=kind, question=question, panels=panels,
                     source_data_files=src, existing_figure_files=existing, new_plot_needed=new,
                     unit_type=unit, claim_ids=claims, risk_or_limit=risk))

add("Fig1", "main", "What is decomposed, and what are the statistical units?",
    "A. Schematic: spots -> domain posterior source (q_init/q_iso/q_aniso) -> boundary-score construction (D/A/P/C) -> edge-level transportability. B. Illustrative simulated margin field and the separate spot, edge and dataset units.",
    "configs/EXP008_config_v01.json; configs/EXP011_config_v01.json; experiments/EXP008_boundary_score_factorial/RUN_REPORT.md; experiments/EXP011_external_evaluation/RUN_REPORT.md",
    "results/figures/main/FigEXP001_simulation_margin_field_v01.png; results/figures/source_data/FigEXP001_source_data.csv",
    "yes (conceptual schematic only; no new outcome analysis)", "dataset / spot / edge", 
    "SIM-01; ANISO-01; ABS-01; HER-01; WORD-01; WORD-02",
    "Schematic must not imply calibrated probabilities or a learnable GNN; use explicit labels for posterior source and score construction.")
add("Fig2", "main", "In aligned simulation, how do boundary-score construction, q source and aggregation change edge AUC?",
    "A. Sim edge-level mean AUC for D/A/P/C by q source. B. Prespecified q_aniso contrasts (D-C, A-D, P-D, q_aniso-q_iso for D/A). C. Node-level aggregation effects. D. HER2ST edge-level comparison for context (same panel definitions).",
    "results/metrics/EXP008_simulation_metrics.csv; results/metrics/EXP008_primary_contrasts.csv; results/metrics/EXP008_her2st_metrics.csv; results/figures/source_data/FigEXP008_boundary_score_factorial_v01_source_data.csv",
    "results/figures/main/FigEXP008_boundary_score_factorial_v01.png; results/figures/main/FigEXP008_boundary_score_factorial_v01.pdf",
    "no (reuse existing figure; may reorder panels)", "simulation_dataset; for panel D section",
    "SIM-01; SIM-02; SIM-03; SIM-04; SIM-05; ANISO-01; ANISO-02; ANISO-03; ANISO-04; ANISO-05",
    "Simulation ordering is descriptive and aligned; panel D is n=8 HER2ST sections; do not present simulation as validated real-data superiority.")
add("Fig3", "main", "Does the simulation ordering transport to HER2ST, and do simple baselines match MarginMRF?",
    "A. Section-level paired aniso vs iso boundary AUC (n=8). B. Nine-method baseline comparison and paired differences (n=8). C. D-C and P-D contrast sign reversal between simulation and HER2ST. D. HER2ST label/boundary prevalence heterogeneity.",
    "results/metrics/EXP006_her2st_pilot_metrics.csv; results/metrics/EXP007_her2st_baselines_summary.csv; results/metrics/EXP008_her2st_metrics.csv; results/metrics/EXP008_primary_contrasts.csv; results/metrics/EXP011_her2st_reference_v01.csv; results/figures/source_data/FigEXP006_her2st_paired_v01_source_data.csv; results/figures/source_data/FigEXP007_her2st_baselines_v01_source_data.csv",
    "results/figures/main/FigEXP006_her2st_paired_v01.png; results/figures/main/FigEXP007_her2st_baselines_v01.png",
    "no (reuse existing panels; composition may need layout)", "section; n=8 annotated sections",
    "ANISO-06; ANISO-09; HER-01; HER-02; HER-03; BASE-01; BASE-02; SIM-05; CBEST-01",
    "n=8 sections; no CI/p values; 8 annotated sections of 36; annotate patient/section unit and do not call this generalisation.")
add("Fig4", "main", "Which D/A/P/C construction performs best in external cohorts, and does any construction win consistently?",
    # Patient-level percentile bootstrap with frozen seed and resample count.
    "A. Patient-mean q_aniso edge AUC for D/A/P/C by primary/S2 cohort (OSCC n=10; CRC n=6; breast S2 n=6). B. Prespecified patient-bootstrap contrasts and cross-cohort ranges. C. Aniso-vs-iso patient-level differences by score. D. Marker/m_field gradient baselines vs D/A/P/C (highlight CRC baseline exceedance).",
    "results/metrics/EXP013_absolute_values_v01.csv; results/metrics/EXP011_contrasts_v01.csv; results/metrics/EXP011_patient_metrics_v01.csv; results/metrics/EXP011_cross_cohort_ranges_v01.csv; results/metrics/EXP013_q_source_summary_v01.csv",
    "none (new plot from existing metrics only)",
    "yes (new plot; no new outcome analysis)", "patient (cohort means; sections nested)",
    "ABS-01; ABS-02; ABS-03; ABS-05; ABS-06; ABS-09; ANISO-07; ANISO-08; BASE-03; BASE-04; CBEST-01; CBEST-02; QINIT-01; QINIT-02",
    "Do not pool sections; n=10/6/6; breast primary n=1 only descriptive; mark post-hoc where relevant; C never-best must be scoped.")
add("Fig5", "main", "Which candidate explanations for P failure were tested, and what did they show?",
    "A. Patient-level score-AUC vs P-D scatter (22 patients; null). B. EXP014 tau × SNR sign surface / factor-effect summary. C. EXP015 affinity-mismatch dose response by geometry×edge fraction (gate failure). D. EXP009 regime contrast landscape or supplement pointer.",
    "results/metrics/EXP013_moderator_spearman_v01.csv; results/figures/source_data/FigEXP011_moderator_v01_source_data.csv; results/metrics/EXP014_flip_surface_v01.csv; results/metrics/EXP014_factor_effect_v01.csv; results/figures/source_data/FigEXP014_flip_surface_v01_source_data.csv; results/metrics/EXP015_mismatch_cell_summary_v01.csv; results/figures/source_data/FigEXP015_mismatch_dose_response_v01_source_data.csv",
    "results/figures/main/FigEXP011_moderator_v01.png; results/figures/main/FigEXP014_flip_surface_v01.png; results/figures/main/FigEXP015_mismatch_dose_response_v01.png",
    "no (reuse and recompose existing figures)", "patient; simulation cell / dataset",
    "MOD-01; MOD-02; MOD-03; EXP14-01; EXP14-02; EXP14-03; EXP14-04; EXP14-05; EXP14-06; EXP15-01; EXP15-02; EXP15-03; EXP15-04; EXP15-05; EXP15-06",
    "Moderator is post-hoc and mixed-label; EXP014 label-variant ceiling; EXP015 failed gate; no mechanism or winner claim.")
add("SuppFig1", "supplementary", "How biased is tau estimation across simulation regimes?",
    "A. tau bias by tau_true/spacing. B. Profile estimator bias by tau. C. HER2ST apparent tau distribution.",
    "results/metrics/EXP001_simulation_metrics.csv; results/metrics/EXP004_summary_v01.csv; results/metrics/EXP006_her2st_pilot_metrics.csv; results/figures/source_data/FigEXP004_tau_estimators_v01_source_data.csv",
    "results/figures/main/FigEXP004_tau_estimators_v01.png",
    "no (reuse)", "simulation_dataset; section",
    "TAU-01; TAU-02; TAU-03; TAU-04; TAU-05; TAU-06; TAU-07",
    "Bias and spacing dependence must be shown; no calibrated width claim.")
add("SuppFig2", "supplementary", "How robust is the anisotropic advantage to prespecified marker/noise degradation?",
    "A. Mean AUC per condition and model. B. Paired aniso-iso difference with CI across eight conditions.",
    "results/metrics/EXP005_summary_v01.csv; results/figures/source_data/FigEXP005_marker_robustness_v01_source_data.csv",
    "results/figures/main/FigEXP005_marker_robustness_v01.png",
    "no (reuse)", "simulation_dataset",
    "PANEL-01; PANEL-02",
    "Eight prespecified simulation conditions only; no claim of external panel robustness.")
add("SuppFig3", "supplementary", "How much does score-input construction change simulation boundary AUC?",
    "A. Mean boundary AUC by four score modes and model. B. Paired aniso-iso difference by score mode.",
    "results/metrics/EXP003_summary_overall_v01.csv; results/figures/source_data/FigEXP003_score_modes_v01_source_data.csv",
    "results/figures/main/FigEXP003_score_modes_v01.png",
    "no (reuse)", "simulation_dataset",
    "SCORE-01; SCORE-02; SCORE-03",
    "Simulation only; no external score-mode comparison; oracle is simulated malignant_score, not truth.")
add("Table1", "main", "What are the cohorts, patients, sections, labels and accessions?",
    "Cohort table: cancer type, accession, platform, n patients, n sections, eligible sections/patients, label definitions, annotation source, licence, missingness.",
    "results/metrics/EXP011_eligibility_v01.csv; results/metrics/EXP011_patient_section_map_v02.csv; results/metrics/EXP010_label_vocabulary_v01.csv; results/metrics/TASK010_cohort_registry.csv; data/metadata/dataset_registry.csv",
    "none", "yes (new table from existing metadata only)", "patient / section",
    "HER-01; ABS-01; ABS-02; ABS-03; ABS-07; WORD-03",
    "Include breast primary n=1 and label-set aliases; do not imply independent cohorts where sections are nested or n=1.")
add("Table2", "main", "What are the absolute external AUCs and prespecified contrast estimates?",
    # Patient-level percentile bootstrap with frozen seed and resample count.
    "Patient-mean q_aniso edge AUC for D/A/P/C and two baselines by primary/S2 cohort; prespecified patient-bootstrap contrast means and CIs; flags for n<8 and label-set aliases.",
    "results/metrics/EXP013_absolute_values_v01.csv; results/metrics/EXP011_contrasts_v01.csv; results/metrics/EXP011_eligibility_v01.csv",
    "none", "yes (new table from existing metrics only)", "patient (cohort means)",
    "ABS-01; ABS-02; ABS-03; ABS-04; ABS-05; ABS-06; ABS-08; ABS-09; BASE-03; BASE-04; CBEST-01; CBEST-02",
    "Explicitly exclude breast primary n=1 from ranges; label aliases; no winner highlighting.")
add("SuppTable1", "supplementary", "Simulation main effects and contrasts (EXP008/EXP009).",
    "EXP008 simulation edge/node means; q-source×score×aggregation contrasts; advancement gate counts; EXP009 regime contrast/interaction summary.",
    "results/metrics/EXP008_primary_contrasts.csv; results/metrics/EXP008_simulation_metrics.csv; results/metrics/EXP009_primary_contrasts.csv; experiments/EXP008_boundary_score_factorial/EXP008_advancement_gate_v01.csv",
    "none", "yes (new table from existing metrics only)", "simulation_dataset",
    "SIM-01; SIM-02; SIM-03; SIM-04; SIM-05; SIM-06; SIM-07; SIM-08; SIM-09; ANISO-01; ANISO-02; ANISO-03; ANISO-04; ANISO-05; QINIT-03; TRANSPORT-01; TRANSPORT-02; TRANSPORT-03; TRANSPORT-04",
    "State fixed-loading/100-µm simulation scope and that HER2ST is descriptive n=8.")
add("SuppTable2", "supplementary", "Per-cohort external results including label sets and ERBB2 panel.",
    "All 16 absolute-value rows; all prespecified contrast rows; aniso-vs-iso patient differences; cross-cohort ranges.",
    "results/metrics/EXP013_absolute_values_v01.csv; results/metrics/EXP011_contrasts_v01.csv; results/metrics/EXP011_patient_metrics_v01.csv; results/metrics/EXP011_cross_cohort_ranges_v01.csv",
    "none", "yes (new table from existing metrics only)", "patient / section",
    "ABS-01; ABS-02; ABS-03; ABS-04; ABS-05; ABS-06; ABS-07; ABS-08; ABS-09; ANISO-07; ANISO-08; ANISO-10; CBEST-01; CBEST-02; QINIT-01; QINIT-02",
    "Does not imply independent replication: many rows are aliases or n<8; single-patient breast primary descriptive only.")
add("SuppTable3", "supplementary", "Tau bias and recovery by estimator/tau/spacing.",
    "Bias, MAE, RMSE and finite counts for v0/corrected/profile_mfield/m0/true_s across EXP001/EXP002/EXP003/EXP004/EXP006, with HER2ST apparent tau.",
    "results/metrics/EXP004_summary_v01.csv; results/metrics/EXP001_simulation_metrics.csv; results/metrics/EXP003_summary_overall_v01.csv; results/metrics/EXP006_her2st_pilot_metrics.csv",
    "none", "yes (new table from existing metrics only)", "simulation_dataset / section",
    "TAU-01; TAU-02; TAU-03; TAU-04; TAU-05; TAU-06; TAU-07",
    "No ground-truth width exists; values are apparent estimators, not physical widths.")
add("SuppTable4", "supplementary", "Marker/noise and HER2ST panel sensitivity.",
    "EXP005 eight-condition summary; HER2ST three-panel re-score comparison; explicit note that ERBB2-only was not run.",
    "results/metrics/EXP005_summary_v01.csv; results/metrics/EXP013_her2st_panel_comparison_v01.csv; results/metrics/EXP013_her2st_panel_deltas_v01.csv",
    "none", "yes (new table from existing metrics only)", "simulation_dataset / section",
    "PANEL-01; PANEL-02; PANEL-03; PANEL-04",
    "Panel changes are small on average only in HER2ST re-scoring; no panel search or ERBB2-only claim.")
add("SuppTable5", "supplementary", "Post-hoc moderator and affinity-range summaries.",
    "Full 80-row moderator correlation grid; sign-group medians; post-hoc affinity-range patient/section medians with overlap note and no-test flag.",
    "results/metrics/EXP013_moderator_spearman_v01.csv; results/metrics/EXP013_moderator_sign_groups_v01.csv; results/metrics/EXP015_affinity_range_posthoc_v01.csv",
    "none", "yes (new table from existing metrics only)", "patient / section",
    "MOD-01; MOD-02; MOD-03; MOD-04; MOD-05; POSTHOC-01; POSTHOC-02; POSTHOC-03; EXP14-07",
    "All post-hoc/hypothesis-generating; no multiplicity correction; no confirmation; no proxy defined.")
# Write deterministic output table for provenance tracking.
pd.DataFrame(ROWS, columns=["item_id","main_or_supplementary","question","panels","source_data_files","existing_figure_files","new_plot_needed","unit_type","claim_ids","risk_or_limit"]).to_csv(ROOT/"manuscript"/"main"/"figure_table_plan_v01.csv", index=False)
print("wrote figure/table plan", len(ROWS), "rows; main figures", sum(r["main_or_supplementary"]=="main" and r["item_id"].startswith("Fig") for r in ROWS))
