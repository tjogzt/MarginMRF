# Purpose: Build publication tables (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Generate TASK020 tables (CSV + Markdown) from existing metrics; no bolding of maxima.'
from __future__ import annotations
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
M = ROOT / 'results' / 'metrics'
SD = ROOT / 'results' / 'figures' / 'source_data'
OUT = ROOT / 'manuscript' / 'main' / 'tables'
OUT.mkdir(parents=True, exist_ok=True)

def emit(name, df, note):
    df = df.copy()
    df.columns = [str(c) for c in df.columns]
    csv_p = OUT / (name + '.csv')
    md_p = OUT / (name + '.md')
    # Write deterministic output table for provenance tracking.
    df.to_csv(csv_p, index=False)
    lines = ['# ' + name, '', note, '', '| ' + ' | '.join(df.columns) + ' |',
             '|' + '|'.join(['---']*len(df.columns)) + '|']
    for row in df.itertuples(index=False, name=None):
        cells = ['' if pd.isna(v) else str(v).replace('|', '\\|') for v in row]
        lines.append('| ' + ' | '.join(cells) + ' |')
    md_p.write_text('\n'.join(lines) + '\n')
    print('wrote', csv_p.name, md_p.name, df.shape)

def main():
    # Table 1: cohorts
    # Read frozen source data or metrics from the project root.
    reg = pd.read_csv(M / 'TASK010_cohort_registry.csv')
    cols1 = ['cohort_id','cancer_type','citation','accession_or_doi','platform','spot_diameter_um',
             'center_spacing_um','n_patients_claimed','n_sections_claimed','patient_section_mapping_status',
             'annotation_level','annotation_vocabulary','annotation_source','license_or_terms',
             'verification_status','primary_or_secondary','exclusion_reason']
    emit('Table1_cohorts_v01', reg[cols1],
         'Cohort registry: claimed sections/patients and eligibility are distinct; breast primary has n=1 patient and is descriptive. Label-set aliases do not imply independent cohorts.')
    # Table 2: external absolute AUCs + prespecified contrasts (3 main analyses)
    # Read frozen source data or metrics from the project root.
    absv = pd.read_csv(M / 'EXP013_absolute_values_v01.csv')
    KEY = [('OSCC_Arora2023','primary'), ('CRC_CMS_Valdeolivas2024','primary'), ('BREAST_Wu2021','S2')]
    t2a = absv[[(r.cohort_id, r.label_set) in KEY and (r.cohort_id != 'BREAST_Wu2021' or r.panel == 'epithelial_primary')
                for r in absv.itertuples()]].set_index(['cohort_id','label_set']).loc[KEY].reset_index()
    # Read frozen source data or metrics from the project root.
    ct = pd.read_csv(M / 'EXP011_contrasts_v01.csv')
    ct = ct[[(r.cohort_id, r.label_set) in KEY and r.contrast in ('A-C','D-C','P-D','A-D') and r.metric == 'auc'
             for r in ct.itertuples()]]
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ct = ct[['cohort_id','label_set','contrast','n_patients','patient_mean','bootstrap_ci_low','bootstrap_ci_high',
             'fraction_positive','inference_status']]
    # Combined long-format table 2 (absolute + contrasts marked by row_type)
    a_cols = ['cohort_id','label_set','n_patients','n_sections','D_auc','A_auc','P_auc','C_auc',
              'marker_grad_auc','m_field_grad_auc']
    t2a = t2a[a_cols].copy(); t2a.insert(2, 'row_type', 'absolute_auc')
    t2a['contrast'] = ''; t2a['estimate'] = ''; t2a['ci_low'] = ''; t2a['ci_high'] = ''
    t2a['fraction_positive'] = ''; t2a['inference_status'] = ''
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ct2 = ct[['cohort_id','label_set','contrast','n_patients','patient_mean','bootstrap_ci_low',
              'bootstrap_ci_high','fraction_positive','inference_status']].copy()
    ct2.insert(2, 'row_type', 'contrast_bootstrap')
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ct2 = ct2.rename(columns={'patient_mean':'estimate','bootstrap_ci_low':'ci_low','bootstrap_ci_high':'ci_high'})
    t2 = pd.concat([t2a, ct2], ignore_index=True)
    emit('Table2_external_auc_contrasts_v01', t2,
         # Patient-level percentile bootstrap with frozen seed and resample count.
         'Patient-mean q_aniso edge AUCs and prespecified patient-bootstrap contrasts for the three main analyses (OSCC primary n=10, CRC primary n=6, breast S2 n=6). n<8 descriptive; breast primary n=1 excluded from cross-cohort ranges. No maximum bolding or winner highlight.')
    # SuppTable1 simulation main effects and contrasts
    # Read frozen source data or metrics from the project root.
    c8 = pd.read_csv(M / 'EXP008_primary_contrasts.csv')
    c8 = c8[(c8.scope == 'simulation') & (c8.level == 'edge') & (c8.stratum_type == 'overall')]
    c9 = pd.read_csv(M / 'EXP009_primary_contrasts.csv')
    c9 = c9[(c9.stratum_type == 'overall')][['regime','regime_family','contrast','metric','n_pairs','mean_diff','ci_low','ci_high']]
    # Read frozen source data or metrics from the project root.
    gate = pd.read_csv(ROOT / 'experiments' / 'EXP008_boundary_score_factorial' / 'EXP008_advancement_gate_v01.csv')
    s1a = c8[['contrast_id','n_pairs','mean_diff','ci_low','ci_high','fraction_positive']].rename(columns={'contrast_id':'item'}).assign(row_type='EXP008_contrast')
    s1b = c9.rename(columns={'contrast':'item'}).assign(row_type='EXP009_regime_contrast')
    s1c = gate.iloc[:, :min(6, gate.shape[1])].rename(columns={gate.columns[0]:'item'}).assign(row_type='advancement_gate')
    s1 = pd.concat([s1a, s1b, s1c], ignore_index=True)
    emit('SuppTable1_simulation_v01', s1,
         'Aligned simulation (fixed loadings, 100-µm spacing, 120 datasets) and 13-regime transportability contrasts. HER2ST n=8 descriptive; descriptive only, no confirmatory selection.')
    # SuppTable2 all 16 external rows + contrasts + ranges
    # Read frozen source data or metrics from the project root.
    qsum = pd.read_csv(M / 'EXP013_q_source_summary_v01.csv')
    ranges = pd.read_csv(M / 'EXP011_cross_cohort_ranges_v01.csv')
    s2 = pd.concat([absv.assign(row_type='absolute'),
                    ct.assign(row_type='contrast'),
                    qsum.assign(row_type='q_source'),
                    ranges.assign(row_type='cross_cohort_range')], ignore_index=True)
    emit('SuppTable2_external_all_v01', s2,
         'All 16 cohort × label-set × panel rows, prespecified contrasts, q-source summaries and cross-cohort ranges. Many rows are label-set aliases or n=1/n=2; not independent replication.')
    # SuppTable3 tau bias
    # Read frozen source data or metrics from the project root.
    tau = pd.read_csv(M / 'EXP004_summary_v01.csv')
    h = pd.read_csv(M / 'EXP006_her2st_pilot_metrics.csv')
    tau_cols = ['spacing_um','tau_true_um','estimator','n_total','n_finite','mean_estimate_um','bias_um','mae_um','rmse_um','bias_ci95_low_um','bias_ci95_high_um']
    s3 = tau[tau_cols].copy()
    emit('SuppTable3_tau_bias_v01', s3,
         'Tau estimator bias, MAE, RMSE and finite counts by estimator, true tau and spacing. No boundary-width ground truth exists; these are apparent estimators, not physical widths.')
    # SuppTable4 marker/noise and HER2ST panel
    # Read frozen source data or metrics from the project root.
    mn = pd.read_csv(SD / 'FigEXP005_marker_robustness_v01_source_data.csv')
    hp = pd.read_csv(M / 'EXP013_her2st_panel_comparison_v01.csv')
    hd = pd.read_csv(M / 'EXP013_her2st_panel_deltas_v01.csv')
    s4 = pd.concat([mn.assign(row_type='marker_noise'), hp.assign(row_type='her2st_panel'), hd.assign(row_type='panel_delta')], ignore_index=True)
    emit('SuppTable4_robustness_v01', s4,
         'Eight prespecified marker/noise conditions (1,920 fits) and HER2ST panel re-scoring. Panel changes are small on average; ERBB2-only was not run; no panel search claim.')
    # SuppTable5 moderator and affinity posthoc
    # Read frozen source data or metrics from the project root.
    ms = pd.read_csv(M / 'EXP013_moderator_spearman_v01.csv')
    sg = pd.read_csv(M / 'EXP013_moderator_sign_groups_v01.csv')
    ap = pd.read_csv(M / 'EXP015_affinity_range_posthoc_v01.csv')
    s5 = pd.concat([ms.assign(row_type='moderator_spearman'), sg.assign(row_type='sign_groups'), ap.assign(row_type='affinity_range')], ignore_index=True)
    emit('SuppTable5_posthoc_v01', s5,
         'Full 80-row post hoc moderator correlation grid, sign-group medians and post hoc affinity-range summaries. No multiplicity correction; hypothesis-generating only; no proxy threshold was frozen.')
    # SuppTable6 full 24-cell benchmark + ARI + soft-D + contrasts
    # Read frozen source data or metrics from the project root.
    cell = pd.read_csv(M / 'EXP016_cell_summary_v01.csv')
    ari = pd.read_csv(M / 'EXP016_ari_summary_v01.csv')
    soft = pd.read_csv(M / 'EXP016_softd_summary_v01.csv')
    # Read frozen source data or metrics from the project root.
    contrasts = pd.read_csv(M / 'EXP016_contrasts_v01.csv')
    s6 = pd.concat([cell.assign(row_type='cell_summary'), ari.assign(row_type='ari'),
                    soft.assign(row_type='softd'), contrasts.assign(row_type='contrast')], ignore_index=True)
    emit('SuppTable6_benchmark_v01', s6,
         # Patient-level percentile bootstrap with frozen seed and resample count.
         'Full 24 method×cohort×K cells, ARI and SpaGCN soft-D secondary summaries, and 48 paired contrasts with bootstrap CIs. One undefined AUC (BayesSpace K=2 CRC 690:1 partition, n=5/6 patients) reported without imputation. No superiority claim.')

if __name__ == '__main__': main()
