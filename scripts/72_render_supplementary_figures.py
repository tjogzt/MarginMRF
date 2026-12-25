# Purpose: Render supplementary figures (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Render TASK020 supplementary figures SuppFig1-SuppFig4 from existing source data.'
from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
# The style helpers live in a numbered script (77_...), which is not a valid
# module name; load it from its file path as other numbered scripts do.
_style_path = Path(__file__).resolve().parent / '77_figure_style_helpers.py'
_style_spec = importlib.util.spec_from_file_location('figure_style_helpers', _style_path)
_style = importlib.util.module_from_spec(_style_spec)
_style_spec.loader.exec_module(_style)
COL, MARK, save, panel, clean, auc_ylim, ROOT = (
    _style.COL, _style.MARK, _style.save, _style.panel, _style.clean,
    _style.auc_ylim, _style.ROOT)

SD = ROOT / 'results' / 'figures' / 'source_data'
M = ROOT / 'results' / 'metrics'

def supp1():
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(SD / 'FigEXP004_tau_estimators_v01_source_data.csv')
    ax = axes[0]
    sub = d[d.estimator.isin(['v0', 'corrected']) & (d.spacing_um == 100)]
    for est, s in sub.groupby('estimator'):
        s = s.sort_values('tau_true_um')
        ax.plot(s.tau_true_um, s.bias_um, marker='o', color=COL['D'] if est == 'v0' else COL['A'], label=est)
    ax.axhline(0, color=COL['dark'], lw=0.8)
    ax.set_xlabel('True τ (µm)'); ax.set_ylabel('Bias in τ estimate (µm)'); ax.legend(frameon=False)
    clean(ax); panel(ax, 'A', 'v0 / corrected bias at 100-µm spacing')
    ax = axes[1]
    p = d[d.estimator == 'profile_mfield']
    if p.empty: p = d[d.estimator.str.contains('profile')]
    for sp, s in p.groupby('spacing_um'):
        s = s.sort_values('tau_true_um')
        ax.plot(s.tau_true_um, s.bias_um, marker='s', label=f'{sp} µm')
    ax.axhline(0, color=COL['dark'], lw=0.8); ax.set_xlabel('True τ (µm)'); ax.set_ylabel('Profile-estimator bias (µm)')
    ax.legend(frameon=False); clean(ax); panel(ax, 'B', 'Profile estimator bias')
    ax = axes[2]
    # Read frozen source data or metrics from the project root.
    h = pd.read_csv(M / 'EXP006_her2st_pilot_metrics.csv')
    h = h[(h.annotated == True) & (h.model == 'anisotropic')]
    ax.scatter(h.section_id, h.tau_profile_um, color=COL['C'], s=36, label='Profile (200 µm spacing)')
    ax.scatter(h.section_id, h.tau_v0_um, color=COL['P'], marker='x', s=36, label='v0 (200 µm spacing)')
    ax.set_ylabel('Apparent τ (µm)'); ax.set_xlabel('Section'); ax.legend(frameon=False, fontsize=6.5)
    clean(ax); panel(ax, 'C', 'HER2ST apparent τ (no width ground truth)')
    fig.tight_layout()
    return save(fig, 'SuppFig1_tau_bias_v01', supplementary=True)

def supp2():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.7))
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(SD / 'FigEXP005_marker_robustness_v01_source_data.csv')
    ax = axes[0]
    x = np.arange(len(d))
    w = 0.36
    ax.bar(x-w/2, d.mean_auc_anisotropic, w, color=COL['D'], label='q_aniso')
    ax.bar(x+w/2, d.mean_auc_isotropic, w, color=COL['q_iso'], label='q_iso')
    ax.set_xticks(x); ax.set_xticklabels(d.condition, rotation=30, ha='right', fontsize=7)
    auc_ylim(ax, 0.4); ax.set_ylabel('Mean boundary ROC-AUC'); ax.legend(frameon=False)
    clean(ax); panel(ax, 'A', 'Mean AUC per condition (120 datasets each)')
    ax = axes[1]
    ax.errorbar(d.paired_auc_diff_mean, x, xerr=[d.paired_auc_diff_mean-d.paired_auc_diff_ci95_low,
                                                 d.paired_auc_diff_ci95_high-d.paired_auc_diff_mean],
                fmt='o', color=COL['D'], ecolor=COL['grey'], capsize=2.5)
    ax.axvline(0, color=COL['dark'], lw=0.8); ax.set_yticks(x); ax.set_yticklabels(d.condition, fontsize=7)
    ax.invert_yaxis(); ax.set_xlabel('Paired q_aniso − q_iso (95% CI)')
    clean(ax, grid=False); panel(ax, 'B', 'Anisotropic advantage across conditions')
    fig.tight_layout()
    return save(fig, 'SuppFig2_marker_noise_v01', supplementary=True)

def supp3():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.7))
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(SD / 'FigEXP003_score_modes_v01_source_data.csv')
    ax = axes[0]
    for mode, s in d.groupby('score_mode'):
        s = s.sort_values('tau_true_um')
        ax.plot(s.tau_true_um, s.mean_boundary_auc_anisotropic, marker='o', label=mode)
    auc_ylim(ax, 0.4); ax.set_xlabel('True τ (µm)'); ax.set_ylabel('Mean boundary ROC-AUC (q_aniso)')
    ax.legend(frameon=False); clean(ax); panel(ax, 'A', 'Boundary AUC by score-input mode')
    ax = axes[1]
    for mode, s in d.groupby('score_mode'):
        s = s.sort_values('tau_true_um')
        ax.errorbar(s.tau_true_um, s.paired_auc_diff_mean,
                    yerr=[s.paired_auc_diff_mean-s.paired_auc_diff_ci95_low,
                          s.paired_auc_diff_ci95_high-s.paired_auc_diff_mean],
                    fmt='o', capsize=2, label=mode)
    ax.axhline(0, color=COL['dark'], lw=0.8); ax.set_xlabel('True τ (µm)'); ax.set_ylabel('q_aniso − q_iso (95% CI)')
    ax.legend(frameon=False); clean(ax); panel(ax, 'B', 'Paired anisotropic difference by score input')
    fig.tight_layout()
    return save(fig, 'SuppFig3_score_modes_v01', supplementary=True)

def supp4():
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    # Read frozen source data or metrics from the project root.
    bm = pd.read_csv(SD / 'EXP016_Fig4_primary_source_data_v01.csv')
    b2 = bm[bm.K == 2].copy()
    soft = pd.read_csv(M / 'EXP016_softd_summary_v01.csv')
    soft2 = soft[soft.K == 2].set_index('cohort_id').mean_auc.to_dict()
    cohorts = ['HER2ST', 'OSCC_Arora2023', 'CRC_CMS_Valdeolivas2024', 'BREAST_Wu2021']
    clab = ['HER2ST\n(n=8)', 'OSCC\n(n=10)', 'CRC\n(n=6*)', 'Breast S2\n(n=6)']
    # A K=2 cells
    ax = axes[0]
    x = np.arange(len(cohorts)); w = 0.16
    for k, meth in enumerate(['BayesSpace', 'SpaGCN', 'GraphST']):
        vals = [b2[(b2.cohort_id == c) & (b2.method == meth)].mean_auc.iloc[0] for c in cohorts]
        ax.scatter(x + (k-1)*w, vals, color=COL[meth], edgecolors=COL['dark'], linewidths=0.5, s=44, label=meth)
    dref = [b2[b2.cohort_id == c].comparator_mean_D.iloc[0] for c in cohorts]
    bgref = [b2[b2.cohort_id == c].comparator_mean_BG.iloc[0] for c in cohorts]
    ax.scatter(x, dref, marker='*', color=COL['MarginMRF_D'], s=100, label='MarginMRF D')
    ax.scatter(x, bgref, marker='x', color=COL['best_gradient'], s=44, linewidths=1.4, label='Best gradient')
    ax.set_xticks(x); ax.set_xticklabels(clab); auc_ylim(ax, 0.4); ax.set_ylabel('Mean edge ROC-AUC (K = 2)')
    ax.legend(ncol=2, frameon=False, fontsize=6.3)
    ax.text(0.02, 0.02, '*CRC BayesSpace K=2: n=5/6 patients (one undefined AUC, 690:1 partition, not imputed).',
            transform=ax.transAxes, fontsize=6.2, va='bottom', bbox=dict(fc='white', ec='none', alpha=0.9))
    clean(ax); panel(ax, 'A', 'Benchmark K = 2 cells')
    # B ARI
    ax = axes[1]
    # Read frozen source data or metrics from the project root.
    ari = pd.read_csv(M / 'EXP016_ari_summary_v01.csv')
    ari4 = ari[ari.K == 4]
    for k, meth in enumerate(['BayesSpace', 'SpaGCN', 'GraphST']):
        vals = [ari4[(ari4.cohort_id == c) & (ari4.method == meth)].mean_ari.iloc[0] for c in cohorts]
        ax.bar(x + (k-1)*w, vals, w, color=COL[meth], label=meth)
    ax.set_xticks(x); ax.set_xticklabels(clab); ax.set_ylabel('Mean ARI (K = 4, binary label)')
    ax.legend(frameon=False, fontsize=6.5)
    ax.text(0.02, 0.02, 'ARI is not tumour-segmentation accuracy.', transform=ax.transAxes, fontsize=6.4)
    clean(ax); panel(ax, 'B', 'Domain-recovery ARI (secondary)')
    # C SpaGCN hard vs soft K=2
    ax = axes[2]
    hard = [b2[(b2.cohort_id == c) & (b2.method == 'SpaGCN')].mean_auc.iloc[0] for c in cohorts]
    sof = [soft2[c] for c in cohorts]
    ax.scatter(x, hard, color=COL['SpaGCN'], edgecolors=COL['dark'], linewidths=0.6, s=46, label='SpaGCN hard (K=2)')
    ax.scatter(x, sof, facecolors='white', edgecolors=COL['SpaGCN_soft_D'], linewidths=1.6, s=50, label='SpaGCN soft D (K=2)')
    for xi, h, s in zip(x, hard, sof):
        ax.annotate('', xy=(xi, s), xytext=(xi, h), arrowprops=dict(arrowstyle='->', color=COL['SpaGCN_soft_D'], lw=1.1))
    ax.set_xticks(x); ax.set_xticklabels(clab); auc_ylim(ax, 0.4); ax.set_ylabel('Mean edge ROC-AUC')
    ax.legend(frameon=False, fontsize=6.5); clean(ax)
    panel(ax, 'C', 'SpaGCN hard → soft D (K = 2)')
    fig.tight_layout()
    return save(fig, 'SuppFig4_benchmark_k2_ari_v01', supplementary=True)

def main():
    for f in (supp1, supp2, supp3, supp4):
        a, b = f()
        print('rendered', a.name, b.name)

if __name__ == '__main__':
    main()
