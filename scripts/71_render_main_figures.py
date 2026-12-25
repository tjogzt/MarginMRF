# Purpose: Render main figures (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Render TASK020 main figures Fig1-Fig5 from existing source data only.'
from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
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
SHORT = {'D':'D','A':'A','P':'P','C':'C',
         'D_disagreement':'D','A_affinity_expected':'A','P_tumour_state':'P','C_current_product':'C',
         'q_aniso':'q_aniso','q_iso':'q_iso','q_init':'q_init'}

def sc(k): return SHORT.get(k, k)

# ---------------- Fig. 1: conceptual schematic + illustrative field ----------------
def fig1():
    # Mathematical face is confined to Fig. 1A and restored after export.
    prev_fontset = plt.rcParams['mathtext.fontset']
    plt.rcParams['mathtext.fontset'] = 'stix'
    fig = plt.figure(figsize=(13.5, 5.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.32)
    ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis('off')
    panel(ax, 'A', 'Decomposition: posterior source vs edge-score construction')
    def box(x, y, w, h, text, fc='#F4F6F8', ec=COL['grey']):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.08', fc=fc, ec=ec, lw=1.0))
        ax.text(x+w/2, y+h/2, text, ha='center', va='center', fontsize=6.8)
    def arr(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=11,
                                     lw=1.0, color=COL['dark']))
    box(0.15, 4.0, 1.65, 2.0, 'Spots\nX (spots × genes)\n+ coordinates', '#EAF2F8')
    arr(1.85, 5.0, 2.25, 5.0)
    box(2.30, 3.1, 2.15, 3.8, 'Fixed encoder\nSVD + k6 smoothing\n(no trainable network)\n\nPosterior source\nq_init / q_iso / q_aniso', '#FDF2E9')
    arr(4.50, 5.0, 4.85, 5.0)
    # Formula panel: STIX mathtext, larger size and an explicit inner frame so
    # the four equations are not read as ordinary body text.
    fx, fy, fw, fh = 4.90, 2.6, 2.70, 4.8
    ax.add_patch(FancyBboxPatch((fx, fy), fw, fh, boxstyle='round,pad=0.08',
                                fc='#EAF7F2', ec=COL['grey'], lw=1.0))
    ax.text(fx + fw/2, fy + fh - 0.36, 'Edge-score construction',
            ha='center', va='center', fontsize=7.0, fontweight='bold', color=COL['dark'])
    ix, iy, iw, ih = fx + 0.13, fy + 0.22, fw - 0.26, fh - 0.90
    ax.add_patch(FancyBboxPatch((ix, iy), iw, ih, boxstyle='round,pad=0.05',
                                fc='white', ec=COL['grey'], lw=0.9))
    formulas = [
        r'$\mathrm{D}=1-\sum_k q_{ik}\,q_{jk}$',
        r'$\mathrm{A}=\mathrm{affinity-weighted}\ \Delta a$',
        r'$\mathrm{P}=\mathrm{tumour-state\ xor}$',
        r'$\mathrm{C}=\mathrm{D}\times\mathrm{clip}($',
        r'$|\Delta m_{\mathrm{field}}|/0.5,\,0,\,1)$',
    ]
    for k, s in enumerate(formulas):
        ax.text(ix + 0.10 + (0.18 if k == 4 else 0), iy + ih - 0.40 - 0.72*k,
                s, ha='left', va='center', fontsize=8.1, color=COL['dark'])
    arr(7.65, 5.0, 7.95, 5.0)
    box(8.00, 3.5, 1.85, 3.0, 'Edge ranking\n→ ROC-AUC vs\nannotation-derived\nlabel-change edges', '#F3F0F8')
    ax.text(0.2, 1.2, 'Heuristic scores, not calibrated probabilities. Posterior source and construction are separate choices.',
            fontsize=7.4, color=COL['dark'], style='italic')
    ax.text(0.2, 0.6, 'Units: dataset → section/patient → spot → edge (adjacent spot pair).', fontsize=7.4, color=COL['grey'])
    ax2 = fig.add_subplot(gs[0, 1])
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(SD / 'FigEXP002_example_field_v01_source_data.csv')
    sel = d[(d.geometry == 'infiltrative') & (d.tau_true_um == 75) & (d.score_mode == 'marker') & (d.model == 'anisotropic')]
    if sel.empty: sel = d[(d.geometry == 'infiltrative') & (d.tau_true_um == 75) & (d.model == 'anisotropic')]
    x = sel.x_um.to_numpy(); y = sel.y_um.to_numpy(); m = sel.m_true.to_numpy()
    scat = ax2.scatter(x, y, c=m, cmap='RdBu_r', vmin=-1, vmax=1, s=26, edgecolors='none')
    # draw grid4 positive edges (adjacent spots with opposite m_true sign)
    pts = {(float(a), float(b)): (float(v), bool(t)) for a, b, v, t in zip(x, y, m, sel.boundary_true)}
    for (px, py), (mv, bt) in pts.items():
        for dx, dy in ((100, 0), (0, 100)):
            q = pts.get((px+dx, py+dy))
            if q is not None and (mv >= 0) != (q[0] >= 0):
                ax2.plot([px, px+dx], [py, py+dy], color='#111111', lw=1.1, zorder=3)
    plt.colorbar(scat, ax=ax2, label='m_true (signed field)', shrink=0.82, pad=0.03)
    ax2.set_xlabel('x (µm)'); ax2.set_ylabel('y (µm)')
    ax2.set_aspect('equal'); ax2.set_title('Illustrative simulated margin (τ = 75 µm)', loc='left', pad=6)
    ax2.text(0.02, 0.02, 'Spot = 100 µm grid; black = boundary-positive grid4 edge;\nnoisy true field supplied as score input',
             transform=ax2.transAxes, fontsize=6.8, va='bottom', bbox=dict(fc='white', ec='none', alpha=0.85))
    panel(ax2, 'B')
    out = save(fig, 'Fig1_conceptual_v01')
    plt.rcParams['mathtext.fontset'] = prev_fontset
    return out

# ---------------- Fig. 2: simulation factorial ----------------
def fig2():
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(SD / 'FigEXP008_boundary_score_factorial_v01_source_data.csv')
    a = d[d.record_type == 'sim_edge_cell_mean'].copy()
    a['score'] = a.edge_score.map(sc)
    ax = axes[0]
    qs = ['q_aniso', 'q_iso', 'q_init']
    scores = ['D', 'A', 'P', 'C']
    w = 0.19; xs = np.arange(len(qs))
    for k, s in enumerate(scores):
        vals = [a[(a.q_source == q) & (a.score == s)].value.iloc[0] for q in qs]
        ax.bar(xs + (k-1.5)*w, vals, w, label=s, color=COL[s], edgecolor='white', linewidth=0.5)
    ax.set_xticks(xs); ax.set_xticklabels(qs); ax.set_ylabel('Mean edge-level ROC-AUC')
    ax.set_xlabel('Posterior source'); auc_ylim(ax, 0.4); ax.legend(title='Construction', ncol=2, frameon=False)
    clean(ax); panel(ax, 'A', 'Edge AUC by posterior source (n = 120 datasets)')
    # B: prespecified q_aniso contrasts and q_aniso-q_iso with CIs
    ax = axes[1]
    # Read frozen source data or metrics from the project root.
    c = pd.read_csv(M / 'EXP008_primary_contrasts.csv')
    c = c[(c.scope == 'simulation') & (c.level == 'edge') & (c.stratum_type == 'overall')]
    ids = ['D_minus_C__q_aniso', 'A_minus_D__q_aniso', 'P_minus_D__q_aniso',
           'q_aniso_minus_q_iso__D_disagreement', 'q_aniso_minus_q_iso__A_affinity_expected']
    labs = ['D − C (q_aniso)', 'A − D (q_aniso)', 'P − D (q_aniso)',
            'q_aniso − q_iso (D)', 'q_aniso − q_iso (A)']
    vals = [c[c.contrast_id == i].mean_diff.iloc[0] for i in ids]
    lo = [c[c.contrast_id == i].ci_low.iloc[0] for i in ids]
    hi = [c[c.contrast_id == i].ci_high.iloc[0] for i in ids]
    y = np.arange(len(ids))
    ax.errorbar(vals, y, xerr=[np.array(vals)-np.array(lo), np.array(hi)-np.array(vals)],
                fmt='o', color=COL['D'], ecolor=COL['grey'], capsize=2.5, markersize=4.5)
    ax.axvline(0, color=COL['dark'], lw=0.8); ax.set_yticks(y); ax.set_yticklabels(labs)
    # Patient-level percentile bootstrap with frozen seed and resample count.
    ax.invert_yaxis(); ax.set_xlabel('Mean paired difference (95% bootstrap CI)')
    clean(ax, grid=False); panel(ax, 'B', 'Prespecified contrasts')
    # C: aggregation effects
    ax = axes[2]
    c2 = d[d.record_type == 'sim_contrast_overall_auc']
    agg_ids = ['max_k6_minus_mean_k6__D_disagreement', 'or_k6_minus_mean_k6__D_disagreement',
               'or_grid4_minus_mean_k6__D_disagreement', 'max_k6_minus_mean_k6__A_affinity_expected',
               'or_k6_minus_mean_k6__A_affinity_expected', 'or_grid4_minus_mean_k6__A_affinity_expected',
               'max_k6_minus_mean_k6__C_current_product', 'or_k6_minus_mean_k6__C_current_product',
               'or_grid4_minus_mean_k6__C_current_product']
    labs2 = ['max_k6 − mean_k6 (D)', 'or_k6 − mean_k6 (D)', 'or_grid4 − mean_k6 (D)',
             'max_k6 − mean_k6 (A)', 'or_k6 − mean_k6 (A)', 'or_grid4 − mean_k6 (A)',
             'max_k6 − mean_k6 (C)', 'or_k6 − mean_k6 (C)', 'or_grid4 − mean_k6 (C)']
    vals2 = [c2[c2.aux3 == i].value.iloc[0] for i in agg_ids]
    lo2 = [c2[c2.aux3 == i].aux1.iloc[0] for i in agg_ids]
    hi2 = [c2[c2.aux3 == i].aux2.iloc[0] for i in agg_ids]
    y2 = np.arange(len(agg_ids))
    colours2 = [COL[sc(i.split('__')[1])] for i in agg_ids]
    ax.errorbar(vals2, y2, xerr=[np.array(vals2)-np.array(lo2), np.array(hi2)-np.array(vals2)], fmt='o', ecolor=COL['grey'], capsize=2, markersize=4)
    for yi, co in zip(y2, colours2): ax.scatter([vals2[yi]], [yi], color=co, s=22, zorder=3)
    ax.axvline(0, color=COL['dark'], lw=0.8); ax.set_yticks(y2); ax.set_yticklabels(labs2, fontsize=6.5)
    ax.invert_yaxis(); ax.set_xlabel('Mean paired AUC difference (±95% CI)')
    clean(ax, grid=False); panel(ax, 'C', 'Node aggregation effects')
    fig.tight_layout()
    return save(fig, 'Fig2_simulation_factorial_v01')

# ---------------- Fig. 3: HER2ST ----------------
def fig3():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    # A paired aniso vs iso
    ax = axes[0, 0]
    # Read frozen source data or metrics from the project root.
    p = pd.read_csv(SD / 'FigEXP006_her2st_paired_v01_source_data.csv')
    p = p[p.metric == 'boundary_auc_primary'].sort_values('section_id')
    x = np.arange(len(p))
    for _, r in p.iterrows():
        ax.plot([x[list(p.section_id).index(r.section_id)]*2, x[list(p.section_id).index(r.section_id)]*2+1],
                [r.anisotropic_auc, r.isotropic_auc], color=COL['grey'], lw=1.0, zorder=1)
    ax.scatter(x*2, p.anisotropic_auc, color=COL['D'], label='q_aniso', s=28, zorder=2)
    ax.scatter(x*2+1, p.isotropic_auc, color=COL['q_iso'], label='q_iso', s=28, zorder=2)
    ax.set_xticks(x*2+0.5); ax.set_xticklabels(p.section_id); auc_ylim(ax, 0.4)
    ax.set_ylabel('Primary boundary ROC-AUC'); ax.legend(frameon=False, ncol=2)
    clean(ax); panel(ax, 'A', 'Paired aniso vs iso per section (n = 8, no CI)')
    # B baselines vs MarginMRF
    ax = axes[0, 1]
    # Read frozen source data or metrics from the project root.
    b = pd.read_csv(M / 'EXP007_her2st_baselines_summary.csv').sort_values('mean_boundary_auc_primary')
    y = np.arange(len(b))
    cols = [COL['D'] if m == 'anisotropic_marginmrf' else (COL['A'] if m == 'aniso_edge_domain_disagreement' else COL['grey']) for m in b.method]
    ax.barh(y, b.mean_boundary_auc_primary, color=cols, height=0.68)
    ax.set_yticks(y); ax.set_yticklabels(b.method, fontsize=6.8); ax.set_xlim(0.4, 0.8)
    ax.set_xlabel('Mean primary boundary ROC-AUC (n = 8 sections)')
    clean(ax); panel(ax, 'B', 'Nine-method baseline panel vs MarginMRF')
    # C sign reversal simulation vs HER2ST
    ax = axes[1, 0]
    # Read frozen source data or metrics from the project root.
    c = pd.read_csv(M / 'EXP008_primary_contrasts.csv')
    c = c[(c.contrast_id.isin(['D_minus_C__q_aniso', 'P_minus_D__q_aniso'])) & (c.stratum_type == 'overall') & (c.level == 'edge')]
    sim = c[c.scope == 'simulation'].groupby('contrast_id').mean_diff.mean()
    her = c[c.scope == 'her2st'].groupby('contrast_id').mean_diff.mean()
    labs = ['D − C', 'P − D']
    xs = np.arange(2); w = 0.32
    ax.bar(xs-w/2, [sim['D_minus_C__q_aniso'], sim['P_minus_D__q_aniso']], w, label='Aligned simulation (120)', color=COL['A'])
    ax.bar(xs+w/2, [her['D_minus_C__q_aniso'], her['P_minus_D__q_aniso']], w, label='HER2ST (8 sections)', color=COL['D'])
    ax.axhline(0, color=COL['dark'], lw=0.8); ax.set_xticks(xs); ax.set_xticklabels(labs)
    ax.set_ylabel('Mean contrast (AUC difference)'); ax.legend(frameon=False)
    clean(ax); panel(ax, 'C', 'Sign reversal of D − C and P − D')
    # D prevalence heterogeneity
    ax = axes[1, 1]
    # Read frozen source data or metrics from the project root.
    s = pd.read_csv(SD / 'FigEXP007_her2st_baselines_v01_source_data.csv')
    s = s[(s.record_type == 'section_covariate') & (s.covariate == 'boundary_prevalence_primary')]
    s = s.sort_values('section_id')
    cols = [COL['P'] if sid == 'H1' else COL['C'] for sid in s.section_id]
    ax.bar(s.section_id, s.value.to_numpy(), color=cols, width=0.68)
    ax.set_ylabel('Primary boundary prevalence'); ax.set_xlabel('Section')
    ax.text(0.04, 0.93, 'H1 low-prevalence outlier (8.5%)', transform=ax.transAxes, ha='left', color=COL['P'], fontsize=7.2)
    clean(ax); panel(ax, 'D', 'Boundary prevalence heterogeneity')
    fig.tight_layout()
    return save(fig, 'Fig3_her2st_v01')

# ---------------- Fig. 4: external cohorts + benchmark ----------------
def fig4():
    fig = plt.figure(figsize=(15.2, 8.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.18], hspace=0.42, wspace=0.30)
    # Read frozen source data or metrics from the project root.
    absv = pd.read_csv(M / 'EXP013_absolute_values_v01.csv')
    KEY = [('OSCC_Arora2023', 'primary'), ('CRC_CMS_Valdeolivas2024', 'primary'), ('BREAST_Wu2021', 'S2')]
    main = absv[[(r.cohort_id, r.label_set) in KEY and (r.cohort_id != 'BREAST_Wu2021' or r.panel == 'epithelial_primary')
                 for r in absv.itertuples()]].copy()
    main = main.set_index(['cohort_id', 'label_set']).loc[KEY].reset_index()
    main['cohort'] = ['OSCC primary\n(n=10)', 'CRC primary\n(n=6)', 'Breast S2\n(n=6)']
    # A patient-mean D/A/P/C with patient points
    ax = fig.add_subplot(gs[0, 0])
    # Read frozen source data or metrics from the project root.
    pm = pd.read_csv(M / 'EXP011_patient_metrics_v01.csv')
    pm = pm[(pm.q_source == 'q_aniso') & (pm.level == 'edge') & pm.edge_score.isin(['D_disagreement','A_affinity_expected','P_tumour_state','C_current_product'])]
    pm = pm[[(r.cohort_id, r.label_set) in KEY for r in pm.itertuples()]]
    for ci, row in main.reset_index(drop=True).iterrows():
        vals = [row.D_auc, row.A_auc, row.P_auc, row.C_auc]
        ax.plot([ci]*4, vals, color=COL['light'], lw=1.2, zorder=1)
    for k, s in enumerate(['D','A','P','C']):
        col = {'D':'D_auc','A':'A_auc','P':'P_auc','C':'C_auc'}[s]
        vals = [row[col] for _, row in main.iterrows()]
        ax.scatter(np.arange(len(main)) + (k-1.5)*0.08, vals, color=COL[s], marker=MARK[s], label=s, s=32, zorder=3)
    # patient points for D and P where available
    for ci, cid in enumerate(['OSCC_Arora2023','CRC_CMS_Valdeolivas2024','BREAST_Wu2021']):
        ls = 'primary' if cid != 'BREAST_Wu2021' else 'S2'
        sub = pm[(pm.cohort_id == cid) & (pm.label_set == ls)]
        for s, es in [('D','D_disagreement'), ('P','P_tumour_state')]:
            pv = sub[sub.edge_score == es].groupby('patient_id').auc.mean().to_numpy()
            jitter = -0.16 if s == 'D' else 0.16
            ax.scatter(np.full(len(pv), ci) + jitter, pv, color=COL[s], alpha=0.35, s=10, linewidths=0)
    ax.set_xticks(range(len(main))); ax.set_xticklabels(main.cohort)
    auc_ylim(ax, 0.4); ax.set_ylabel('Patient-mean edge ROC-AUC'); ax.legend(title='Construction', ncol=4, frameon=False)
    clean(ax); panel(ax, 'A', 'Patient-mean D/A/P/C; faint points = patients')
    # B prespecified contrasts and cross-cohort ranges
    ax = fig.add_subplot(gs[0, 1])
    # Read frozen source data or metrics from the project root.
    cr = pd.read_csv(M / 'EXP011_cross_cohort_ranges_v01.csv')
    cr = cr[(cr.label_set == 'primary') & (cr.metric == 'auc')]
    ct = pd.read_csv(M / 'EXP011_contrasts_v01.csv')
    ct = ct[[(r.cohort_id, r.label_set) in KEY and r.contrast in ('A-C','D-C','P-D','A-D') and r.metric == 'auc'
             for r in ct.itertuples()]]
    ct = ct[ct.cohort_id != 'BREAST_Wu2021']
    ys = []; labels = []; vals = []; los = []; his = []; cols = []
    for _, r in cr.iterrows():
        ys.append(len(labels)); labels.append(r.contrast + ' range (OSCC, CRC)')
        vals.append(0.5*(r.min_cohort_patient_mean + r.max_cohort_patient_mean))
        los.append(r.min_cohort_patient_mean); his.append(r.max_cohort_patient_mean); cols.append(COL['grey'])
    for _, r in ct.iterrows():
        ys.append(len(labels)); labels.append(f"{r.contrast} ({r.cohort_id.split('_')[0]}, n={r.n_patients})")
        # Patient-level percentile bootstrap with frozen seed and resample count.
        vals.append(r.patient_mean); los.append(r.bootstrap_ci_low); his.append(r.bootstrap_ci_high)
        cols.append(COL['A'] if r.n_patients < 8 else COL['D'])
    y = np.arange(len(labels))
    ax.errorbar(vals, y, xerr=[np.array(vals)-np.array(los), np.array(his)-np.array(vals)], fmt='none', ecolor=COL['grey'], capsize=2)
    for yi, v, c0 in zip(y, vals, cols): ax.scatter([v], [yi], color=c0, s=22, zorder=3)
    ax.axvline(0, color=COL['dark'], lw=0.8); ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.2)
    ax.invert_yaxis(); ax.set_xlabel('Patient-mean contrast (CI or cross-cohort range)')
    clean(ax, grid=False); panel(ax, 'B', 'Prespecified contrasts; blue n≥8, orange n<8 descriptive')
    # C aniso - iso by score
    ax = fig.add_subplot(gs[0, 2])
    # Read frozen source data or metrics from the project root.
    qs = pd.read_csv(M / 'EXP013_q_source_summary_v01.csv')
    qs = qs[[(r.cohort_id, r.label_set) in KEY and (r.cohort_id != 'BREAST_Wu2021' or r.panel == 'epithelial_primary')
             for r in qs.itertuples()]].set_index(['cohort_id','label_set']).loc[KEY].reset_index()
    x = np.arange(len(qs)); w = 0.19
    for k, s in enumerate(['D','A','P','C']):
        col = {'D':'q_aniso_minus_q_iso', 'A':'q_aniso_minus_q_iso', 'P':'q_aniso_minus_q_iso', 'C':'q_aniso_minus_q_iso'}[s]
        # per-score aniso-iso from patient metrics
        vals = []
        for _, r in qs.iterrows():
            es = {'D':'D_disagreement','A':'A_affinity_expected','P':'P_tumour_state','C':'C_current_product'}[s]
            sub = pm[(pm.cohort_id == r.cohort_id) & (pm.label_set == r.label_set) & (pm.edge_score == es)]
            a_ = sub[sub.q_source == 'q_aniso'].groupby('patient_id').auc.mean()
            i_ = sub[sub.q_source == 'q_iso'].groupby('patient_id').auc.mean()
            vals.append(float((a_ - i_).mean()))
        ax.bar(x + (k-1.5)*w, vals, w, color=COL[s], label=s)
    ax.axhline(0, color=COL['dark'], lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(main.cohort, fontsize=7)
    ax.set_ylabel('q_aniso − q_iso patient-mean AUC'); ax.legend(ncol=4, frameon=False, title='Score')
    clean(ax); panel(ax, 'C', 'Anisotropic coupling by score')
    # D gradient baselines vs constructions
    ax = fig.add_subplot(gs[1, 0])
    x = np.arange(len(main)); w = 0.13
    series = [('D','D_auc'), ('A','A_auc'), ('P','P_auc'), ('C','C_auc'), ('marker grad','marker_grad_auc'), ('m_field grad','m_field_grad_auc')]
    for k, (lab, coln) in enumerate(series):
        co = COL.get(lab, COL['dark'])
        mk = 'x' if 'grad' in lab else 'o'
        ax.scatter(x + (k-2.5)*w, [r[coln] for _, r in main.iterrows()], color=co, marker=mk, label=lab, s=30, zorder=3)
    ax.set_xticks(x); ax.set_xticklabels(main.cohort); auc_ylim(ax, 0.4)
    ax.set_ylabel('Patient-mean edge ROC-AUC'); ax.legend(ncol=3, frameon=False, fontsize=6.5)
    clean(ax); panel(ax, 'D', 'Gradient baselines vs D/A/P/C')
    # E benchmark K=4 with hard->soft connectors
    ax = fig.add_subplot(gs[1, 1:])
    # Read frozen source data or metrics from the project root.
    bm = pd.read_csv(SD / 'EXP016_Fig4_primary_source_data_v01.csv')
    bm4 = bm[bm.K == 4].copy()
    soft = pd.read_csv(M / 'EXP016_softd_summary_v01.csv')
    soft4 = soft[soft.K == 4].set_index('cohort_id').mean_auc.to_dict()
    cohorts = ['HER2ST', 'OSCC_Arora2023', 'CRC_CMS_Valdeolivas2024', 'BREAST_Wu2021']
    clab = {'HER2ST':'HER2ST\n(sections, n=8)', 'OSCC_Arora2023':'OSCC primary\n(patients, n=10)',
            'CRC_CMS_Valdeolivas2024':'CRC primary\n(patients, n=6)', 'BREAST_Wu2021':'Breast S2\n(patients, n=6)'}
    x = np.arange(len(cohorts)); w = 0.16
    for k, meth in enumerate(['BayesSpace', 'SpaGCN', 'GraphST']):
        vals = [bm4[(bm4.cohort_id == cid) & (bm4.method == meth)].mean_auc.iloc[0] for cid in cohorts]
        ax.scatter(x + (k-1)*w, vals, color=COL[meth], edgecolors=COL['dark'], linewidths=0.5, s=48, label=meth + ' hard', zorder=3)
    dref = [bm4[bm4.cohort_id == cid].comparator_mean_D.iloc[0] for cid in cohorts]
    bgref = [bm4[bm4.cohort_id == cid].comparator_mean_BG.iloc[0] for cid in cohorts]
    sref = [soft4[cid] for cid in cohorts]
    ax.scatter(x, dref, marker='*', color=COL['MarginMRF_D'], s=110, label='MarginMRF soft D', zorder=5)
    ax.scatter(x, bgref, marker='x', color=COL['best_gradient'], s=48, linewidths=1.5, label='Best gradient', zorder=4)
    sp = [bm4[(bm4.cohort_id == cid) & (bm4.method == 'SpaGCN')].mean_auc.iloc[0] for cid in cohorts]
    for xi, h, s in zip(x, sp, sref):
        ax.annotate('', xy=(xi + w, s), xytext=(xi, h),
                    arrowprops=dict(arrowstyle='->', color=COL['SpaGCN_soft_D'], lw=1.2, linestyle='-'))
    ax.scatter(x + w, sref, facecolors='white', edgecolors=COL['SpaGCN_soft_D'], linewidths=1.6, s=56,
               marker='o', label='SpaGCN soft D (open; hard→soft)', zorder=6)
    ax.set_xticks(x); ax.set_xticklabels([clab[c] for c in cohorts]); auc_ylim(ax, 0.4)
    ax.set_ylabel('Mean edge ROC-AUC (K = 4)'); ax.legend(ncol=3, frameon=False, fontsize=6.8)
    ax.text(0.01, 0.02, 'Matched-input, fixed-K benchmark of three published methods; hard-label vs soft-D asymmetry (hard AUC tie-limited); marker-informed q. No superiority claim.',
            transform=ax.transAxes, fontsize=6.6, va='bottom', bbox=dict(fc='white', ec='none', alpha=0.9))
    clean(ax); panel(ax, 'E', 'Benchmark K = 4: hard partitions, soft D and gradient references')
    fig.tight_layout()
    return save(fig, 'Fig4_external_benchmark_v01')

# ---------------- Fig. 5: candidate explanations ----------------
def fig5():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0))
    ax = axes[0, 0]
    # Read frozen source data or metrics from the project root.
    m = pd.read_csv(SD / 'FigEXP011_moderator_v01_source_data.csv')
    m = m[m.figure_panel == 'P_minus_D']
    for lab, sub in m.groupby('cohort_label'):
        ax.scatter(sub.x_marker_score_tumour_auc, sub.y_contrast_auc, label=lab, s=28, alpha=0.85)
    ax.axhline(0, color=COL['dark'], lw=0.8)
    ax.set_xlabel('Marker-score tumour AUC'); ax.set_ylabel('P − D contrast (AUC)')
    ax.legend(frameon=False, fontsize=6.8); clean(ax)
    panel(ax, 'A', 'Score-AUC moderator (22 patients, post hoc)')
    ax = axes[0, 1]
    # Read frozen source data or metrics from the project root.
    f = pd.read_csv(SD / 'FigEXP014_flip_surface_v01_source_data.csv')
    f = f[(f.figure_panel == 'P_minus_D') & (f.label_variant == 'truth_sign')]
    for lab, sub in f.groupby('score_snr_level'):
        sub = sub.sort_values('tau_um')
        co = {'high':COL['D'],'medium':COL['A'],'low':COL['P']}[lab]
        ax.plot(sub.tau_um, sub.mean_contrast_auc_across_geometries, marker='o', color=co, label=lab)
    ax.axhline(0, color=COL['dark'], lw=0.8); ax.set_xlabel('τ (µm)'); ax.set_ylabel('Mean P − D (truth-sign, Delaunay edges)')
    ax.legend(title='Score SNR', frameon=False); clean(ax)
    panel(ax, 'B', 'Truth-sign / SNR summary (360 datasets)')
    ax = axes[1, 0]
    # Read frozen source data or metrics from the project root.
    g = pd.read_csv(SD / 'FigEXP015_mismatch_dose_response_v01_source_data.csv')
    g = g[g.outcome == 'P_minus_D_auc']
    for (geo, ef), sub in g.groupby(['geometry', 'edge_fraction']):
        sub = sub.sort_values('delta_score_sd')
        ax.plot(sub.delta_score_sd, sub.mean_auc, marker='o', color=COL['grey'], alpha=0.55, linewidth=0.9)
    pooled = g.groupby('delta_score_sd').mean_auc.mean()
    ax.plot(pooled.index, pooled.values, color=COL['P'], lw=2.2, marker='s', label='Pooled mean over cells')
    ax.axhline(0, color=COL['dark'], lw=0.8)
    ax.text(0.03, 0.06, 'Prespecified gate failed: P − D never crossed zero', transform=ax.transAxes, color=COL['P'], fontsize=7.2)
    ax.set_xlabel('δ score SD (affinity mismatch)'); ax.set_ylabel('Mean P − D AUC contrast'); ax.legend(frameon=False)
    clean(ax); panel(ax, 'C', 'Affinity-mismatch dose response (240 datasets)')
    ax = axes[1, 1]
    # Read frozen source data or metrics from the project root.
    r = pd.read_csv(SD / 'FigEXP009_simulation_transportability_v01_source_data.csv')
    r = r[r.record_type == 'contrast_interaction']
    if r.empty: r = r[r.record_type == 'regime_edge_auc']
    piv = r[r.contrast == 'D_minus_C'].groupby('regime').value.mean().sort_values() if 'contrast' in r.columns and 'value' in r.columns else None
    if piv is not None and len(piv) > 0:
        ax.barh(piv.index, piv.values, color=[COL['D'] if v < 0 else COL['P'] for v in piv.values], height=0.7)
        ax.axvline(0, color=COL['dark'], lw=0.8); ax.set_xlabel('Mean D − C across strata')
        ax.tick_params(axis='y', labelsize=6.5)
    else:
        ax.text(0.5, 0.5, 'Regime landscape see Supplementary Table 1', ha='center', va='center', transform=ax.transAxes)
    clean(ax, grid=False); panel(ax, 'D', '13-regime transportability landscape')
    fig.tight_layout()
    return save(fig, 'Fig5_candidate_explanations_v01')

def main():
    outs = [fig1(), fig2(), fig3(), fig4(), fig5()]
    for a, b in outs: print('rendered', a.name, b.name)

if __name__ == '__main__':
    main()
