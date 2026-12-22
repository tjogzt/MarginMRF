# Purpose: Figure style helpers (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Shared colourblind-safe style and export helpers for TASK020 figures.'
from __future__ import annotations
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'results' / 'figures' / 'main'
SUPP = ROOT / 'results' / 'figures' / 'supplementary'
MAIN.mkdir(parents=True, exist_ok=True)
SUPP.mkdir(parents=True, exist_ok=True)

# Okabe-Ito colourblind-safe palette; D/A/P/C colours are fixed across Figs 2-4.
COL = {
  'D': '#0072B2', 'A': '#E69F00', 'P': '#D55E00', 'C': '#009E73',
  'q_iso': '#999999', 'q_init': '#CC79A7',
  'BayesSpace': '#56B4E9', 'SpaGCN': '#F0E442', 'GraphST': '#CC79A7',
  'MarginMRF_D': '#0072B2', 'best_gradient': '#000000', 'SpaGCN_soft_D': '#009E73',
  'grey': '#666666', 'light': '#DDDDDD', 'dark': '#222222',
}
MARK = {'D':'o','A':'s','P':'^','C':'D'}
plt.rcParams.update({
  'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.titlesize': 9,
  'axes.labelsize': 8, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
  'legend.fontsize': 7, 'axes.linewidth': 0.8, 'figure.dpi': 120,
  'svg.fonttype': 'none', 'pdf.fonttype': 42,
})

def save(fig, stem, supplementary=False):
    out = (SUPP if supplementary else MAIN) / stem
    fig.savefig(out.with_suffix('.pdf'), bbox_inches='tight')
    fig.savefig(out.with_suffix('.png'), bbox_inches='tight', dpi=300)
    plt.close(fig)
    return out.with_suffix('.pdf'), out.with_suffix('.png')

def panel(ax, letter, title=''):
    ax.text(-0.06, 1.08, letter, transform=ax.transAxes, fontsize=11,
            fontweight='bold', va='top', ha='left')
    if title: ax.set_title(title, loc='left', pad=6)

def clean(ax, grid=True):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    if grid: ax.grid(axis='y', color='#EEEEEE', linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)

def auc_ylim(ax, lo=0.4):
    ax.set_ylim(lo, 1.0)
