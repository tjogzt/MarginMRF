#!/usr/bin/env python3
# Purpose: Prepare marker robustness config (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Resolve EXP005 condition marker indices from fixed W and write the config."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from marginmrf import simulate_margin

OUT = ROOT / 'configs' / 'EXP005_config_v01.json'


def main():
    if OUT.exists():
        raise SystemExit(f'refusing to overwrite {OUT}')
    sim = simulate_margin(geometry='compact', tau_um=25, seed=0, fixed_loadings=True)
    W = sim['W']
    tumor8 = [int(x) for x in sim['tumor_marker_idx']]
    stromal8 = [int(x) for x in sim['stromal_marker_idx']]
    excluded = set(tumor8) | set(stromal8)
    top_contam = [int(i) for i in np.argsort(W[3] - W[0])[::-1] if int(i) not in excluded][:4]
    conditions = [
        {'condition': 'baseline', 'k_tumor': 8, 'k_stromal': 8, 'noise_scale': 0.0,
         'tumor_idx': tumor8, 'stromal_idx': stromal8, 'contamination_idx': [], 'removed_tumor_idx': []},
        {'condition': 'k2', 'k_tumor': 2, 'k_stromal': 2, 'noise_scale': 0.0,
         'tumor_idx': tumor8[:2], 'stromal_idx': stromal8[:2], 'contamination_idx': [], 'removed_tumor_idx': []},
        {'condition': 'k4', 'k_tumor': 4, 'k_stromal': 4, 'noise_scale': 0.0,
         'tumor_idx': tumor8[:4], 'stromal_idx': stromal8[:4], 'contamination_idx': [], 'removed_tumor_idx': []},
        {'condition': 'contam25', 'k_tumor': 8, 'k_stromal': 8, 'noise_scale': 0.0,
         'tumor_idx': tumor8[:6] + top_contam[:2], 'stromal_idx': stromal8,
         'contamination_idx': top_contam[:2], 'removed_tumor_idx': tumor8[6:]},
        {'condition': 'contam50', 'k_tumor': 8, 'k_stromal': 8, 'noise_scale': 0.0,
         'tumor_idx': tumor8[:4] + top_contam[:4], 'stromal_idx': stromal8,
         'contamination_idx': top_contam[:4], 'removed_tumor_idx': tumor8[4:]},
        {'condition': 'noise035', 'k_tumor': 8, 'k_stromal': 8, 'noise_scale': 0.35,
         'tumor_idx': tumor8, 'stromal_idx': stromal8, 'contamination_idx': [], 'removed_tumor_idx': []},
        {'condition': 'noise070', 'k_tumor': 8, 'k_stromal': 8, 'noise_scale': 0.70,
         'tumor_idx': tumor8, 'stromal_idx': stromal8, 'contamination_idx': [], 'removed_tumor_idx': []},
        {'condition': 'combined', 'k_tumor': 4, 'k_stromal': 4, 'noise_scale': 0.35,
         'tumor_idx': tumor8[:3] + top_contam[:1], 'stromal_idx': stromal8[:4],
         'contamination_idx': top_contam[:1], 'removed_tumor_idx': tumor8[3:4]},
    ]
    cfg = {
        'config_id': 'EXP005_config_v01',
        'experiment_id': 'EXP005_marker_robustness',
        'created': '2026-12-20',
        'runner': 'scripts/15_run_marker_noise_robustness.py',
        'spacing_um': 100.0,
        'extent_um': 1500.0,
        'geometries': ['compact', 'infiltrative', 'multifocal'],
        'tau_true_um': [25, 75, 150, 300],
        'seeds': list(range(10)),
        'models': ['anisotropic', 'isotropic'],
        'fixed_loadings': True,
        'fixed_loadings_seed': 20261219,
        'simulation': {'n_genes': 60, 'noise': 0.35},
        'model_params': {'n_domains': 4, 'beta0': 0.45, 'kappa': 1.5,
                         'lambda_couple': 0.6, 'n_iter': 40, 'knn_k': 6,
                         'kmeans_n_init': 10, 'n_components': 6},
        'profile_s_max_um': 800.0,
        'contour_band_abs_s_true_le_um': 500.0,
        'diagnostics': {'band_abs_m_field_lt': 0.35, 'min_band_nodes': 10,
                        'amplitude_percentiles': [2, 98]},
        'baseline_tumor_idx': tumor8,
        'baseline_stromal_idx': stromal8,
        'contamination_ranking': top_contam,
        'contamination_ranking_definition': 'top 4 genes by W[3]-W[0], excluding baseline tumor8 and stromal8',
        'contamination_replacement_rule': 'replace the weakest tumor markers (tail of the sorted baseline panel): contam25 last2, contam50 last4, combined last1 of top4',
        'conditions': conditions,
        'extra_noise_rng': {'seed_offset': 10000,
                            'seed_formula': '10000 + seed, one unit normal draw per geometry x tau x seed scenario',
                            'same_unit_draw_across_conditions': ['noise035', 'noise070', 'combined'],
                            'unit_draw': 'normal(0, 1), same X shape, scaled by condition noise_scale'},
        # Patient-level percentile bootstrap with frozen seed and resample count.
        'bootstrap': {'n_resamples': 10000, 'rng_seed': 0, 'ci_level': 0.95,
                      'ci_method': 'percentile', 'unit': 'paired_scenario',
                      'rng_scope': 'fresh default_rng(rng_seed) for each condition x aggregation group'},
        'n_fits': 1920,
        'inferential_status': 'descriptive_not_confirmatory',
        'figure': {'name': 'FigEXP005_marker_robustness_v01'},
    }
    OUT.write_text(json.dumps(cfg, indent=2) + '\n', encoding='utf-8')
    print('wrote', OUT)
    print('tumor8', tumor8)
    print('stromal8', stromal8)
    print('contamination_ranking', top_contam)
    for c in conditions:
        print(c['condition'], c['tumor_idx'], c['stromal_idx'], 'noise', c['noise_scale'])


if __name__ == '__main__':
    main()
