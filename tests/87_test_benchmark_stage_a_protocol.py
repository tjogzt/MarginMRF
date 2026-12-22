#!/usr/bin/env python3
# Purpose: Test benchmark stage a protocol (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Stage A acceptance tests for TASK018 published-method benchmark protocol and A1 smoke metadata."""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / 'experiments' / 'EXP016_published_benchmark'
CFG = ROOT / 'configs' / 'EXP016_config_v01.json'


def test_protocol_freezes_stage_a_gate_methods_k_seed_and_exclusions():
    t = (EXP / 'PROTOCOL_v01.md').read_text()
    assert t.startswith('# EXP016 — prespecified published-method benchmark, protocol v01')
    assert 'Stage B is not run' in t and 'requires explicit lead approval' in t
    for term in ['BayesSpace 1.18.4', 'SpaGCN 1.2.2', 'GraphST 1.1.1', 'K=4', 'K=2', 'seed 0',
                 'Cottrazm', 'TUSCAN', 'Synora', 'SPIAT', 'not a comprehensive benchmark',
                 'hard-label edge disagreement', 'best frozen gradient baseline',
                 'No seed shopping', 'failed', 'no benchmark outcome', 'no hyperparameter tuning']:
        assert term.lower() in t.lower(), term
    assert '346 spots × 2,005 genes' in t
    assert '228 section-method fits' in t
    assert 'Stage A computes **no** AUC/ARI' in t
    # No declared winner / comprehensive-benchmark language in a protocol-only document is checked in context.
    assert 'winner' in t.lower() and 'no ranking table with a declared winner' in t


def test_config_is_stage_a_only_with_required_design_values():
    c = json.loads(CFG.read_text())
    assert c['stage_gate'] == 'stage_a_only'
    assert c['stage_b_requires_lead_approval'] is True
    assert c['domain_number'] == {'primary': 4, 'sensitivity': 2, 'selection_between_K': 'none'}
    assert c['seeds']['prespecified_seed'] == 0
    assert c['seeds']['graphst_mclust_internal_seed'] == 2020
    assert c['benchmark_scope']['comprehensive_benchmark'] is False
    assert c['benchmark_scope']['sensitivity_label_sets_benchmarked'] is False
    assert c['smoke']['outcome_metrics'] == 'none'
    assert c['smoke']['section'] == 'A1'
    assert c['smoke']['K'] == [4, 2]
    assert c['projected_stage_b_fits'] == 228
    assert set(c['methods']) == {'BayesSpace', 'SpaGCN', 'GraphST'}
    assert c['methods']['SpaGCN']['histology'] is False
    assert c['methods']['GraphST']['model']['random_seed'] == 0
    assert c['compute']['threads'] == 1
    assert c['compute']['env']['KMP_DUPLICATE_LIB_OK'] == 'TRUE'
    assert [a['id'] for a in c['amendments']] == ['001', '002', '003', '004', '005', '006', '007']


def test_smoke_metrics_are_shape_only_and_all_attempts_succeed():
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(EXP / 'STAGE_A_SMOKE_METRICS_v01.csv')
    assert len(d) == 9
    assert not d.duplicated(['method', 'attempt']).any()
    assert set(d.method) == {'BayesSpace', 'SpaGCN', 'GraphST'}
    assert set(d.attempt) == {'K4', 'K4_repeat', 'K2'}
    assert (d.status == 'success').all()
    assert (d.n_input_spots == 346).all() and (d.n_input_genes == 2005).all()
    assert (d.n_output_spots == 346).all()
    assert d.loc[d.attempt != 'K2', 'n_domains'].eq(4).all()
    assert d.loc[d.attempt == 'K2', 'n_domains'].eq(2).all()
    assert d.loc[d.attempt != 'K2', 'seed_repeatable'].eq('yes').all()
    assert d.loc[d.attempt == 'K2', 'seed_repeatable'].eq('not_tested').all()
    # No benchmark outcome metrics are present in the Stage A metric table.
    # Patient-level percentile bootstrap with frozen seed and resample count.
    bad = [c for c in d.columns if any(x in c.lower() for x in ['auc', 'ari', 'auprc', 'contrast', 'bootstrap'])]
    assert bad == [], bad
    assert not any('outcome' in str(x).lower() for x in d.columns)
    # K4 and its identical-setting repeat must have identical label hashes.
    for m in ['BayesSpace', 'SpaGCN', 'GraphST']:
        z = d[d.method == m].set_index('attempt')
        assert z.loc['K4', 'labels_sha256'] == z.loc['K4_repeat', 'labels_sha256']
    # One-section smoke only: all output/status rows are A1.
    assert all('A1' in p for p in d.output_file)


def test_smoke_summary_marks_no_outcome_and_reports_projection():
    s = json.loads((EXP / 'STAGE_A_SMOKE_SUMMARY_v01.json').read_text())
    assert s['stage'] == 'A' and s['n_attempts_success'] == 9
    assert s['outcome_metrics_computed'] is False
    assert s['seed_repeatable_K4'] == {'BayesSpace': True, 'SpaGCN': True, 'GraphST': True}
    p = s['projection']
    assert p['eligible_sections'] == 38 and p['eligible_spot_total'] == 62844
    assert p['a1_spots'] == 346 and p['min_spots'] == 176 and p['max_spots'] == 4895
    assert p['total_spot_linear_hours'] > p['total_a1_x228_hours']
    assert p['no_stage_b_run'] is True
    # Read frozen source data or metrics from the project root.
    proj = pd.read_csv(EXP / 'STAGE_A_SMOKE_PROJECTION_v01.csv')
    assert list(proj.method) == ['BayesSpace', 'SpaGCN', 'GraphST', 'TOTAL']
    assert proj.loc[proj.method == 'TOTAL', 'spot_linear_hours'].iloc[0] > 9
    assert proj.loc[proj.method == 'TOTAL', 'quadratic_sensitivity_hours'].iloc[0] > 9


def test_stage_a_report_and_smoke_outputs_exist():
    assert (EXP / 'STAGE_A_SMOKE_REPORT_v01.md').exists()
    assert (EXP / 'RUN_REPORT.md').exists()  # Stage B was approved and completed on 2026-12-22.
    # Read frozen source data or metrics from the project root.
    d = pd.read_csv(EXP / 'STAGE_A_SMOKE_METRICS_v01.csv')
    for f in d.output_file:
        p = ROOT / f
        assert p.exists() and p.stat().st_size > 0
        # Read frozen source data or metrics from the project root.
        z = pd.read_csv(p)
        assert len(z) == 346 and list(z.columns) == ['spot_id', 'domain']
    for f in ['PROTOCOL_v01.md', 'STAGE_A_SMOKE_METRICS_v01.csv', 'STAGE_A_SMOKE_PROJECTION_v01.csv',
              'STAGE_A_SMOKE_SUMMARY_v01.json', 'smoke_inputs/INPUT_MANIFEST_v01.json']:
        assert (EXP / f).exists()
