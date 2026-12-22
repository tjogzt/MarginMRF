# Purpose: Append manifest figures v01 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Append TASK020 files to OUTPUT_MANIFEST.csv without rewriting any existing rows.'
from __future__ import annotations
import csv, hashlib, io
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'results' / 'OUTPUT_MANIFEST.csv'
EXPERIMENT = 'TASK020_figures_tables'
CONFIG = 'docs/tasks/TASK020_figures_tables.md'
DATE = '2026-12-22'
MAIN_FIGS = ['Fig1_conceptual_v01','Fig2_simulation_factorial_v01','Fig3_her2st_v01',
             'Fig4_external_benchmark_v01','Fig5_candidate_explanations_v01']
SUPP_FIGS = ['SuppFig1_tau_bias_v01','SuppFig2_marker_noise_v01','SuppFig3_score_modes_v01',
             'SuppFig4_benchmark_k2_ari_v01']
TABS = ['Table1_cohorts_v01','Table2_external_auc_contrasts_v01','SuppTable1_simulation_v01',
        'SuppTable2_external_all_v01','SuppTable3_tau_bias_v01','SuppTable4_robustness_v01',
        'SuppTable5_posthoc_v01','SuppTable6_benchmark_v01']

def files():
    out = []
    for s in MAIN_FIGS:
        for ext in ('.pdf','.png'): out.append([f'results/figures/main/{s}{ext}', 'scripts/71_render_main_figures.py'])
    for s in SUPP_FIGS:
        for ext in ('.pdf','.png'): out.append([f'results/figures/supplementary/{s}{ext}', 'scripts/72_render_supplementary_figures.py'])
    for s in TABS:
        for ext in ('.csv','.md'): out.append([f'manuscript/main/tables/{s}{ext}', 'scripts/73_build_publication_tables.py'])
    out += [
      ['manuscript/main/figure_legends_v01.md','TASK020_audit'],
      ['manuscript/main/manuscript_draft_v03.md','scripts/69_build_draft_v03.py'],
      ['manuscript/main/manuscript_claim_map_v03.csv','scripts/70_build_claim_map_v03.py'],
      ['reports/TASK020_figures_tables/v03_edits.json','TASK020_audit'],
      ['docs/tasks/TASK020_REPORT.md','TASK020_audit'],
      ['reports/TASK020_figures_tables/validation_summary_v01.json','scripts/74_audit_figures_and_tables.py'],
      ['reports/TASK020_figures_tables/pytest_stdout_v01.txt','TASK020_audit'],
      ['reports/TASK020_figures_tables/pytest_stderr_v01.txt','TASK020_audit'],
      ['scripts/77_figure_style_helpers.py','TASK020_audit'],
      ['scripts/69_build_draft_v03.py','TASK020_audit'],
      ['scripts/70_build_claim_map_v03.py','TASK020_audit'],
      ['scripts/71_render_main_figures.py','TASK020_audit'],
      ['scripts/72_render_supplementary_figures.py','TASK020_audit'],
      ['scripts/73_build_publication_tables.py','TASK020_audit'],
      ['scripts/74_audit_figures_and_tables.py','TASK020_audit'],
      ['scripts/75_append_manifest_figures_v01.py','TASK020_audit'],
      ['tests/92_test_figures_and_tables.py','TASK020_audit'],
    ]
    return out

def main():
    raw = MANIFEST.read_bytes(); lines = raw.splitlines(keepends=True)
    had = len(lines) - 1
    assert raw.endswith(b'\n')
    assert lines[0].decode().strip() == 'file,sha256,experiment,producing_script,config,recorded_date,status'
    existing = {next(csv.reader([ln.decode()]))[0] for ln in lines[1:]}
    new = []
    for f, ps in files():
        p = ROOT / f; assert p.exists(), f
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if f in existing: continue
        buf = io.StringIO(); w = csv.writer(buf, lineterminator='\n')
        w.writerow([f, h, EXPERIMENT, ps, CONFIG, DATE, 'original'])
        new.append(buf.getvalue())
    if new:
        with MANIFEST.open('ab') as fh: fh.write(''.join(new).encode())
    print('appended', len(new), 'rows; manifest rows now', had + len(new))

if __name__ == '__main__': main()
