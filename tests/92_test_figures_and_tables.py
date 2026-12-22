# Purpose: Test figures and tables (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Tests for TASK020 figures, tables, legends and manuscript v03 micro-edits.'
from pathlib import Path
import hashlib, json, re
import pandas as pd
from PIL import Image
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
FIG = ROOT / 'results' / 'figures'
REP = ROOT / 'reports' / 'TASK020_figures_tables'
V02_SHA = '2f8277904d086c7324d25ad147b9fcbd385e613e277da862952e48a2cf0bf506'

def draft(): return (MAIN / 'manuscript_draft_v03.md').read_text()
# Read frozen source data or metrics from the project root.
def cmap(): return pd.read_csv(MAIN / 'manuscript_claim_map_v03.csv', keep_default_na=False)
def clean_words(s):
    s = re.sub(r'<!--.*?-->', ' ', s, flags=re.S)
    s = re.sub(r'^#{1,6} .*$', ' ', s, flags=re.M)
    return len(re.sub(r'[*_`>]', ' ', s).split())
def sec(t, n):
    m = re.search(r'^## ' + re.escape(n) + r'\s*$', t, flags=re.M); assert m
    r = t[m.end():]; x = re.search(r'\n## ', r); return r[:x.start()] if x else r

def test_v02_untouched_and_v03_word_counts():
    assert hashlib.sha256((MAIN / 'manuscript_draft_v02.md').read_bytes()).hexdigest() == V02_SHA
    t = draft()
    assert clean_words(sec(t, 'Abstract')) <= 300
    assert 900 <= clean_words(sec(t, 'Discussion')) <= 1200

def test_results_renumbering_and_fig_callout_reconciliation():
    t = draft()
    assert '### 3B.' not in t and '### 4. Matched-input' in t and '### 5. Candidate explanations' in t
    assert 'Fig. 2C' not in t and 'Fig. 5D' in t
    assert 'ranked below MarginMRF soft D' in sec(t, 'Abstract')
    assert 'accepted evidence base' not in t.lower()

def test_discussion_anchor_sequence_and_deduplication():
    t = draft()
    ids = re.findall(r'^<!-- (P-DISC-\d+) -->', t, flags=re.M)
    assert ids == [f'P-DISC-{i:02d}' for i in range(1, 11)]
    assert t.count('0.6233') == 2 and t.count('0.6888') == 2
    assert 'five elements' in t and 'What would change the conclusion' in t
    p1 = '\n'.join(ln for ln in t.split('<!-- P-R1-05 -->')[1].split('<!--')[0].splitlines() if not ln.startswith('#')).strip()
    assert len([s for s in re.split(r'(?<=[.])\s+', p1) if s.strip()]) == 2

def test_three_her2st_d_numbers_clarified_in_one_place():
    t = draft()
    p = t.split('<!-- P-R2-03 -->')[1].split('<!--')[0]
    for tok in ['0.6084', '0.6105', '0.6144', 'node-adjacency', 'grid4 edge truth', 'not the same estimand']:
        assert tok in p, tok
    assert 'Results section 4' in p

def test_v03_claim_map_numeric_traceability():
    t = draft(); cm = cmap(); ps = {}; cur = None
    for ln in t.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m: cur = m.group(1); ps[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'): ps[cur] += (' ' if ps[cur] else '') + ln.strip()
    assert len(ps) == len(cm) == 67 and list(ps) == cm.sentence_or_paragraph_id.tolist()
    num = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
    for pid, txt in ps.items():
        row = cm.loc[cm.sentence_or_paragraph_id == pid].iloc[0]
        toks = []
        for m in num.finditer(txt):
            v = m.group(0).rstrip('.,;:')
            if v not in toks: toks.append(v)
        listed = [] if row.exact_numbers_used == 'none' else [x.strip() for x in row.exact_numbers_used.split(';')]
        assert toks == listed, pid

def test_main_and_supplementary_figures_pdf_png():
    stems = ['Fig1_conceptual_v01','Fig2_simulation_factorial_v01','Fig3_her2st_v01',
             'Fig4_external_benchmark_v01','Fig5_candidate_explanations_v01']
    for s in stems:
        assert (FIG / 'main' / (s + '.pdf')).exists() and (FIG / 'main' / (s + '.png')).exists()
        im = Image.open(FIG / 'main' / (s + '.png'))
        assert im.width >= 900 and im.height >= 300
    for s in ['SuppFig1_tau_bias_v01','SuppFig2_marker_noise_v01','SuppFig3_score_modes_v01',
              'SuppFig4_benchmark_k2_ari_v01']:
        assert (FIG / 'supplementary' / (s + '.pdf')).exists() and (FIG / 'supplementary' / (s + '.png')).exists()

def test_tables_csv_and_markdown_without_max_bolding():
    stems = ['Table1_cohorts_v01','Table2_external_auc_contrasts_v01','SuppTable1_simulation_v01',
             'SuppTable2_external_all_v01','SuppTable3_tau_bias_v01','SuppTable4_robustness_v01',
             'SuppTable5_posthoc_v01','SuppTable6_benchmark_v01']
    for s in stems:
        c = MAIN / 'tables' / (s + '.csv'); m = MAIN / 'tables' / (s + '.md')
        # Read frozen source data or metrics from the project root.
        assert c.exists() and m.exists() and len(pd.read_csv(c)) > 0
        assert '**' not in '\n'.join(m.read_text().splitlines()[4:])

def test_legends_word_limit_and_benchmark_asymmetries():
    lg = (MAIN / 'figure_legends_v01.md').read_text()
    blocks = re.findall(r'^## ((?:Supplementary )?Fig\. \d+)[^\n]*\n\n(.*?)(?=\n## |\Z)', lg, flags=re.M | re.S)
    assert len(blocks) == 9 and all(len(b.split()) <= 120 for _, b in blocks)
    b4 = dict(blocks)['Fig. 4']
    for tok in ['matched-input', 'fixed-K', 'tie-limited hard', 'marker-informed q']: assert tok in b4

def test_benchmark_values_match_source_data():
    # Read frozen source data or metrics from the project root.
    bm = pd.read_csv(FIG / 'source_data' / 'EXP016_Fig4_primary_source_data_v01.csv')
    soft = pd.read_csv(ROOT / 'results' / 'metrics' / 'EXP016_softd_summary_v01.csv')
    t = draft()
    for val in [bm[(bm.cohort_id == 'CRC_CMS_Valdeolivas2024') & (bm.K == 4) & (bm.method == 'SpaGCN')].mean_diff_D.iloc[0],
                # Patient-level percentile bootstrap with frozen seed and resample count.
                bm[(bm.cohort_id == 'CRC_CMS_Valdeolivas2024') & (bm.K == 4) & (bm.method == 'SpaGCN')].bootstrap_ci_high_D.iloc[0]]:
        assert f'{val:+.4f}' in t
    for val in soft[(soft.K == 4) & (soft.cohort_id == 'HER2ST')].mean_auc:
        assert f'{val:.4f}' in t

def test_validation_receipt_matches_current_files():
    v = json.loads((REP / 'validation_summary_v01.json').read_text())
    assert v['draft_v03_sha256'] == hashlib.sha256(draft().encode()).hexdigest()
    assert v['claim_map_v03_sha256'] == hashlib.sha256((MAIN / 'manuscript_claim_map_v03.csv').read_bytes()).hexdigest()
    assert v['legends_sha256'] == hashlib.sha256((MAIN / 'figure_legends_v01.md').read_bytes()).hexdigest()
