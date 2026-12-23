# Purpose: Audit figures and tables (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'TASK020 non-mutating audit: v03 micro-edits, figures, tables, legends, hashes.'
from __future__ import annotations
import csv, hashlib, json, re
from pathlib import Path
import pandas as pd
from PIL import Image
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
FIG = ROOT / 'results' / 'figures'
REP = ROOT / 'reports' / 'TASK020_figures_tables'
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
V02_SHA = '3de1ce95ef9d6c5412e89d777b848e462430ac1744ca65d0bcd5afd072f9ecce'

def clean_words(text):
    text = re.sub(r'<!--.*?-->', ' ', text, flags=re.S)
    text = re.sub(r'^#{1,6} .*$', ' ', text, flags=re.M)
    text = re.sub(r'[*_`>]', ' ', text)
    return len(text.split())

def sec(text, name):
    m = re.search(r'^## ' + re.escape(name) + r'\s*$', text, flags=re.M); assert m, name
    r = text[m.end():]; n = re.search(r'\n## ', r)
    return r[:n.start()] if n else r

def paragraphs(text):
    out = {}; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m: cur = m.group(1); out[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[cur] += (' ' if out[cur] else '') + ln.strip()
    return out

def main():
    assert hashlib.sha256((MAIN / 'manuscript_draft_v02.md').read_bytes()).hexdigest() == V02_SHA
    t = (MAIN / 'manuscript_draft_v03.md').read_text()
    # Read frozen source data or metrics from the project root.
    cm = pd.read_csv(MAIN / 'manuscript_claim_map_v03.csv', keep_default_na=False)
    ps = paragraphs(t)
    assert len(ps) == len(cm) == 67 and list(ps) == cm.sentence_or_paragraph_id.tolist()
    assert clean_words(sec(t, 'Abstract')) <= 300 and 900 <= clean_words(sec(t, 'Discussion')) <= 1200
    assert '### 3B.' not in t and 'Fig. 2C' not in t and 'Fig. 5D' in t
    assert '### 4. Matched-input' in t and '### 5. Candidate explanations' in t
    assert [p for p in ps if p.startswith('P-DISC-')] == [f'P-DISC-{i:02d}' for i in range(1, 11)]
    assert 'ranked below MarginMRF soft D' in ps['P-ABS-01']
    assert 'accepted evidence base' not in t.lower()
    assert all(x in ps['P-R2-03'] for x in ['0.6084', '0.6105', '0.6144', 'node-adjacency', 'grid4 edge truth', 'not the same estimand'])
    assert t.count('0.6233') == 2 and t.count('0.6888') == 2
    assert '0.6233' in ps['P-R4-03'] and '0.6233' in ps['P-DISC-09']
    assert '0.6888' in ps['P-R4-03'] and '0.6888' in ps['P-DISC-09']
    assert '0.5953' not in ps['P-DISC-05'] and '0.5953' not in ps['P-DISC-09']
    assert 'five elements' in ps['P-DISC-06'] and 'What would change the conclusion' in ps['P-DISC-07']
    assert len([s for s in re.split(r'(?<=[.])\s+', ps['P-R1-05'].strip()) if s.strip()]) == 2
    for pid, txt in ps.items():
        row = cm.loc[cm.sentence_or_paragraph_id == pid].iloc[0]
        toks = [m.group(0).rstrip('.,;:') for m in NUM.finditer(txt)]
        dedup = []
        for v in toks:
            if v not in dedup: dedup.append(v)
        listed = [] if row.exact_numbers_used == 'none' else [x.strip() for x in row.exact_numbers_used.split(';')]
        assert dedup == listed, pid
    # Read frozen source data or metrics from the project root.
    led = pd.concat([pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False),
                     pd.read_csv(MAIN / 'claim_evidence_ledger_addendum_v01.csv', keep_default_na=False)], ignore_index=True)
    cids = {x.strip() for s in cm.claim_ids for x in str(s).split(';') if x.strip()}
    assert not (cids - set(led.claim_id))
    fig_files = ['Fig1_conceptual_v01','Fig2_simulation_factorial_v01','Fig3_her2st_v01',
                 'Fig4_external_benchmark_v01','Fig5_candidate_explanations_v01']
    supp_files = ['SuppFig1_tau_bias_v01','SuppFig2_marker_noise_v01','SuppFig3_score_modes_v01',
                  'SuppFig4_benchmark_k2_ari_v01']
    for stem in fig_files:
        for ext in ('.pdf', '.png'):
            assert (FIG / 'main' / (stem + ext)).exists(), stem + ext
        im = Image.open(FIG / 'main' / (stem + '.png'))
        assert im.width >= 900 and im.height >= 300, (stem, im.size)
    for stem in supp_files:
        for ext in ('.pdf', '.png'):
            assert (FIG / 'supplementary' / (stem + ext)).exists(), stem + ext
    tabs = ['Table1_cohorts_v01','Table2_external_auc_contrasts_v01','SuppTable1_simulation_v01',
            'SuppTable2_external_all_v01','SuppTable3_tau_bias_v01','SuppTable4_robustness_v01',
            'SuppTable5_posthoc_v01','SuppTable6_benchmark_v01']
    for stem in tabs:
        c = MAIN / 'tables' / (stem + '.csv'); m = MAIN / 'tables' / (stem + '.md')
        assert c.exists() and m.exists(), stem
        body = '\n'.join(m.read_text().splitlines()[4:])
        assert '**' not in body and 'bold' not in body.lower(), stem
        # Read frozen source data or metrics from the project root.
        assert len(pd.read_csv(c)) > 0, stem
    lg = (MAIN / 'figure_legends_v01.md').read_text()
    blocks = re.findall(r'^## ((?:Supplementary )?Fig\. \d+)[^\n]*\n\n(.*?)(?=\n## |\Z)', lg, flags=re.M | re.S)
    assert len(blocks) == 9
    wc = {name: len(body.split()) for name, body in blocks}
    assert all(v <= 120 for v in wc.values()), wc
    bench = dict(blocks)['Fig. 4']
    assert all(x in bench for x in ['matched-input', 'fixed-K', 'tie-limited hard', 'marker-informed q'])
    out = {
      'task': 'TASK020_figures_tables', 'date': '2026-12-22',
      'word_counts': {'Abstract': clean_words(sec(t, 'Abstract')), 'Discussion': clean_words(sec(t, 'Discussion'))},
      'v03_paragraphs': len(ps), 'claim_map_rows': len(cm),
      'main_figures': len(fig_files), 'supplementary_figures': len(supp_files),
      'table_sets': len(tabs), 'legend_word_counts': wc,
      'v02_sha256_unchanged': True,
      'draft_v03_sha256': hashlib.sha256(t.encode()).hexdigest(),
      'claim_map_v03_sha256': hashlib.sha256((MAIN / 'manuscript_claim_map_v03.csv').read_bytes()).hexdigest(),
      'legends_sha256': hashlib.sha256(lg.encode()).hexdigest(),
    }
    REP.mkdir(parents=True, exist_ok=True)
    (REP / 'validation_summary_v01.json').write_text(json.dumps(out, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == '__main__': main()
