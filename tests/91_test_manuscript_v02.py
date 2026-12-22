#!/usr/bin/env python3
# Purpose: Test manuscript v02 (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Tests for TASK019 manuscript v02 integrating the benchmark and editorial corrections.'
from pathlib import Path
import hashlib
import json
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
REP = ROOT / 'reports' / 'TASK019_manuscript_v02'
MAP_COLS = ['draft_section','sentence_or_paragraph_id','claim_ids','literature_keys','exact_numbers_used','source_files']
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
V01_SHA = '65824c7fb8b6d314a3ad2855135b50da102baef121d024ea4b6b40fa926970df'

def draft(): return (MAIN / 'manuscript_draft_v02.md').read_text()
# Read frozen source data or metrics from the project root.
def cmap(): return pd.read_csv(MAIN / 'manuscript_claim_map_v02.csv', keep_default_na=False)
def led():
    return pd.concat([pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False),
                      # Read frozen source data or metrics from the project root.
                      pd.read_csv(MAIN / 'claim_evidence_ledger_addendum_v01.csv', keep_default_na=False)], ignore_index=True)

def clean_words(text):
    text = re.sub(r'<!--.*?-->', ' ', text, flags=re.S)
    text = re.sub(r'^#{1,6} .*$', ' ', text, flags=re.M)
    text = re.sub(r'[*_`>]', ' ', text)
    return len(text.split())

def sec(text, name):
    m = re.search(r'^## ' + re.escape(name) + r'\s*$', text, flags=re.M); assert m
    rest = text[m.end():]; n = re.search(r'\n## ', rest)
    return rest[:n.start()] if n else rest

def pars(text):
    out = {}; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m: cur = m.group(1); out[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[cur] += (' ' if out[cur] else '') + ln.strip()
    return out

def test_v01_draft_untouched():
    assert hashlib.sha256((MAIN / 'manuscript_draft_v01.md').read_bytes()).hexdigest() == V01_SHA

def test_word_counts_and_discussion_expansion():
    t = draft()
    assert clean_words(sec(t, 'Abstract')) <= 300
    assert clean_words(sec(t, 'Introduction')) <= 900
    assert 900 <= clean_words(sec(t, 'Discussion')) <= 1200
    assert clean_words(sec(t, 'Discussion')) > 490

def test_claim_map_covers_every_paragraph_and_number():
    t = draft(); cm = cmap(); ps = pars(t)
    assert list(cm.columns) == MAP_COLS
    assert len(ps) == len(cm) == 65 and list(ps) == cm.sentence_or_paragraph_id.tolist()
    cids = {x.strip() for s in cm.claim_ids for x in str(s).split(';') if x.strip()}
    assert not (cids - set(led().claim_id))
    bkeys = set(re.findall(r'^@(?:article|misc)\{([^,]+),', (MAIN / 'references_v02.bib').read_text(), flags=re.M))
    lkeys = {x.strip() for s in cm.literature_keys for x in str(s).split(';') if x.strip()}
    assert lkeys == bkeys and len(bkeys) == 25
    for pid, txt in ps.items():
        row = cm.loc[cm.sentence_or_paragraph_id == pid].iloc[0]
        toks = [m.group(0).rstrip('.,;:') for m in NUM.finditer(txt)]
        dedup = []
        for v in toks:
            if v not in dedup: dedup.append(v)
        listed = [] if row.exact_numbers_used == 'none' else [x.strip() for x in row.exact_numbers_used.split(';')]
        assert dedup == listed, pid

def test_no_internal_codes_or_paths_in_prose():
    t = re.sub(r'<!--.*?-->', '', draft(), flags=re.S)
    for pat in [r'\bTASK\d{3}\b', r'\bEXP\d{3}\b', r'docs/', r'configs/', r'results/', r'scripts/',
                r'\bwinner\b', 'state of the art', 'often treated as if interchangeable',
                'no published-method benchmark', r'U\[:,1:6\]']:
        assert not re.search(pat, t, flags=re.I), pat

def test_editorial_corrections_1_to_9():
    ps = pars(draft())
    assert 'q_aniso (mean-field Markov random field with anisotropic neighbour coupling)' in ps['P-ABS-01']
    assert 'D is posterior domain disagreement' in ps['P-ABS-01']
    assert 'OSCC primary and CRC primary only' in ps['P-ABS-01']
    assert 'noisy version of the true malignant field' in ps['P-ABS-01']
    assert 'noisy version of the true malignant field' in ps['P-R1-01']
    assert 'noisy version of the true malignant field' in ps['P-DISC-01']
    assert 'spots × genes expression matrix' in ps['P-METH-09']
    assert 'H=U[:, :6] * S[:6]' in ps['P-METH-09']
    assert 'divided by its standard deviation' in ps['P-METH-09']
    assert 'Alias-inclusive summaries' in ps['P-R3-01']
    assert 'Alias-inclusive 12-group and 16-row summaries' in ps['P-R3-04']
    bib = (MAIN / 'references_v02.bib').read_text()
    for key, rng in {'zhao2021bayesspace':'1375-1384','hu2021spagcn':'1342-1351',
                     'singhal2024banksy':'431-441','varrone2024cellcharter':'74-84',
                     'birk2025nichecompass':'897-909','wu2021breast':'1334-1347',
                     'besag1974mrf':'192-225','geman1984gibbs':'721-741','zhang2001hmrf':'45-57',
                     'jordan1999meanfield':'183-233','potts1952potts':'106-109'}.items():
        m = re.search(r'@\w+\{' + re.escape(key) + r',.*?\n\}', bib, flags=re.S)
        assert m and ('pages = {' + rng + '},') in m.group(0), key

def test_benchmark_integration_exact_values_and_narrative():
    t = draft(); ps = pars(t)
    assert '### 3B. Matched-input, fixed-K benchmark against three published spatial-domain methods' in t
    assert '### Published-method benchmark' in t
    for tok in ['228 fits', '227/228', '690:1', '23 of 24', '23/24', '+0.0464', '−0.0109', '+0.1037',
                '0.5914', '0.6233', '0.6105', '0.6496', '0.6888', '0.6031', '0.5362', '0.5721',
                '0.5735', '0.5596', '0.5953', '0.6565', '0.5305', '0.6037', '0.5025', '0.6457']:
        assert tok in t, tok
    assert 'No method is declared superior' in ps['P-R3B-03']
    assert 'three asymmetries' in ps['P-R3B-01'].lower()
    assert 'changing only the edge-score construction' in ps['P-R3B-03']
    assert 'Fig. 4E' in ps['P-R3B-02']
    assert 'Supplementary Fig. 4 shows K=2 cells, ARI and the undefined-AUC failure detail' in ps['P-METH-22']

def test_ci_discrepancy_resolved_to_run_report_value():
    t = draft()
    assert '+0.1037' in t and '+0.1137' not in t
    rep = (REP / 'validation_summary_v02.json').exists()
    assert rep

def test_crossref_query_log_and_placeholders():
    # Read frozen source data or metrics from the project root.
    log = pd.read_csv(REP / 'crossref_query_log_v01.csv')
    assert len(log) == 11 and (log.http_status == 200).all()
    assert (log.page_returned.str.contains(r'\d+-\d+')).all()
    t = draft()
    assert '[PLACEHOLDER:' in t and 'archive DOI' in t and 'code licence' in t
    assert 'Data and code availability' in t

def test_validation_receipt_matches_current_files():
    v = json.loads((REP / 'validation_summary_v02.json').read_text())
    assert v['draft_v02_sha256'] == hashlib.sha256(draft().encode()).hexdigest()
    assert v['claim_map_v02_sha256'] == hashlib.sha256((MAIN / 'manuscript_claim_map_v02.csv').read_bytes()).hexdigest()
    assert v['references_v02_sha256'] == hashlib.sha256((MAIN / 'references_v02.bib').read_bytes()).hexdigest()
    assert v['word_counts']['Abstract'] <= 300 and 900 <= v['word_counts']['Discussion'] <= 1200
