#!/usr/bin/env python3
# Purpose: Audit draft v02 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'TASK019 non-mutating v02 audit: word limits, claim-map coverage, corrections, hashes.'
from __future__ import annotations
import csv, hashlib, json, re
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
REP = ROOT / 'reports' / 'TASK019_manuscript_v02'
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')

def clean_words(text):
    text = re.sub(r'<!--.*?-->', ' ', text, flags=re.S)
    text = re.sub(r'^#{1,6} .*$', ' ', text, flags=re.M)
    text = re.sub(r'[*_`>]', ' ', text)
    return len(text.split())

def section_text(text, name):
    m = re.search(r'^## ' + re.escape(name) + r'\s*$', text, flags=re.M)
    assert m, name
    rest = text[m.end():]
    n = re.search(r'\n## ', rest)
    return rest[:n.start()] if n else rest

def paragraphs(text):
    out = {}; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m:
            cur = m.group(1); assert cur not in out; out[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[cur] += (' ' if out[cur] else '') + ln.strip()
    return out

def num_tokens(text):
    vals = []
    for m in NUM.finditer(text):
        v = m.group(0).rstrip('.,;:')
        if v not in vals: vals.append(v)
    return vals

def main():
    draft = (MAIN / 'manuscript_draft_v02.md').read_text()
    # Read frozen source data or metrics from the project root.
    cm = pd.read_csv(MAIN / 'manuscript_claim_map_v02.csv', keep_default_na=False)
    led = pd.concat([pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False),
                     pd.read_csv(MAIN / 'claim_evidence_ledger_addendum_v01.csv', keep_default_na=False)],
                    ignore_index=True)
    bib = (MAIN / 'references_v02.bib').read_text()
    bibkeys = re.findall(r'^@(?:article|misc)\{([^,]+),', bib, flags=re.M)
    paras = paragraphs(draft)
    wc = {h: clean_words(section_text(draft, h)) for h in ['Abstract','Introduction','Discussion']}
    assert wc['Abstract'] <= 300, wc
    assert wc['Introduction'] <= 900, wc
    assert 900 <= wc['Discussion'] <= 1200, wc
    assert len(paras) == len(cm) == 65 and list(paras) == cm.sentence_or_paragraph_id.tolist()
    assert cm.sentence_or_paragraph_id.is_unique
    ledger_ids = set(led.claim_id)
    cmap_ids = {x.strip() for s in cm.claim_ids for x in str(s).split(';') if x.strip()}
    bad_claims = sorted(cmap_ids - ledger_ids)
    assert not bad_claims, bad_claims
    lit_keys = {x.strip() for s in cm.literature_keys for x in str(s).split(';') if x.strip()}
    assert set(bibkeys) == lit_keys, (set(bibkeys) - lit_keys, lit_keys - set(bibkeys))
    num_mismatch = []
    for pid, txt in paras.items():
        row = cm.loc[cm.sentence_or_paragraph_id == pid].iloc[0]
        toks = num_tokens(txt)
        listed = [] if row.exact_numbers_used == 'none' else [x.strip() for x in row.exact_numbers_used.split(';')]
        if toks != listed: num_mismatch.append([pid, toks, listed])
    assert not num_mismatch, num_mismatch[:3]
    outcome_sections = ['Abstract'] + [x for x in cm.draft_section.unique() if x.startswith('Results')] + ['Discussion']
    unstable = []
    for _, r in cm.iterrows():
        if r.draft_section not in outcome_sections: continue
        if r.exact_numbers_used != 'none' and not r.claim_ids and not r.literature_keys: unstable.append(r.sentence_or_paragraph_id)
    assert not unstable, unstable
    numeric_without_claim = cm.loc[(cm.draft_section.isin(outcome_sections)) & (cm.exact_numbers_used != 'none') & (cm.claim_ids == '')].sentence_or_paragraph_id.tolist()
    numeric_without_claim_literature_only = [p for p in numeric_without_claim if cm.loc[cm.sentence_or_paragraph_id == p, 'literature_keys'].iloc[0].strip()]
    numeric_without_claim_empirical = [p for p in numeric_without_claim if p not in numeric_without_claim_literature_only]
    assert not numeric_without_claim_empirical, numeric_without_claim_empirical
    no_comments = re.sub(r'<!--.*?-->', '', draft, flags=re.S)
    claim_pat = re.compile(r'\b(?:ANISO|ABS|CBEST|BASE|HER|SIM|TAU|SCORE|PANEL|TRANSPORT|MOD|EXP14|EXP15|POSTHOC|QINIT|WORD)-\d+\b')
    assert not claim_pat.findall(no_comments)
    banned = [r'\bTASK\d{3}\b', r'\bEXP\d{3}\b', r'docs/', r'configs/', r'results/', r'scripts/',
              'often treated as if interchangeable', 'no published-method benchmark', 'state of the art',
              'winner', 'determines', r'U\[:,1:6\]']
    banned_hits = {b: len(re.findall(b, no_comments, flags=re.I)) for b in banned}
    assert all(v == 0 for v in banned_hits.values()), banned_hits
    # Mandatory corrections
    assert 'q_aniso (mean-field Markov random field with anisotropic neighbour coupling)' in paras['P-ABS-01']
    assert 'D is posterior domain disagreement' in paras['P-ABS-01']
    assert 'OSCC primary and CRC primary only' in paras['P-ABS-01']
    assert 'noisy version of the true malignant field' in paras['P-ABS-01']
    assert 'noisy version of the true malignant field' in paras['P-R1-01']
    assert 'noisy true field in simulation versus marker score here' in paras['P-R2-01']
    assert 'noisy version of the true malignant field' in paras['P-DISC-01']
    assert 'spots × genes expression matrix' in paras['P-METH-09']
    assert 'H=U[:, :6] * S[:6]' in paras['P-METH-09']
    assert 'divided by its standard deviation' in paras['P-METH-09']
    assert 'Alias-inclusive summaries' in paras['P-R3-01']
    assert 'Alias-inclusive 12-group and 16-row summaries' in paras['P-R3-04']
    assert 'Supplementary Fig. 4 shows K=2 cells, ARI and the undefined-AUC failure detail' in paras['P-METH-22']
    assert '23 of 24' in paras['P-R3B-02'] and '23/24' in paras['P-R3B-03']
    for tok in ['+0.1037', '−0.0109', '+0.0464', '690:1', '228 fits', '0.6233', '0.6888', '0.5721', '0.5953', '0.5914', '0.6496', '0.5362', '0.5596', '0.6105', '0.6031', '0.5735', '0.6565']:
        assert tok in draft, tok
    for key, rng in {'zhao2021bayesspace':'1375-1384','hu2021spagcn':'1342-1351','singhal2024banksy':'431-441',
                     'varrone2024cellcharter':'74-84','birk2025nichecompass':'897-909','wu2021breast':'1334-1347',
                     'besag1974mrf':'192-225','geman1984gibbs':'721-741','zhang2001hmrf':'45-57',
                     'jordan1999meanfield':'183-233','potts1952potts':'106-109'}.items():
        m = re.search(r'@\w+\{' + re.escape(key) + r',.*?\n\}', bib, flags=re.S)
        assert m and ('pages = {' + rng + '},') in m.group(0), key
    protected = {
      'manuscript/main/manuscript_draft_v01.md':'65824c7fb8b6d314a3ad2855135b50da102baef121d024ea4b6b40fa926970df',
      'manuscript/main/claim_evidence_ledger_v01.csv':'efd146fbda7f09904a1363e7d8ef33c16318d1f7cdeb34aa19a4b35fcb52e5e9',
      'manuscript/main/manuscript_architecture_v01.md':'37ba59730c7dfa57b37be623d5dd247abbe4eada804798fc03a0b8b72d60986b',
      'manuscript/main/figure_table_plan_v01.csv':'0a8d886e8bfc4629f55fe838721c303d19f686992658433b4571bed1c3612912',
      'manuscript/main/reviewer_attack_audit_v01.md':'3c08d046665bd6ecd8ec2a01604ae407406cfef2dcb44b57b796eb81abf441e1',
      'manuscript/main/methods_provenance_checklist_v01.csv':'74c11884998128210b920967b73d913d6bde6ae3c7597d886f71de17f9b3d80e',
      'manuscript/main/manuscript_outline.md':'da1bb78681c6a904641247e60f4a657f699d9928c32033c2131e0e47b85b7efc',
      'docs/reviewer_attack_log.md':'523dd48d3a9b61af3d9184205c71499d4bd9dc052e2e1a628791027501c13cd3'}
    pbad = [f for f, h in protected.items() if hashlib.sha256((ROOT / f).read_bytes()).hexdigest() != h]
    assert not pbad, pbad
    all_wc = {h: clean_words(section_text(draft, h)) for h in ['Abstract','Introduction','Results','Discussion','Methods','Data and code availability','Limitations']}
    out = {
      'task': 'TASK019_manuscript_v02', 'date': '2026-12-22',
      'word_counts': wc, 'word_counts_all_sections': all_wc,
      'word_caps': {'Abstract': 300, 'Introduction': 900, 'Discussion': 1200},
      'paragraphs': len(paras), 'claim_map_rows': len(cm),
      'claim_ids_in_map': len(cmap_ids), 'ledger_claims': len(ledger_ids),
      'literature_keys_in_map': len(lit_keys), 'bib_entries': len(bibkeys),
      'numeric_paragraphs': int((cm.exact_numbers_used != 'none').sum()),
      'unknown_claim_ids': bad_claims, 'banned_term_hits': banned_hits,
      'v01_draft_sha256_unchanged': True,
      'draft_v02_sha256': hashlib.sha256(draft.encode()).hexdigest(),
      'claim_map_v02_sha256': hashlib.sha256((MAIN / 'manuscript_claim_map_v02.csv').read_bytes()).hexdigest(),
      'references_v02_sha256': hashlib.sha256(bib.encode()).hexdigest(),
    }
    REP.mkdir(parents=True, exist_ok=True)
    (REP / 'validation_summary_v02.json').write_text(json.dumps(out, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == '__main__':
    main()
