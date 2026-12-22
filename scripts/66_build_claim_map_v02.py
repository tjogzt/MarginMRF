#!/usr/bin/env python3
# Purpose: Build claim map v02 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Build manuscript_claim_map_v02.csv: 1:1 paragraph coverage and exact numeric traceability.'
from __future__ import annotations
import csv, re
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
SEC = {'ABS':'Abstract','INT':'Introduction','R1':'Results 1 — Factorial decomposition in aligned simulation',
       'R2':'Results 2 — Simulation ordering does not transport to HER2ST',
       'R3':'Results 3 — External cohorts',
       'R3B':'Results 3B — Matched-input, fixed-K benchmark',
       'R4':'Results 4 — Candidate explanations', 'DISC':'Discussion', 'METH':'Methods',
       'AVAIL':'Data and code availability', 'LIM':'Limitations'}
NEW_CLAIMS = {
  'P-R3B-01': 'BASE-05; BASE-11',
  'P-R3B-02': 'BASE-05; BASE-06; BASE-07; BASE-08; BASE-09; BASE-11',
  'P-R3B-03': 'BASE-07; BASE-10; BASE-11',
  'P-DISC-05': 'BASE-05; BASE-07; BASE-10; BASE-11',
  'P-DISC-09': 'BASE-07; BASE-10',
  'P-DISC-08': 'BASE-05; BASE-11',
  'P-DISC-10': 'BASE-05; BASE-07; BASE-10',
  'P-METH-23': 'BASE-05; BASE-11',
  'P-LIM-02': 'BASE-05; BASE-11',
}
NEW_LIT = {
  'P-R3B-01': 'zhao2021bayesspace; hu2021spagcn; long2023graphst',
  'P-R3B-02': 'zhao2021bayesspace; hu2021spagcn; long2023graphst',
  'P-R3B-03': 'hu2021spagcn',
  'P-DISC-05': 'zhao2021bayesspace; hu2021spagcn; long2023graphst',
  'P-DISC-06': '',
  'P-DISC-07': '',
  'P-DISC-08': 'hu2021spagcn',
  'P-DISC-09': 'hu2021spagcn',
  'P-DISC-10': '',
  'P-METH-23': 'zhao2021bayesspace; hu2021spagcn; long2023graphst',
}
EXP16_FILES = ('experiments/EXP016_published_benchmark/RUN_REPORT.md',
               'results/metrics/EXP016_section_metrics_v01.csv',
               'results/metrics/EXP016_cell_summary_v01.csv',
               'results/metrics/EXP016_contrasts_v01.csv',
               'results/metrics/EXP016_softd_summary_v01.csv',
               'results/metrics/EXP016_softd_section_v01.csv',
               'results/metrics/EXP016_ari_summary_v01.csv',
               'results/figures/source_data/EXP016_Fig4_primary_source_data_v01.csv',
               'results/figures/source_data/EXP016_Fig4_secondary_source_data_v01.csv')
COLS = ['draft_section','sentence_or_paragraph_id','claim_ids','literature_keys','exact_numbers_used','source_files']

def paragraphs(text):
    out = []; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m:
            cur = m.group(1); out.append([cur, '']); continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[-1][1] += (' ' if out[-1][1] else '') + ln.strip()
    return out

def nums(text):
    a = []
    for m in NUM.finditer(text):
        v = m.group(0).rstrip('.,;:')
        if v not in a: a.append(v)
    return '; '.join(a) if a else 'none'

def main():
    text = (MAIN / 'manuscript_draft_v02.md').read_text()
    paras = paragraphs(text)
    # Read frozen source data or metrics from the project root.
    cm1 = pd.read_csv(MAIN / 'manuscript_claim_map_v01.csv', keep_default_na=False)
    led = pd.concat([pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False),
                     pd.read_csv(MAIN / 'claim_evidence_ledger_addendum_v01.csv', keep_default_na=False)],
                    ignore_index=True)
    smap = {r.claim_id: str(r.source_file) for r in led.itertuples()}
    old = {r.sentence_or_paragraph_id: r for r in cm1.itertuples()}
    bib = (MAIN / 'references_v02.bib').read_text()
    bibkeys = set(re.findall(r'^@(?:article|misc)\{([^,]+),', bib, flags=re.M))
    rows = []
    for pid, txt in paras:
        kind = pid.split('-')[1]
        assert kind in SEC, pid
        if pid in old:
            r = old[pid]
            claims = r.claim_ids
            lit = r.literature_keys
            files = set(str(r.source_files).split('; ')) - {''}
        else:
            claims = NEW_CLAIMS.get(pid, '')
            lit = NEW_LIT.get(pid, '')
            files = set()
        if pid in NEW_CLAIMS:
            claims = NEW_CLAIMS[pid]
        if pid in NEW_LIT:
            lit = NEW_LIT[pid]
        for c in [x.strip() for x in claims.split(';') if x.strip()]:
            assert c in smap, (pid, c)
            if c.startswith('BASE-'):
                for f in smap[c].split(';'):
                    f = f.strip()
                    if f: files.add(f)
        if 'BASE-' in claims:
            files.update(EXP16_FILES)
        if lit:
            for k in [x.strip() for x in lit.split(';') if x.strip()]:
                assert k in bibkeys, (pid, k)
            files.add('docs/literature/related_work_audit_v01.csv')
            files.add('docs/literature/related_work_audit_v01.md')
        rows.append({'draft_section': SEC[kind], 'sentence_or_paragraph_id': pid,
                     'claim_ids': claims, 'literature_keys': lit,
                     'exact_numbers_used': nums(txt), 'source_files': '; '.join(sorted(files))})
    with (MAIN / 'manuscript_claim_map_v02.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    all_lit = {x.strip() for r in rows for x in r['literature_keys'].split(';') if x.strip()}
    assert all_lit == bibkeys, (bibkeys - all_lit, all_lit - bibkeys)
    print('wrote', len(rows), 'claim-map rows; lit keys:', len(all_lit))

if __name__ == '__main__':
    main()
