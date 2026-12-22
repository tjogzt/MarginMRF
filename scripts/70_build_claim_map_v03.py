# Purpose: Build claim map v03 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Build manuscript_claim_map_v03.csv from v02 map with v03 anchor renumbering and exact numeric tokens.'
from __future__ import annotations
import csv, re
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
RENAME = {**{f'P-R3B-0{i}': f'P-R4-0{i}' for i in range(1, 4)},
          **{f'P-R4-0{i}': f'P-R5-0{i}' for i in range(1, 7)}}
SEC = {'ABS':'Abstract','INT':'Introduction','R1':'Results 1 — Factorial decomposition in aligned simulation',
       'R2':'Results 2 — Simulation ordering does not transport to HER2ST',
       'R3':'Results 3 — External cohorts',
       'R4':'Results 4 — Matched-input, fixed-K benchmark',
       'R5':'Results 5 — Candidate explanations', 'DISC':'Discussion', 'METH':'Methods',
       'AVAIL':'Data and code availability', 'LIM':'Limitations'}
EXTRA_MAP = {
  'P-R2-03': 'results/metrics/EXP007_her2st_baselines_summary.csv; results/metrics/EXP008_her2st_metrics.csv; results/figures/source_data/EXP016_Fig4_primary_source_data_v01.csv',
  'P-DISC-06': 'experiments/EXP016_published_benchmark/RUN_REPORT.md',
  'P-DISC-07': '',
}
COLS = ['draft_section','sentence_or_paragraph_id','claim_ids','literature_keys','exact_numbers_used','source_files']

def paragraphs(text):
    out = []; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m: cur = m.group(1); out.append([cur, '']); continue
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
    text = (MAIN / 'manuscript_draft_v03.md').read_text()
    paras = paragraphs(text)
    # Read frozen source data or metrics from the project root.
    cm2 = pd.read_csv(MAIN / 'manuscript_claim_map_v02.csv', keep_default_na=False)
    old = {RENAME.get(r.sentence_or_paragraph_id, r.sentence_or_paragraph_id): r for r in cm2.itertuples()}
    led = pd.concat([pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False),
                     # Read frozen source data or metrics from the project root.
                     pd.read_csv(MAIN / 'claim_evidence_ledger_addendum_v01.csv', keep_default_na=False)], ignore_index=True)
    smap = {r.claim_id: str(r.source_file) for r in led.itertuples()}
    rows = []
    for pid, txt in paras:
        kind = pid.split('-')[1]
        assert kind in SEC, pid
        r = old.get(pid)
        if r is not None:
            claims, lit = r.claim_ids, r.literature_keys
            files = set(str(r.source_files).split('; ')) - {''}
        else:
            assert pid in ('P-DISC-06', 'P-DISC-07'), pid
            claims = 'BASE-05; BASE-07; BASE-10; BASE-11' if pid == 'P-DISC-06' else 'WORD-07; WORD-02; ABS-09'
            lit = 'hu2021spagcn' if pid == 'P-DISC-06' else ''
            files = set()
        for c in [x.strip() for x in claims.split(';') if x.strip()]:
            assert c in smap, (pid, c)
            if c.startswith('BASE-'):
                for f in smap[c].split(';'):
                    f = f.strip()
                    if f: files.add(f)
        for f in EXTRA_MAP.get(pid, '').split(';'):
            f = f.strip()
            if f: files.add(f)
        if lit:
            files.add('docs/literature/related_work_audit_v01.csv')
            files.add('docs/literature/related_work_audit_v01.md')
        rows.append({'draft_section': SEC[kind], 'sentence_or_paragraph_id': pid,
                     'claim_ids': claims, 'literature_keys': lit,
                     'exact_numbers_used': nums(txt), 'source_files': '; '.join(sorted(files))})
    with (MAIN / 'manuscript_claim_map_v03.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    bib = (MAIN / 'references_v02.bib').read_text()
    bibkeys = set(re.findall(r'^@(?:article|misc)\{([^,]+),', bib, flags=re.M))
    all_lit = {x.strip() for r in rows for x in r['literature_keys'].split(';') if x.strip()}
    assert all_lit == bibkeys, (bibkeys - all_lit, all_lit - bibkeys)
    print('wrote', len(rows), 'claim-map rows; lit keys:', len(all_lit))

if __name__ == '__main__':
    main()
