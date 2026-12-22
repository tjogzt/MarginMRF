#!/usr/bin/env python3
# Purpose: Build references v02 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Build references_v02.bib from v01 with primary-record page ranges (Crossref).'
from __future__ import annotations
import json, shutil
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
REP = ROOT / 'reports' / 'TASK019_manuscript_v02'
PAGES = {
  'zhao2021bayesspace': '1375-1384',
  'hu2021spagcn': '1342-1351',
  'singhal2024banksy': '431-441',
  'varrone2024cellcharter': '74-84',
  'birk2025nichecompass': '897-909',
  'wu2021breast': '1334-1347',
  'besag1974mrf': '192-225',
  'geman1984gibbs': '721-741',
  'zhang2001hmrf': '45-57',
  'jordan1999meanfield': '183-233',
  'potts1952potts': '106-109',
}
def main():
    src = (MAIN / 'references_v01.bib').read_text()
    out = []
    cur = None
    changed = []
    for ln in src.splitlines():
        if ln.startswith('@'):
            cur = ln.split('{', 1)[1].rstrip(',').strip()
        if cur in PAGES and ln.strip().startswith('pages = {'):
            old = ln.strip()
            ln = '  pages = {' + PAGES[cur] + '},'
            changed.append((cur, old, ln.strip()))
        out.append(ln)
    assert len(changed) == len(PAGES), (len(changed), len(PAGES))
    (MAIN / 'references_v02.bib').write_text('\n'.join(out).rstrip() + '\n')
    # Crossref query log captured via the system HTTP proxy on 2026-12-22.
    log = shutil.copy('/tmp/cr/crossref_query_log_v01.csv', REP / 'crossref_query_log_v01.csv')
    print('updated', len(changed), 'page ranges; query log:', log)

if __name__ == '__main__':
    main()
