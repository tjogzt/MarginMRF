#!/usr/bin/env python3
# Purpose: Append manifest draft v02 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Append TASK019 files to OUTPUT_MANIFEST.csv without rewriting any existing rows.'
from __future__ import annotations
import csv, hashlib, io
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'results' / 'OUTPUT_MANIFEST.csv'
EXPERIMENT = 'TASK019_manuscript_v02'
CONFIG = 'docs/tasks/TASK019_manuscript_v02.md'
DATE = '2026-12-22'
FILES = [
  ['manuscript/main/manuscript_draft_v02.md', 'scripts/64_build_draft_v02.py'],
  ['manuscript/main/manuscript_claim_map_v02.csv', 'scripts/66_build_claim_map_v02.py'],
  ['manuscript/main/references_v02.bib', 'scripts/65_build_references_v02.py'],
  ['docs/tasks/TASK019_REPORT.md', 'TASK019_audit'],
  ['reports/TASK019_manuscript_v02/v02_edits.json', 'TASK019_audit'],
  ['reports/TASK019_manuscript_v02/crossref_query_log_v01.csv', 'TASK019_audit'],
  ['reports/TASK019_manuscript_v02/validation_summary_v02.json', 'scripts/67_audit_draft_v02.py'],
  ['reports/TASK019_manuscript_v02/pytest_stdout_v01.txt', 'TASK019_audit'],
  ['reports/TASK019_manuscript_v02/pytest_stderr_v01.txt', 'TASK019_audit'],
  ['scripts/64_build_draft_v02.py', 'TASK019_audit'],
  ['scripts/65_build_references_v02.py', 'TASK019_audit'],
  ['scripts/66_build_claim_map_v02.py', 'TASK019_audit'],
  ['scripts/67_audit_draft_v02.py', 'TASK019_audit'],
  ['scripts/68_append_manifest_draft_v02.py', 'TASK019_audit'],
  ['tests/91_test_manuscript_v02.py', 'TASK019_audit'],
]

def main():
    raw = MANIFEST.read_bytes(); lines = raw.splitlines(keepends=True)
    had = len(lines) - 1
    assert raw.endswith(b'\n')
    assert lines[0].decode().strip() == 'file,sha256,experiment,producing_script,config,recorded_date,status'
    existing = set()
    for ln in lines[1:]:
        existing.add(next(csv.reader([ln.decode()]))[0])
    new = []
    for f, ps in FILES:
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
