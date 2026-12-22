#!/usr/bin/env python3
# Purpose: Append manifest draft v01 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Append TASK017 files to OUTPUT_MANIFEST.csv without rewriting any existing rows."""
from __future__ import annotations
import csv, hashlib, io
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT/'results'/'OUTPUT_MANIFEST.csv'
EXPERIMENT='TASK017_literature_positioning_and_draft_v01'
CONFIG='docs/tasks/TASK017_literature_positioning_and_draft_v01.md'
DATE='2026-12-21'
FILES = [["docs/literature/related_work_audit_v01.csv","scripts/44_build_literature_audit_tables.py"],["docs/literature/related_work_audit_v01.md","TASK017_audit"],["docs/literature/related_work_search_log_v01.csv","scripts/44_build_literature_audit_tables.py"],["manuscript/main/manuscript_draft_v01.md","TASK017_audit"],["manuscript/main/manuscript_claim_map_v01.csv","scripts/45_build_claim_map_v01.py"],["manuscript/main/references_v01.bib","scripts/46_build_references_v01.py"],["reports/manuscript_draft_v01/RUN_REPORT.md","TASK017_audit"],["reports/manuscript_draft_v01/validation_summary_v01.json","scripts/47_audit_draft_v01.py"],["reports/manuscript_draft_v01/reference_metadata_v01.json","scripts/46_build_references_v01.py"],["scripts/44_build_literature_audit_tables.py","TASK017_audit"],["scripts/45_build_claim_map_v01.py","TASK017_audit"],["scripts/46_build_references_v01.py","TASK017_audit"],["scripts/47_audit_draft_v01.py","TASK017_audit"],["scripts/48_append_manifest_draft_v01.py","TASK017_audit"],["tests/90_test_literature_draft_v01.py","TASK017_audit"],["reports/manuscript_draft_v01/pytest_stdout_v01.txt","TASK017_audit"],["reports/manuscript_draft_v01/pytest_stderr_v01.txt","TASK017_audit"]]
OLD_PREFIX_SHA256='ee97f414a92f2f129920b099d479c98c311aa79a0dfcc8f810a408248b02d506'

def main():
    raw=MANIFEST.read_bytes(); lines=raw.splitlines(keepends=True)
    had=len(lines)-1
    assert raw.endswith(b'\n')
    assert lines[0].decode().strip() == 'file,sha256,experiment,producing_script,config,recorded_date,status'
    # Verify the old prefix exactly (header + 211 rows) before any change.
    if had == 211:
        assert hashlib.sha256(b''.join(lines[:212])).hexdigest() == OLD_PREFIX_SHA256
    # Read already-present rows to support an idempotent second call after logs exist.
    existing=set()
    for ln in lines[1:]:
        existing.add(next(csv.reader([ln.decode()]))[0])
    new=[]
    for f,ps in FILES:
        p=ROOT/f; assert p.exists(), f
        h=hashlib.sha256(p.read_bytes()).hexdigest()
        if f in existing: continue
        buf=io.StringIO(); w=csv.writer(buf,lineterminator='\n'); w.writerow([f,h,EXPERIMENT,ps,CONFIG,DATE,'original'])
        new.append(buf.getvalue())
    if new:
        with MANIFEST.open('ab') as fh: fh.write(''.join(new).encode())
    print('appended',len(new),'rows; manifest rows now',had+len(new))

if __name__=='__main__': main()
