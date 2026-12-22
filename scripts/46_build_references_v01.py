#!/usr/bin/env python3
# Purpose: Build references v01 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Generate references_v01.bib from the verified reference metadata snapshot."""
from __future__ import annotations
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
META = ROOT / 'reports' / 'manuscript_draft_v01' / 'reference_metadata_v01.json'
OUT = ROOT / 'manuscript' / 'main' / 'references_v01.bib'

def main():
    data = json.loads(META.read_text())
    blocks = []
    for r in data['records']:
        lines = []
        entry = 'misc' if r.get('preprint') else 'article'
        lines.append(f"@{entry}{{{r['citation_key']},")
        lines.append('  author = {' + ' and '.join(r['authors']) + '},')
        lines.append('  title = {' + r['title'] + '},')
        if r.get('preprint'):
            lines.append('  howpublished = {' + r['journal'] + '},')
            lines.append('  note = {Preprint},')
        else:
            lines.append('  journal = {' + r['journal'] + '},')
        lines.append('  year = {' + str(r['year']) + '},')
        if r.get('volume'): lines.append('  volume = {' + str(r['volume']) + '},')
        if r.get('number'): lines.append('  number = {' + str(r['number']) + '},')
        if r.get('pages'): lines.append('  pages = {' + str(r['pages']) + '},')
        lines.append('  doi = {' + r['doi'] + '},')
        lines.append('  url = {' + r['url'] + '},')
        lines.append('}')
        blocks.append('\n'.join(lines))
    OUT.write_text('\n\n'.join(blocks) + '\n')
    print('wrote', len(data['records']), 'references')

if __name__ == '__main__':
    main()
