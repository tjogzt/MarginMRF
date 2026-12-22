#!/usr/bin/env python3
# Purpose: Build draft v02 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Generate manuscript_draft_v02.md from v01 + audited paragraph-level edits."""
from __future__ import annotations
import json, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
EDITS = json.loads((ROOT / 'reports' / 'TASK019_manuscript_v02' / 'v02_edits.json').read_text())
ANCHOR = re.compile(r'^<!-- (P-[A-Z0-9-]+) -->$')


def parse(text: str):
    items = []
    cur = None
    for ln in text.splitlines():
        m = ANCHOR.fullmatch(ln.strip())
        if m:
            cur = m.group(1)
            items.append(('para', cur, []))
            continue
        if cur is not None and ln.strip() and not ln.startswith('#'):
            items[-1][2].append(ln)
            continue
        cur = None
        items.append(('raw', ln, None))
    return items


def emit_para(out, seen, pid, body_lines, heading=None):
    assert pid not in seen, pid
    seen.add(pid)
    if heading:
        out.append(heading)
        out.append('')
    body = ' '.join(x.strip() for x in body_lines if x.strip())
    out.append('<!-- ' + pid + ' -->')
    out.append('')
    out.append(body)
    out.append('')
    for new_id, new_text in EDITS['insert_after'].get(pid, []):
        lines = new_text.splitlines()
        hd = None
        if lines and lines[0].startswith('### '):
            hd = lines[0]
            lines = lines[1:]
            while lines and not lines[0].strip():
                lines.pop(0)
        emit_para(out, seen, new_id, lines, hd)


def main():
    text = (MAIN / 'manuscript_draft_v01.md').read_text()
    items = parse(text)
    out = []
    seen = set()
    for item in items:
        if item[0] == 'raw':
            line = item[1]
            if line.startswith('<!-- TASK017 manuscript draft v01.'):
                line = '<!-- manuscript draft v02. Paragraph IDs are review anchors; see manuscript_claim_map_v02.csv. -->'
            out.append(line)
            continue
        _, pid, body = item
        new_body = EDITS['replace'].get(pid)
        emit_para(out, seen, pid, [new_body] if new_body else body)
    draft = '\n'.join(out).rstrip() + '\n'
    (MAIN / 'manuscript_draft_v02.md').write_text(draft)
    print('wrote manuscript_draft_v02.md; paragraphs:', len(seen), 'words:', len(draft.split()))


if __name__ == '__main__':
    main()
