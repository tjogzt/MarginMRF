# Purpose: Build draft v03 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Generate manuscript_draft_v03.md from v02 with TASK020 micro-edits.'
from __future__ import annotations
import json, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
EDITS = json.loads((ROOT / 'reports' / 'TASK020_figures_tables' / 'v03_edits.json').read_text())
ANCHOR = re.compile(r'^<!-- (P-[A-Z0-9-]+) -->$')
RENAME = {**{f'P-R3B-0{i}': f'P-R4-0{i}' for i in range(1, 4)},
          **{f'P-R4-0{i}': f'P-R5-0{i}' for i in range(1, 7)}}

def parse(text):
    items = []; cur = None
    for ln in text.splitlines():
        m = ANCHOR.fullmatch(ln.strip())
        if m:
            cur = m.group(1); items.append(('para', cur, [])); continue
        if cur is not None:
            if ln.startswith('#'):
                cur = None; items.append(('raw', ln, None)); continue
            if ln.strip():
                items[-1][2].append(ln)
            continue
        items.append(('raw', ln, None))
    return items

def emit(out, seen, pid, body, heading=None):
    assert pid not in seen, pid
    seen.add(pid)
    if heading:
        out.append(heading); out.append('')
    out.append('<!-- ' + pid + ' -->'); out.append('')
    out.append(' '.join(x.strip() for x in body if x.strip())); out.append('')
    for new_id, text in EDITS['insert_after'].get(pid, []):
        lines = text.splitlines(); hd = None
        if lines and lines[0].startswith('### '):
            hd = lines[0]; lines = lines[1:]
            while lines and not lines[0].strip(): lines.pop(0)
        emit(out, seen, new_id, lines, hd)

def main():
    text = (MAIN / 'manuscript_draft_v02.md').read_text()
    out = []; seen = set()
    for item in parse(text):
        if item[0] == 'raw':
            ln = item[1]
            if ln == '<!-- manuscript draft v02. Paragraph IDs are review anchors; see manuscript_claim_map_v02.csv. -->':
                ln = '<!-- manuscript draft v03. Paragraph IDs are review anchors; see manuscript_claim_map_v03.csv. -->'
            elif ln.startswith('### 3B. '):
                ln = ln.replace('### 3B. ', '### 4. ', 1)
            elif ln.startswith('### 4. Candidate explanations'):
                ln = ln.replace('### 4. ', '### 5. ', 1)
            elif ln.startswith('### 1. '):
                ln = ln
            out.append(ln); continue
        _, old_pid, body = item
        new_body = EDITS['replace'].get(old_pid)
        pid = RENAME.get(old_pid, old_pid)
        emit(out, seen, pid, [new_body] if new_body else body)
    draft = '\n'.join(out).rstrip() + '\n'
    assert '### 3B.' not in draft and 'Fig. 2C' not in draft
    assert '### 4. Matched-input' in draft and '### 5. Candidate explanations' in draft
    (MAIN / 'manuscript_draft_v03.md').write_text(draft)
    print('wrote manuscript_draft_v03.md; paragraphs:', len(seen), 'words:', len(draft.split()))

if __name__ == '__main__':
    main()
