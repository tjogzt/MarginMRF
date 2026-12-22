# Purpose: Create pre reorg backup (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
'Create lightweight pre-reorganisation backup inside project root with SHA-256 manifest.'
from __future__ import annotations
import csv, hashlib, shutil
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'backups' / 'pre_reorg_20261222'
EXCLUDE_DIRS = {'raw', 'interim', 'attempts', 'labels', 'logs', 'meta', 'prob', 'truth',
                'smoke_inputs', 'smoke_logs', 'smoke_outputs', 'stage_b'}
INCLUDE_TOP = ['AGENTS.md', 'DATA_POLICY.md', 'PROJECT_RULES.md', 'README.md', '.gitignore',
               # Patient-level percentile bootstrap with frozen seed and resample count.
               'pytest.ini', 'requirements.txt', '78_bootstrap_project.py',
               'src', 'scripts', 'tests', 'configs', 'docs', 'manuscript', 'reports',
               'results', 'data/metadata', 'experiments']

def keep(rel: Path) -> bool:
    parts = rel.parts
    if any(p in EXCLUDE_DIRS for p in parts): return False
    if any(p.startswith('__pycache__') or p in ('.pytest_cache', '.DS_Store') for p in parts): return False
    if rel.suffix.lower() in ('.pyc', '.png', '.pdf', '.h5ad', '.csv') and 'results/figures' in str(rel):
        return True
    return True

def main():
    if DEST.exists():
        raise SystemExit('backup destination already exists; refusing to overwrite')
    rows = []
    for top in INCLUDE_TOP:
        src = ROOT / top
        if not src.exists(): continue
        files = [src] if src.is_file() else sorted(p for p in src.rglob('*') if p.is_file())
        for p in files:
            rel = p.relative_to(ROOT)
            if not keep(rel): continue
            out = DEST / rel
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, out)
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            rows.append([str(rel), h, str(p.stat().st_size)])
    with (DEST / 'BACKUP_MANIFEST.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['relative_path', 'sha256', 'size_bytes']); w.writerows(rows)
    print('backup files:', len(rows), 'path:', DEST)

if __name__ == '__main__': main()
