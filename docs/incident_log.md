# MarginMRF incident log

## INC-001 — pytest collection executed scripts/10_run_baseline_simulation_check.py and rewrote EXP001 outputs

- Date of incident: 2026-12-19 (Asia/Shanghai)
- Recorded: 2026-12-20
- Task during which it occurred: TASK002 / EXP002 oracle ablation diagnostics
- Severity: provenance failure; no evidence of scientific invalidation
- Status: documented; original EXP001 bytes cannot be restored; guards applied

### Cause

While running TASK002 tests, the command python3 -m pytest -q was executed from the project root without a path filter. Pytest's default collection pattern includes *_test.py filenames, so it collected scripts/10_run_baseline_simulation_check.py as a test module, imported it, and executed its top-level EXP001 loop and plotting code. That rewrote the four EXP001 output files. The issue was fixed by adding pytest.ini with testpaths = tests and python_files = test_*.py; the scripts/10_run_baseline_simulation_check.py script was subsequently made main-guarded under TASK003.

### Affected EXP001 files, original and current sha256

| File | Original sha256 (before INC-001) | Current sha256 | Note |
| --- | --- | --- | --- |
| results/metrics/EXP001_simulation_metrics.csv | 596b3cc895c7e4967ceecaed9296008e02605471fe6b089f49edaa9e10fc06b3 | ec2fcc44c98894df4f9775be78bb612ae190b82231cfc0f7ce9f73cbef255a0f | size 4682 -> 4681; mtime 22:00:29 |
| results/figures/main/FigEXP001_simulation_margin_field_v01.pdf | 7af5e966f630a71e3a4f2ba8c376af4d39ffd3c1fa154997e16e013643af191d | abbe9eb12e0d8f671a765f6da271f9ace5244583e3c02312fd170162513952a6 | PDF CreationDate now 2026-12-19 22:00:30 +08:00 |
| results/figures/main/FigEXP001_simulation_margin_field_v01.png | b3601c086810fa8dac5a7941a306faef083fdc794c3be073f1bacb8050c9311e | b3601c086810fa8dac5a7941a306faef083fdc794c3be073f1bacb8050c9311e | hash unchanged; mtime rewritten 22:00:30 |
| results/figures/source_data/FigEXP001_source_data.csv | 035e0f6ec52009b880892406349adc430e7aba042264079405ccef3b2440688a | 035e0f6ec52009b880892406349adc430e7aba042264079405ccef3b2440688a | hash unchanged; mtime rewritten 22:00:30 |

### Equivalence evidence

- PNG and source-data sha256 were identical before and after the incident.
- Recalculated EXP001 group means, anisotropic tau recovery correlation (0.985), and NaN count (1) matched the TASK001 RUN_REPORT.
- The v0 tau regression value for infiltrative / tau=75 / seed=0 / anisotropic / oracle was reproduced exactly: 168.985174012356 (relative error 0.0).
- No original bytes could be recovered: no adequate backup or local snapshot was found. EXP001 was not rerun to try to restore it.

### Mitigation

- pytest.ini now sets testpaths = tests and python_files = test_*.py.
- TASK003 adds an import-safe main guard to scripts/10_run_baseline_simulation_check.py and verifies by importlib-only import that EXP001 output hashes do not change.
- TASK003 adds an overwrite guard to the EXP003 runner and creates results/OUTPUT_MANIFEST.csv.

### Research lead ruling (TASK002)

TASK002 is conditionally accepted. The forbidden clause was violated in letter, but the equivalence evidence is strong: PNG and source-data hashes identical, group means / correlation / NaN count identical, and the v0 tau regression value reproduced with relative error 0.0. The original bytes are lost; that is a provenance failure, not a scientific invalidation. Do NOT rerun EXP001 to restore it. Complete the incident documentation and guards instead.
