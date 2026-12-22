# INCIDENT_ADDENDUM — INC-001 for EXP001

This addendum is appended separately under TASK003. The original EXP001 RUN_REPORT.md was not edited.

## What happened

On 2026-12-19 during TASK002, pytest was run from the project root without a path filter. Its default *_test.py collection matched scripts/10_run_baseline_simulation_check.py, imported it, and executed its top-level EXP001 computation and plotting. This rewrote the four EXP001 outputs. The full incident record is docs/incident_log.md (INC-001).

## Hashes (original -> current)

- results/metrics/EXP001_simulation_metrics.csv: 596b3cc895c7e4967ceecaed9296008e02605471fe6b089f49edaa9e10fc06b3 -> ec2fcc44c98894df4f9775be78bb612ae190b82231cfc0f7ce9f73cbef255a0f
- results/figures/main/FigEXP001_simulation_margin_field_v01.pdf: 7af5e966f630a71e3a4f2ba8c376af4d39ffd3c1fa154997e16e013643af191d -> abbe9eb12e0d8f671a765f6da271f9ace5244583e3c02312fd170162513952a6
- results/figures/main/FigEXP001_simulation_margin_field_v01.png: b3601c086810fa8dac5a7941a306faef083fdc794c3be073f1bacb8050c9311e -> unchanged
- results/figures/source_data/FigEXP001_source_data.csv: 035e0f6ec52009b880892406349adc430e7aba042264079405ccef3b2440688a -> unchanged

## Equivalence evidence

PNG and source-data hashes are unchanged. Recalculated group means, correlation (0.985), and NaN count (1) match the TASK001 report. The v0 tau regression value 168.985174012356 is reproduced with relative error 0.0. No original-byte backup was found; the original files were not re-rerun to "restore" them.

## Mitigation

pytest.ini was added (testpaths = tests; python_files = test_*.py). TASK003 makes scripts/10_run_baseline_simulation_check.py main-guarded and verifies importlib-only import leaves the EXP001 hashes unchanged. TASK003 adds results/OUTPUT_MANIFEST.csv and an overwrite guard to the EXP003 runner.

## Ruling

TASK002 is conditionally accepted: this is a provenance failure, not a scientific invalidation. Do not rerun EXP001 to restore it; complete the documentation and guards instead.
