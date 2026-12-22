# Release directory inventory and include/exclude list

## Selection rationale

`release/` is the standardised submission directory: it separates the
code, configuration, manuscripts, official figures, frozen metrics and
compact provenance reports from Tier-2 raw data and bulky intermediates.

## Directory tree (depth <= 2)

```
release/
  configs/
  data/
    metadata/
  docs/
    decisions/
    literature/
    tasks/
  experiments/
    EXP001_simulation_width_recovery/
    EXP002_oracle_ablation_diagnostics/
    EXP003_score_construction/
    EXP004_tau_profile/
    EXP005_marker_robustness/
    EXP006_her2st_pilot/
    EXP007_her2st_baselines/
    EXP008_boundary_score_factorial/
    EXP009_simulation_transportability/
    EXP010_external_ingestion_qc/
    EXP011_external_evaluation/
    EXP013_external_moderator/
    EXP014_simulation_causal_moderators/
    EXP015_affinity_mismatch/
    EXP016_published_benchmark/
  manuscript/
    main/
  reports/
    TASK019_manuscript_v02/
    TASK020_figures_tables/
    experiments/
    manuscript_draft_v01/
    reorganisation/
    writing_audit_v01/
  results/
    figures/
    metrics/
  scripts/
    __pycache__/
  src/
    marginmrf/
  tests/
    __pycache__/
```

## Included

- 99 numbered code files (`01_`..`99_`, `.py`/`.R`) plus `src/marginmrf/__init__.py`.
- `configs/`: `scientific_constants_v01.json`, `CONFIG_INVENTORY.csv`, experiment configs.
- `manuscript/main/`: v03 manuscript, claim maps, references, legends, tables.
- `results/figures/main/` and `supplementary/`: Figs 1-5 and SuppFigs 1-4 (PDF+PNG).
- `results/metrics/`, `results/figures/source_data/`, `results/OUTPUT_MANIFEST.csv`.
- Compact experiment provenance (`RUN_REPORT.md`, `PROTOCOL_v01.md`, small gate JSON/CSV).
- `RELEASE_MANIFEST.csv` with SHA-256 for every shipped file.

## Excluded

- `backups/pre_reorg_20261222/` (local rollback checkpoint).
- `data/raw/` (4.3 GB) and `data/interim/` (1.4 GB): Tier-2 raw public data.
- `experiments/*` heavy intermediates: `stage_b/` attempts/labels/prob/truth/logs,
  `zenodo_chunks_v01/`, `zenodo_chunks_req16_v01/`, `smoke_logs/`.
- Caches (`.pytest_cache`, `__pycache__`), `_bridge_cancelled_20261220/`, pytest logs.

## Verification

- Root: `python3 -m pytest -q` -> 103 passed, 111 warnings.
- Release: `cd release && python3 -m pytest -q` -> 100 passed, 3 skipped
  (the 3 skips require intentionally excluded heavy fit caches / stage_b
  per-fit intermediates; no scientific code failure). Caches and stderr logs are excluded.
- Path audit: 0 old filenames and 0 hardcoded absolute root paths in release code.
