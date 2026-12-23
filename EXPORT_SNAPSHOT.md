# Clean export snapshot (deposited)

- Public repository: https://github.com/tjogzt/MarginMRF (PUBLIC, default branch main).
- Tag and GitHub Release: v0.1.0-submission / v0.1.0 - Submission snapshot.
- Zenodo version DOI: https://doi.org/10.5281/zenodo.25567636 (snapshot of that tag).
- Zenodo concept DOI: https://doi.org/10.5281/zenodo.25567635 (always resolves to the latest version).
- Source directory: release/ (no backups, no Tier-2 raw data, no caches).
- File count: 490 (including RELEASE_MANIFEST.csv and EXPORT_SNAPSHOT.md).
- Total size: 26987068 bytes (25.73 MiB, including RELEASE_MANIFEST.csv).
- Largest single file: results/metrics/EXP009_regime_metrics.csv (4401357 bytes).
- Top 5 largest files:
  - results/metrics/EXP009_regime_metrics.csv -- 4401357 bytes
  - results/metrics/EXP008_simulation_metrics.csv -- 2659480 bytes
  - results/metrics/EXP014_factorial_metrics_v01.csv -- 1318612 bytes
  - results/figures/main/FigEXP002_example_field_v01.png -- 994186 bytes
  - results/figures/main/FigEXP007_her2st_baselines_v01.png -- 839308 bytes

## Export procedure (completed)

```bash
cd release && git init -b main
git commit -m 'MarginMRF v0.1.0 submission'
git tag v0.1.0-submission
gh repo create MarginMRF --public --source=. --remote=origin
git push -u origin main && git push origin v0.1.0-submission
```

Zenodo GitHub integration was enabled at https://zenodo.org/account/settings/github/; the release webhook delivered the event and Zenodo minted both DOIs.

## Current state

- Initial push c48e6777 and tag v0.1.0-submission are archived as Zenodo version DOI 10.5281/zenodo.25567636.
- DOI backfill commit 01a4fac6 is on main; the archived version snapshot predates that commit.
- To archive the backfilled tree, publish one more GitHub Release; the concept DOI then resolves to it.
- Root git repository must NOT be pushed: it contains 1.6 GB backup and 5.7 GB raw/interim data.

## Verification commands

- Root: python3 -m pytest -q -> 103 passed, 111 warnings.
- Release: cd release && python3 -m pytest -q -> 100 passed, 3 skipped, 111 warnings.
- Release manifest hash check: 0 mismatches across 489 files.
- Root and release OUTPUT_MANIFEST.csv: 0 missing files, 0 hash mismatches.
