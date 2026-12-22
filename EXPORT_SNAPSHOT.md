# Clean export snapshot (pending GitHub repository confirmation)

- Source directory: release/ (no .git, no backups, no Tier-2 raw data).
- Proposed tag: v0.1.0-submission (Zenodo snapshot DOI minted from this tag).
- File count: 488 (including RELEASE_MANIFEST.csv and EXPORT_SNAPSHOT.md).
- Total size: 26983453 bytes (25.73 MiB, including RELEASE_MANIFEST.csv).
- Largest single file: results/metrics/EXP009_regime_metrics.csv (4401357 bytes).
- Top 5 largest files:
  - results/metrics/EXP008_simulation_metrics.csv -- 2659480 bytes
  - results/metrics/EXP014_factorial_metrics_v01.csv -- 1318612 bytes
  - results/figures/main/FigEXP002_example_field_v01.png -- 994186 bytes
  - results/figures/main/FigEXP007_her2st_baselines_v01.png -- 839308 bytes

## Export procedure (no push executed)

```bash
mkdir -p /path/to/new/MarginMRF-release && cd /path/to/new/MarginMRF-release
git init -b main
rsync -a <workspace>/release/ .
git add -A && git commit -m "MarginMRF v0.1.0 submission"
git tag v0.1.0-submission
git remote add origin <CONFIRMED_PUBLIC_GITHUB_REPO_URL>
git push -u origin main && git push origin v0.1.0-submission
```

Root git repository must NOT be pushed: it contains 1.6 GB backup and 5.7 GB raw/interim data.
## Verification commands

- Root: python3 -m pytest -q -> 103 passed, 111 warnings.
- Release: cd release && python3 -m pytest -q -> 100 passed, 3 skipped, 111 warnings.
- Release manifest hash check: 0 mismatches across 527 files.
