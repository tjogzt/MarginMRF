# MarginMRF — release package

Anisotropic mean-field Markov random field audit of spatial tumour-margin boundary-score
construction. All frozen scientific constants are read from
`configs/scientific_constants_v01.json`; see `configs/CONFIG_INVENTORY.csv`.

## Layout
- `src/marginmrf/`: numbered core modules 01-08 plus package compatibility shim.
- `scripts/`: numbered analysis, benchmark, manuscript and figure scripts 09-77.
- `tests/`: numbered pytest modules 79-99.
- `configs/`: frozen scientific constants, experiment configs and inventory.
- `manuscript/main/`: manuscript v03, claim maps, references, legends, tables.
- `results/figures/`: main Figs 1-5 and Supplementary Figs 1-4 (PDF + 300 dpi PNG).
- `results/metrics/` and `results/figures/source_data/`: frozen metrics and source data.
- `reports/experiments/`: experiment RUN_REPORT and protocol documents.
- `RELEASE_INVENTORY.md`: directory tree and include/exclude list.
- `RELEASE_MANIFEST.csv`: SHA-256 for every shipped file.

## Verification
```bash
python3 -m pytest -q
python3 -c 'from marginmrf import get_constant; print(get_constant("marginmrf_model", "beta0"))'
```

## Reproduction from public data
1. Download public datasets with `python3 scripts/09_download_public_datasets.py`,
   `python3 scripts/21_download_external_cohorts.py` and
   `python3 scripts/22_ingest_external_cohorts.py`. Accessions, licences and checksums
   are recorded in `results/metrics/TASK010_cohort_registry.csv` and
   `data/metadata/dataset_registry.csv`. Raw Tier-2 data are excluded from this
   release per `DATA_POLICY.md` and must be fetched from the original repositories.
2. Regenerate heavy fit caches locally (not shipped in this release):
   - `python3 scripts/34_run_external_cohort_evaluation.py` writes
     `experiments/EXP011_external_evaluation/fit_cache` and gate JSON.
   - `python3 scripts/59_orchestrate_benchmark_stage_b.py` writes
     `experiments/EXP016_published_benchmark/stage_b` per-fit attempts, labels and meta.
   All frozen outputs necessary to verify the manuscript are already in
   `results/metrics/` and `results/figures/source_data/`.
3. Heavy-cache tests skipped when those artefacts are absent:
   - `tests/83_test_external_evaluation.py::test_fitted_q_rows_are_probability_simplex`
   - `tests/88_test_benchmark_stage_b.py::test_stage_b_all_228_attempts_terminal_success_and_gate_thresholds`
   - `tests/88_test_benchmark_stage_b.py::test_stage_b_a1_reproduces_stage_a_smoke_label_hashes`
   Each emits `requires heavy fit cache` so the release test signal stays clean
   (100 passed, 3 skipped) while the root workspace with caches runs 103 passed.

PLOS Computational Biology code-sharing policy: the public GitHub export is archived
on Zenodo. Version DOI https://doi.org/10.5281/zenodo.25567636 (snapshot of tag
v0.1.0-submission); concept DOI https://doi.org/10.5281/zenodo.25567635 (always
resolves to the latest version). Both are cited in Data Availability. Original
public data are cited by accession, not redistributed.

Only the code-licence placeholder remains explicit in the manuscript.
No superiority or calibrated-probability claim is made.

Manuscript v01 is a frozen historical draft superseded by v02/v03. Its Data Availability statement predates the public repository and Zenodo DOIs and is not current; v03 contains the authoritative statement.
