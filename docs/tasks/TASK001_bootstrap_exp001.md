# TASK001: bootstrap project and reproduce EXP001

Status: ready
Executor: DeepSeek Harness (DSH), DeepSeek Flash model is enough
Permission preset: workspace-write, approval on ask
Date: 2026-12-19

## Objective
Expand the MarginMRF project structure from 78_bootstrap_project.py and
reproduce the simulation validation EXP001 on this machine, with a full
run report.

## Inputs
- 78_bootstrap_project.py and AGENTS.md in the project root.
- Read AGENTS.md first and follow it, even if it was auto-loaded.

## Steps
0. Confirm the workspace is the MarginMRF project root and the
   permission preset is workspace-write with approval on ask. If the
   preset is danger-full-access, stop and ask the user to switch.
   State a short plan and wait for user confirmation.
1. List the workspace contents. Record `python3 --version` and
   `which python3`.
2. Run: python3 78_bootstrap_project.py
   Capture the full output. It creates directories and starter files and
   skips existing files. It does not use the network or delete anything.
3. Move this task file from the project root to docs/tasks/ so the root
   stays clean. Keep AGENTS.md and 78_bootstrap_project.py in the root.
4. Check that numpy, scipy, pandas, scikit-learn and matplotlib import,
   and record their versions. If any is missing, STOP and ask the user,
   proposing the exact install command. Do not install anything without
   approval. Do not install scanpy, torch or other heavy packages;
   EXP001 does not need them.
5. Run: python3 scripts/10_run_baseline_simulation_check.py
   Capture the full output.
6. Verify these outputs exist:
   - results/metrics/EXP001_simulation_metrics.csv
   - results/figures/main/FigEXP001_simulation_margin_field_v01.pdf
   - results/figures/main/FigEXP001_simulation_margin_field_v01.png
   - results/figures/source_data/FigEXP001_source_data.csv
7. Compare the printed metrics with the reference values from the
   research lead's workspace run:
   - Anisotropic boundary AUC at tau 25/75/150/300 um: about
     0.967 / 0.947 / 0.885 / 0.773
   - Isotropic boundary AUC: about 0.950 / 0.932 / 0.874 / 0.753
   - Tau recovery correlation (anisotropic): about 0.988
   - Estimated tau: about 142 / 175 / 261 / 405 um. The upward bias of
     roughly 110 um is expected at 100 um spot spacing; do not try to
     fix it in this task.
   Small numeric differences are acceptable if explained. Large
   differences are a finding to report, not to hide.
8. Optional, only with user approval: initialise git, confirm
   .gitignore excludes data/raw/ and .venv/, and make a baseline commit.
   If git identity is not configured, report that; do not invent one.
9. Write experiments/EXP001_simulation_width_recovery/RUN_REPORT.md with:
   model used, permission preset, DSH version if visible, environment
   and package versions, exact commands and outputs, verification table
   against the reference values, files created or changed, deviations,
   and blockers for the next task.

## Forbidden in this task
- Downloading any data or other network access.
- Using computer use or writing anywhere outside the workspace.
- Modifying src/marginmrf/03_tissue_margin_simulator.py, src/marginmrf/01_marginmrf_mean_field_model.py or
  scripts/10_run_baseline_simulation_check.py to make numbers match. An obvious
  syntax or path bug may be fixed only if reported with the diff.
- Deleting 78_bootstrap_project.py or AGENTS.md.
- Installing packages, escalating permissions, git commit or push,
  without user approval.
- Reading or printing API keys, credentials files or .env files.

## Acceptance criteria
- Workspace and permission preset confirmed as above.
- Project structure expanded; task file moved to docs/tasks/.
- EXP001 script runs to completion, or the exact failure is preserved
  in the run report with a diagnosis and proposed fix.
- All four output files in step 6 exist, or their absence is explained.
- RUN_REPORT.md written with the verification table.

## When done
Tell the user: TASK001 done, the headline metrics, and any blocker.
The user will relay completion to the research lead, who reads the
run report and metrics from this folder and issues TASK002.
