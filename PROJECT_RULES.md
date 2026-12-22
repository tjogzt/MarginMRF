# Project rules
1. Project name is fixed: MarginMRF. Target standard: Nature Methods tier.
2. All generated files go into this root, in the subfolder matching their type.
3. Raw data are read-only and never packaged into the zip. See DATA_POLICY.md.
4. File names: English, no spaces, versioned, e.g. Fig1A_margin_field_v01.pdf.
5. Experiments: EXP001_simulation_width_recovery/, EXP002_her2st_boundary/, ...
6. Manuscript drafts in manuscript/main/; final copies only in
   manuscript/submission_package/.
7. Every figure panel needs source data in results/figures/source_data/.
8. Every reported number traces to an experiment folder, a config and a
   dataset registry entry. Statistics note: n definition, test, exact p
   value where applicable, multiple-testing correction.
9. Data and code availability statements are maintained from day one.
