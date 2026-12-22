# TASK013 — post-hoc moderator analysis and absolute/panel summaries (EXP013)

- Date: 2026-12-20 (Asia/Shanghai)
- Prerequisite: EXP011 / TASK012 completed and accepted. Use only existing EXP011 outputs; **no refitting**.
- Provenance: transcribed by the execution agent from the lead's TASK013 instruction delivered in chat (local task-file write had timed out).
- Status: descriptive post-hoc / hypothesis generation only. No winner language; no redesign candidate ranking; no new confirmatory claim on the same external data.

## Specification (as received)

1. **Absolute-value full table**: for every cohort × label set (primary/S1/S2/S3) × panel (breast ERBB2 sensitivity reported separately), report patient-mean edge AUC and AUPRC for D/A/P/C plus both baselines (marker-score gradient, m_field_q_aniso gradient); include breast S2 absolute values and baselines.
2. **Moderator analysis**: merge patient-level calibration (marker-score tumour AUC, m_field tumour AUC, affinity range, boundary prevalence, label prevalence) with the four primary contrasts. Report the 22-patient scatter data table (OSCC 10 + CRC 6 + breast S2 6) and Spearman correlations — labelled mixed label sets, hypothesis-generating only — plus within-cohort correlations. Focus on score AUC vs P−D and score AUC vs D−C.
3. **S1 test**: does CRC's C advantage persist under tumour-vs-stroma-only (normal-epithelium negatives removed; score expected stronger)? Does OSCC's D advantage persist under S1?
4. **Secondary summaries**: q_iso/q_init vs q_aniso (is anisotropy still useful externally?); node adjacency mean/max_k6; whether AUPRC contrast directions agree with AUC.
5. **HER2ST panel comparison**: EXP008 original panel vs external primary panel vs ERBB2 sensitivity panel for D/A/P/C and baselines; quantify the panel-change effect itself.
6. **Deliverables**: EXP011_moderator_v01.csv, absolute-value table, S1/secondary summary tables, moderator scatter plot with synchronized source-data CSV, a RUN_REPORT addendum or independent EXP013 report, and OUTPUT_MANIFEST append. No winner language and no redesign-candidate ranking.

## Constraints

- No model refitting or new model fitting.
- Descriptive only; mixed-label-set pooled correlations must be labelled hypothesis-generating only.
- No p-value based winner selection; no proposed redesign ranking.
- Existing accepted EXP011 outputs remain unchanged; append manifest rows for new files.
