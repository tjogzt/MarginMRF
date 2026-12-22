# TASK010 lead decisions — 2026-12-20

## Lead instruction

User replied: "按照你的额推荐来" on 2026-12-20T20:19:47+08:00 (Asia/Shanghai), accepting the recommendations in reports/_audit/EXTERNAL_COHORT_AUDIT_TASK010.md.

## Decisions applied

1. OSCC Figshare route — **Option A** (recommended): approve GSE208253_RAW.tar and the whole Figshare 20304456 dataset bundle (2,826,312,726 bytes combined); accept the >1 GB bundle including extra loom/scPred files.
2. Melanoma disposition — **hold/deprioritize from primary** (recommended). Registry primary_or_secondary changed to secondary; verification_status remains BLOCKED; no download/scoring until a spot-level annotation source is established. This is not a new cohort.
3. Breast count-matrix route — **Option A filtered** (recommended): filtered_count_matrices.tar.gz + spatial.tar.gz + metadata.tar.gz (210,203,822 bytes); raw_count_matrices is not approved.

## Manifest effect

All 20 rows in results/metrics/TASK010_download_manifest.csv changed from PENDING_LEAD_APPROVAL to APPROVED. Approved total: 4,486,789,716 bytes (OSCC 2,826,312,726; CRC 1,450,273,168; breast 210,203,822).

## Current state

No files have been downloaded. TASK011 is not present in docs/tasks as of this record. The evaluation protocol docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01.md is unchanged and frozen.
