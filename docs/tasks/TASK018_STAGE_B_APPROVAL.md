# TASK018 Stage B — lead approval with execution amendments

- Date: 2026-12-22 (Asia/Shanghai)
- Decision: **Stage B approved**, subject to the execution amendments below.
- Scientific protocol: PROTOCOL_v01.md as amended 001–007 is frozen.
  No method parameter, input, K, seed, estimand, comparator or failure rule
  changes.

## Why approval is justified

- All three methods succeeded on A1 at K=4 and K=2 with identical same-seed
  repeat labels; no outcome was computed.
- The seven amendments are pre-outcome environment/interface corrections
  with preserved failure records.
- Matched-input adaptations (BayesSpace all-matched-gene PCA, SpaGCN
  k-means initialization to fix K, GraphST documented scaling, SpaGCN
  without histology) are disclosed. The benchmark must therefore be
  described in the manuscript as a **matched-input, fixed-K benchmark**,
  not as each method's native end-to-end pipeline.

## Execution amendments (compute only)

1. **Parallelism:** run independent section x method x K fits concurrently,
   up to 8 single-thread workers. Preserve the frozen per-worker environment
   (OMP/MKL/OPENBLAS threads = 1, PYTHONHASHSEED=0, torch threads = 1,
   R SerialParam). Parallel scheduling must not change any fit's inputs,
   seed or parameters.
2. **Checkpointing:** each fit writes its labels/metrics record atomically
   on completion. A resumed run must skip completed fits and never refit a
   success. Failed fits are recorded once with reason and not retried under
   altered settings.
3. **Largest-section gate:** schedule the largest section (4,895 spots)
   first for each method at K=4. Inspect only status, wall time and peak
   RSS, not labels-versus-truth or any outcome. If any single fit exceeds
   30 minutes wall time or 32 GiB peak RSS, pause the whole Stage B and
   report to lead before continuing. Successful gate fits count as their
   Stage B fits; do not rerun them.
4. **Outcome blinding during execution:** do not compute AUC/ARI/contrasts
   for any subset until all 228 fits have terminal status (success or
   recorded failure). Progress reports may state counts, runtimes and
   failures only.
5. **Resource guard:** if aggregate memory pressure threatens the host,
   reduce concurrency; record any concurrency change. Concurrency is an
   execution parameter, not a scientific one.

## Expected wall time

Serial projection was 10.0 h (linear) to 18.3 h (quadratic sensitivity).
At 8 workers the planning expectation is roughly 1.5–3 h wall time,
dominated by BayesSpace MCMC (nrep=50000 retained; do not reduce
iterations to save time, since the default is part of the frozen protocol).

## Stage B deliverables (unchanged from protocol section 7)

- RUN_REPORT.md with every method x cohort x K cell, failures included.
- Section-level and patient-level metrics CSVs.
- Figure source-data CSV; placement decided by lead after results.
- Claim-ledger addendum with new BASE claim IDs; TASK016 ledger untouched.
- Tests, manifest append, hash verification.
- Explicit statement of exclusions (Cottrazm/TUSCAN/Synora/SPIAT) and of
  matched-input/fixed-K scope in the report.

## Language guardrails for the report

- No winner, no state-of-the-art, no universal superiority.
- HER2ST n=8 sections descriptive; CRC/breast n=6 descriptive.
- Benchmark-minus-comparator differences reported with patient bootstrap
  intervals where prespecified, without p-value claims.
- ARI and SpaGCN soft-D remain secondary and cannot override the primary
  hard-label edge-disagreement estimand.
