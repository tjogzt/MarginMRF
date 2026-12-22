#!/usr/bin/env python3
# Purpose: Build benchmark claim addendum (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Write the TASK018 Stage B claim-ledger addendum with new BASE IDs (does not edit the TASK016 ledger)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "manuscript" / "main" / "claim_evidence_ledger_v01.csv"
OUT = ROOT / "manuscript" / "main" / "claim_evidence_ledger_addendum_v01.csv"

COLS = ["claim_id", "claim", "claim_type", "status", "evidence_exp", "source_file", "estimand", "n_units",
        "unit_type", "effect", "uncertainty", "scope", "allowed_wording", "forbidden_wording", "figure_or_table"]

rows = [
    ["BASE-05",
     "A matched-input, fixed-K benchmark of BayesSpace 1.18.4, SpaGCN 1.2.2 and GraphST 1.1.1 was completed on 38 primary-analysis sections (8 HER2ST; 30 external: OSCC primary 10 patients, CRC primary 6, breast S2 6) at K=4 and K=2; 228/228 fits produced labels and 227/228 section-method-K primary AUCs were defined.",
     "matched_input_benchmark", "supported", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_section_metrics_v01.csv; results/metrics/EXP016_attempts_summary_v01.csv",
     "benchmark scope and completion; matched-input, fixed-K", "228 fits; 38 sections; 22 patients", "fit/section",
     "228/228 success (76 per method); one undefined primary AUC; zero fit failures",
     "single prespecified seed; matched-input adaptations; one degenerate partition; not native end-to-end",
     "matched-input, fixed-K; three locally installed methods; exclusions Cottrazm/TUSCAN/Synora/SPIAT",
     "matched-input, fixed-K benchmark of three published spatial-domain methods",
     "native end-to-end pipeline comparison; comprehensive benchmark; state of the art",
     "Fig4 candidate; Supplementary Fig4 candidate"],
    ["BASE-06",
     "On HER2ST primary-label boundary AUC (n=8 sections), K=4 mean AUCs were BayesSpace 0.5438, SpaGCN 0.5914 and GraphST 0.5802, versus anisotropic MarginMRF D 0.6105 and frozen best gradient 0.5473; K=2 means were 0.5284, 0.5684 and 0.5499. All K=4 and K=2 method means were below D; at K=4 SpaGCN and GraphST exceeded the frozen gradient baseline.",
     "published_method_benchmark", "descriptive_only", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_cell_summary_v01.csv; results/metrics/EXP016_contrasts_v01.csv",
     "mean section-level primary boundary AUC and paired section differences", "8", "section",
     "K4 AUCs 0.5438/0.5914/0.5802; D 0.6105; gradient 0.5473. K4 diffs vs D -0.0667/-0.0190/-0.0303; K4 diffs vs gradient -0.0035/+0.0441/+0.0329 (positive 5/8, 5/8, 6/8). K2 AUCs 0.5284/0.5684/0.5499, all below D.",
     "n=8 descriptive; no p values; no CI-based population claim",
     "HER2ST primary label; 8 annotated sections; matched inputs; fixed K",
     "On HER2ST, no benchmark method mean exceeded anisotropic MarginMRF D; SpaGCN and GraphST exceeded the frozen gradient baseline at K=4.",
     "benchmark methods outperform MarginMRF; state of the art; winner",
     "Fig4 candidate; Supplementary Fig4 candidate"],
    ["BASE-07",
     # Patient-level percentile bootstrap with frozen seed and resample count.
     "Across 24 method×cohort×K cells the benchmark-minus-anisotropic-MarginMRF-D mean AUC difference was negative in 23; the sole positive point estimate was SpaGCN in CRC primary at K=4 (+0.0464, 95% patient-bootstrap CI -0.0109 to +0.1037). In OSCC primary all six method×K mean differences were negative and all six intervals were below zero.",
     "published_method_benchmark", "descriptive_only", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_contrasts_v01.csv; results/metrics/EXP016_cell_summary_v01.csv",
     "paired patient-mean primary boundary AUC difference versus frozen MarginMRF D, q_aniso",
     "10/6/6 patients (OSCC/CRC/breast); 24 cells", "patient (cohort means)",
     "OSCC K4/K2 differences -0.0814 to -0.1271 (6/6 intervals below zero); CRC only positive point estimate SpaGCN K4 +0.0464 (CI spans zero); breast S2 negative -0.0308 to -0.0663",
     # Patient-level percentile bootstrap with frozen seed and resample count.
     "paired patient bootstrap 10,000 resamples, seed 0; OSCC n=10 descriptive, CRC/breast n=6 descriptive; no p values",
     "external primary/S2; patient unit; no pooling across cohorts",
     "No benchmark method mean exceeded anisotropic MarginMRF D in OSCC primary; the sole positive point estimate was SpaGCN in CRC primary K=4 and its interval spanned zero.",
     "published methods beat MarginMRF; universal inferiority; winner; p-value claims",
     "Fig4 candidate; Supplementary Fig4 candidate"],
    ["BASE-08",
     "The frozen best gradient baseline exceeded all three benchmark methods at both K in CRC primary and breast S2 (12/12 method×cohort×K cells). In OSCC primary K=4 all three method means exceeded the gradient mean, but only the BayesSpace interval excluded zero.",
     "published_method_benchmark", "descriptive_only", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_contrasts_v01.csv; results/metrics/EXP016_comparator_definitions_v01.csv",
     "paired patient-mean or section-level primary boundary AUC difference versus the frozen best gradient baseline",
     "10/6/6 patients (OSCC/CRC/breast); 8 HER2ST sections; 24 cells", "patient/section",
     "CRC gradient 0.7289 > best method 0.6496; breast S2 gradient 0.5756 > best method 0.5362; OSCC K4 gradient 0.5375 vs method means 0.5587-0.5751 (diffs +0.0212 to +0.0376; only BayesSpace CI >0)",
     # Patient-level percentile bootstrap with frozen seed and resample count.
     "descriptive; n=8 sections and n=6 CRC/breast; bootstrap intervals only for external; no p values",
     "external patient unit; HER2ST section unit; best gradient selected from frozen TASK016 tables before Stage B outcomes",
     "the frozen gradient baseline was higher than all three methods in CRC primary and breast S2; in OSCC K4 the methods were higher but only the BayesSpace interval excluded zero",
     "benchmark methods are uniformly better/worse than gradient baselines; winner",
     "Fig4 candidate; Supplementary Fig4 candidate"],
    ["BASE-09",
     "One of 228 primary AUCs was undefined: BayesSpace K=2 in CRC primary section SN123_A551763_Rep1 yielded a 690:1 two-domain partition with 0 hard-label disagreement edges. It is reported as undefined, not imputed; CRC BayesSpace K=2 has 5/6 complete patient means and paired comparisons use n=5.",
     "failure_mode", "supported", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_section_metrics_v01.csv; results/metrics/EXP016_patient_metrics_v01.csv",
     "primary hard-label edge-disagreement AUC availability", "1 fit of 228", "section",
     "n_domains=2 with counts 690:1; n_disagreement_edges=0; auc_status=undefined_single_score_class; patient mean excluded (5/6 complete)",
     "reported missing; no imputation or replacement; no fit failure",
     "CRC primary; BayesSpace; K=2 sensitivity",
     "one degenerate partition made the primary AUC undefined and it was reported as missing",
     "imputed AUC; successful valid AUC; dropped silently",
     "Supplementary Fig4/table"],
    ["BASE-10",
     "Secondary descriptive measures: SpaGCN native soft-D ROC-AUC (uncalibrated DEC responsibilities) mean ranged 0.502 to 0.689 across cohort×K cells; section-level mean domain-recovery ARI against the binary label ranged 0.075 to 0.335 across method×cohort×K cells. These are secondary and do not replace the primary hard-label edge-disagreement estimand.",
     "secondary_benchmark", "descriptive_only", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_softd_summary_v01.csv; results/metrics/EXP016_ari_summary_v01.csv",
     "SpaGCN soft D=1-sum_k q_ik q_jk ROC-AUC; adjusted Rand index (descriptive)", "8/10/6/6 units; 24 cells", "section/patient",
     "soft-D mean AUC 0.502-0.689; ARI section mean 0.075-0.335",
     "uncalibrated responsibilities; ARI is not tumour-segmentation accuracy; descriptive only",
     "HER2ST sections and external patient unit; no winner selection",
     "SpaGCN soft-D and ARI are secondary descriptive summaries only",
     "calibrated probability; tumour segmentation accuracy; use secondary outcome to choose a winner",
     "Supplementary Fig4 candidate"],
    ["BASE-11",
     "The TASK016 scope statement that no published-method benchmark had been performed is superseded by EXP016: a matched-input, fixed-K benchmark now exists, but no state-of-the-art, universal superiority or winner claim is supported.",
     "scope_update", "supported", "EXP016",
     "experiments/EXP016_published_benchmark/RUN_REPORT.md; results/metrics/EXP016_contrasts_v01.csv; results/metrics/EXP016_cell_summary_v01.csv",
     "benchmark availability and scope", "", "evidence synthesis",
     "A three-method matched-input fixed-K benchmark was completed (228 fits); no declared winner; descriptive only",
     "small n; matched-input adaptations; one undefined AUC; exclusions",
     "all evidence; TASK016 ledger remains untouched and this addendum supersedes only the no-benchmark scope statement",
     "a matched-input fixed-K benchmark has now been performed; no universal superiority claim follows",
     "state of the art; outperforms existing methods; comprehensive benchmark; winner",
     "Discussion; reviewer audit"],
]
df = pd.DataFrame(rows, columns=COLS)
# Read frozen source data or metrics from the project root.
orig = pd.read_csv(LEDGER, keep_default_na=False)
assert len(df) == 7 and not set(df.claim_id) & set(orig.claim_id)
assert list(df.columns) == list(orig.columns)
# Write deterministic output table for provenance tracking.
df.to_csv(OUT, index=False)
print("wrote", OUT, len(df), "rows", df.claim_id.tolist())
