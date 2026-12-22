# Figure legends — manuscript v03

All AUCs are ROC-AUC for annotation-derived boundary edges unless stated otherwise. Colours follow the Okabe-Ito colourblind-safe palette; D/A/P/C colours are consistent across Figs 2–4. AUC axes start at or below 0.4; no maxima are highlighted and no superiority claim is made.

## Fig. 1 — Conceptual decomposition and illustrative simulated margin

**A**, Schematic: spots (X, spots × genes) and coordinates pass through a fixed SVD/k6-smoothing encoder (no trainable network) to posterior sources q_init, q_iso and q_aniso, then to four boundary-score constructions (D, A, P, C) and an edge ranking. **B**, Illustrative simulated margin (infiltrative geometry, τ = 75 µm, 100-µm spot spacing; one dataset, 961 spots): colour is the noisy true malignant field supplied as the score input; black segments are boundary-positive grid4 edges. Estimand: edge-level ranking; units: dataset → spot → adjacent-spot edge. No uncertainty; heuristic scores are not calibrated probabilities and do not imply a trainable network.

## Fig. 2 — Simulation factorial

**A**, Mean edge-level ROC-AUC for D/A/P/C across q_init, q_iso and q_aniso (n = 120 aligned simulated datasets; three geometries × four τ × ten seeds). **B**, Prespecified paired contrasts with 95% percentile bootstrap CIs (10,000 resamples, seed 0). **C**, Node-aggregation contrasts versus mean_k6 with 95% CIs. Estimand: edge-level (A, B) or node-level (C) AUC; unit: simulation dataset; no HER2ST generalisation; AUC axis starts at 0.4.

## Fig. 3 — HER2ST sections

**A**, Paired q_aniso versus q_iso primary boundary AUC per section (n = 8 annotated sections of 36; points and connecting lines, no CI or p values). **B**, Nine-method baseline panel, mean primary boundary AUC (n = 8 sections). **C**, Mean D−C and P−D contrasts in aligned simulation (n = 120 datasets) versus HER2ST (n = 8 sections). **D**, Primary boundary prevalence by section; H1 is the low-prevalence outlier (8.5%). Estimand: node-level boundary AUC in A/B/D and edge-level contrasts in C; unit: section (not patient-level replication).

## Fig. 4 — External cohorts and published-method benchmark

**A**, Patient-mean q_aniso edge AUC for D/A/P/C (OSCC n = 10, CRC n = 6, breast S2 n = 6; faint points: patients). **B**, Prespecified contrasts (95% bootstrap CI; blue n ≥ 8, orange n < 8 descriptive) and OSCC/CRC cross-cohort ranges (breast primary n = 1 excluded). **C**, q_aniso − q_iso. **D**, Gradient baselines versus D/A/P/C. **E**, K = 4 benchmark means for BayesSpace 1.18.4, SpaGCN 1.2.2 and GraphST 1.1.1 hard labels, MarginMRF soft D (star), best gradient (cross), SpaGCN soft D (open, hard→soft arrow); matched-input, fixed-K, with tie-limited hard versus soft-D asymmetry, marker-informed q versus expression-and-coordinates-only inputs, and input adaptations. Estimand: edge-level AUC; unit: patient (sections nested) or HER2ST section in E; 10,000-resample bootstrap; descriptive, no superiority claim.

## Fig. 5 — Candidate explanations

**A**, Post hoc scatter of marker-score tumour AUC versus P−D for 22 external patients (mixed label sets, unadjusted; no multiplicity correction). **B**, Truth-sign P−D by score SNR and τ in 360 simulated datasets (Delaunay edges; band-exclusion variants reached ceiling). **C**, Affinity-mismatch dose response (240 datasets; grey lines are geometry × edge-fraction cells, orange is pooled mean); prespecified gate failed, P−D never crossed zero. **D**, 13-regime transportability landscape (mean D−C across strata). Units: patient (A) or simulation dataset (B–D); no p-value-based confirmation or mechanism claim.

## Supplementary Fig. 1 — Tau bias

**A**, v0 and corrected τ-estimator bias at 100-µm spacing (simulation datasets, n = 30 per τ). **B**, Profile-estimator bias by spacing and true τ. **C**, HER2ST apparent τ per section (200-µm spacing; n = 8 annotated sections). Estimand: apparent width estimator bias (µm); unit: simulation dataset or section; 95% CIs omitted for readability; no boundary-width ground truth exists, so no calibrated width claim.

## Supplementary Fig. 2 — Marker/noise robustness

**A**, Mean q_aniso and q_iso boundary ROC-AUC across eight prespecified marker/noise conditions (n = 120 simulated datasets each). **B**, Paired q_aniso − q_iso difference with 95% bootstrap CI. Estimand: edge-level AUC; unit: simulation dataset; simulation only, no external panel robustness claim.

## Supplementary Fig. 3 — Score-input modes

**A**, Mean q_aniso boundary ROC-AUC by four score-input modes (marker, oracle, pc_selected, pc1) and τ. **B**, Paired q_aniso − q_iso difference with 95% CI. Estimand: edge-level AUC; unit: simulation dataset; oracle is the simulated malignant score, not truth; no external score-mode comparison.

## Supplementary Fig. 4 — Benchmark K = 2, ARI and undefined-AUC detail

**A**, K = 2 benchmark hard-label means for BayesSpace, SpaGCN and GraphST against MarginMRF soft D and best gradient; CRC BayesSpace K = 2 has n = 5/6 patients because one 690:1 partition produced zero hard-label disagreement edges and an undefined AUC reported without imputation. **B**, Mean ARI (K = 4, binary pathology label; secondary descriptive outcome, not tumour-segmentation accuracy). **C**, SpaGCN hard→soft D connectors at K = 2. Estimand: edge-level AUC (A, C) or ARI (B); unit: patient (sections nested) or section for HER2ST; matched-input, fixed-K and uncalibrated responsibilities; no superiority claim.
