<!-- manuscript draft v03. Paragraph IDs are review anchors; see manuscript_claim_map_v03.csv. -->
# Transportability of spatial tumour-margin scores depends on boundary-score construction

## Abstract

<!-- P-ABS-01 -->

Boundary scores for spatial tumour margins map a domain posterior to an edge ranking; the posterior and the score construction are separate choices. We separated them in a factorial audit. In aligned simulation (120 datasets), the score supplied to the model was a noisy version of the true malignant field; in HER2ST and external cohorts it was a tumour/stroma marker score, so simulation-to-cohort transport mixes a score-input change with a construction change. With the anisotropic posterior q_aniso (mean-field Markov random field with anisotropic neighbour coupling), edge-level AUCs were P 0.9593, C 0.8268, A 0.7796 and D 0.6948, where D is posterior domain disagreement, A is affinity-weighted expected disagreement, P is tumour-state disagreement and C combines D with the marker-field difference. This ordering did not transport to 8 annotated HER2ST sections: D−C changed from −0.1320 to +0.0215 and P−D from +0.2646 to −0.0467. In patient-level cohorts (OSCC primary, 10 patients; CRC primary, 6; breast S2, 6), the highest-scoring construction differed: A in OSCC primary (0.6597), P in CRC primary (0.7055) and breast S2 (0.6501); every primary-label cross-cohort contrast range (OSCC primary and CRC primary only) spanned zero. Scores retaining the domain-disagreement factor (D/A/C) showed more consistent anisotropic-coupling gains than P. In a matched-input, fixed-K benchmark of three published spatial-domain methods, hard-label partitions ranked below MarginMRF soft D in 23 of 24 method×cohort×K cells, whereas SpaGCN soft D narrowed or reversed the gap in HER2ST and CRC; the three asymmetries of that comparison preclude a superiority claim. Candidate explanations were not confirmed. Evidence is limited by small, heterogeneous pathology cohorts and uncalibrated heuristic scores.

## Introduction

<!-- P-INT-01 -->

A tumour margin in spatial transcriptomics is an edge-level target: a boundary edge is where adjacent spots or cells differ in pathological or inferred state. A score that ranks such edges is therefore not the same object as a spot-level domain label, even when both are derived from one domain posterior. We call the numerical mapping from a posterior to an edge ranking a boundary-score construction. The distinction is basic, but it is easy to lose when posterior sources, score formulas and evaluation labels are varied together.

<!-- P-INT-02 -->

Boundary and margin analysis already has dedicated methods. Cottrazm's BoundaryDefine assigns spot-level malignant, boundary and non-malignant states by combining morphology-adjusted expression, copy-number evidence, histology and hexagonal layer propagation, explicitly labelling boundary spots between malignant and non-malignant compartments (Xun et al., 2023). TUSCAN combines a spatial copy-number profile with H&E histology to segment tumour regions and evaluates them against pathologist-annotated H&E regions (Zang et al., 2026). Synora proposes a per-cell BoundaryScore from cell coordinates and binary tumour/non-tumour labels, using directional neighbourhood asymmetry to separate interfaces from infiltrated regions (Li et al., 2026). SPIAT supplies a tumour-margin quality ratio and bordering-cell identification from cell-level spatial data (Feng et al., 2023). stLVG uses direction- and angle-aware graph weights and reports tumour-edge delineation in breast cancer (Lou et al., 2025). These methods differ in unit (spot, cell or region), inputs (expression, histology, binary labels) and target (boundary class, continuous boundary score, margin quality or tumour region).

<!-- P-INT-03 -->

Spatial-domain methods address a related but distinct problem. BayesSpace uses a Bayesian Markov random field; SpaGCN a graph convolutional network; STAGATE a graph attention autoencoder; GraphST graph contrastive learning; BANKSY neighbourhood-augmented clustering; CellCharter niche clustering; and NicheCompass a communication-aware graph model (Zhao et al., 2021; Hu et al., 2021; Dong and Zhang, 2022; Long et al., 2023; Singhal et al., 2024; Varrone et al., 2024; Birk et al., 2025). They return spot or cell domains, embeddings or niches. Benchmarks of such methods evaluate domain recovery, stability, spatial continuity and generalisability with measures such as ARI and NMI. A large multi-technology benchmark found that no single method was best across all datasets and that the optimum depended on the data and platform (Kang et al., 2025). Other benchmarks evaluate clustering, alignment and integration through multiple accuracy and contiguity metrics (Hu et al., 2024), and a recent explanatory benchmark examines drivers of domain-detection performance (Descoeudres et al., 2026).

<!-- P-INT-04 -->

Domain recovery and boundary-edge ranking are not interchangeable estimands. A method can recover domains well while its induced boundary ranking depends on how the posterior is converted into an edge score. In a targeted primary-literature audit (Methods; not a systematic review), we did not identify a study that held a domain posterior fixed, systematically varied an edge-level boundary-score construction, and evaluated transportability across aligned simulation and pathology-labelled cohorts. Existing boundary methods have generally evaluated one boundary or region definition, and existing benchmarks primarily score domain identification. This narrow gap—not the broad claim that prior work ignores boundaries—motivates the present audit.

<!-- P-INT-05 -->

We therefore separated two choices: the posterior source (q_init, q_iso, q_aniso) and the boundary-score construction. We compared four pre-specified edge scores: D (domain disagreement), A (affinity-weighted expected disagreement), P (tumour-state disagreement), and C (D multiplied by the absolute marker-field difference). We evaluated them in aligned simulation, in pathologist-annotated HER2ST sections, and in patient-level analyses of OSCC, CRC and breast cancer cohorts, including sensitivity label sets. We also evaluated three published spatial-domain methods on matched inputs at fixed domain numbers, and examined candidate explanations for the observed failure of simulation ordering to transport. We did not calibrate boundary probabilities, estimate a physical margin width, or establish a mechanism; the manuscript is a transportability audit, not a model-competition report.

## Results

### 1. Factorial decomposition in aligned simulation

<!-- P-R1-01 -->

To separate posterior source from score construction, we evaluated a factorial in 120 aligned simulated datasets (three geometries × four τ values × ten seeds). The score supplied to the model in simulation was a noisy version of the true malignant field (m_true + N(0,0.15)), whereas cohort analyses used a tumour/stroma marker score; transport between these settings therefore mixes a score-input change with a construction change. Three posterior sources (q_init, q_iso, q_aniso), four edge-score constructions (D, A, P, C) and five node aggregations were compared. The primary simulation estimand was the ROC-AUC for unordered grid4 edges whose endpoints differed in sign. With q_aniso at edge level, mean AUCs were P 0.9593, C 0.8268, A 0.7796 and D 0.6948 (Fig. 2A; Supplementary Table 1).

<!-- P-R1-02 -->

Anisotropic coupling improved D over isotropic coupling (0.6948 vs 0.5963; Δ +0.0985, 95% bootstrap CI +0.0906 to +0.1067, 120/120 datasets positive), A (0.7796 vs 0.7544; Δ +0.0252, CI +0.0220 to +0.0284, 107/120) and C (0.8268 vs 0.7911; Δ +0.0357, 119/120), but did not improve P (0.9593 vs 0.9618; Δ −0.0024, 41/120 positive). These are aligned-simulation contrasts, not claims about external superiority. Under node-adjacency truth, q_aniso−q_iso remained positive for D, A and C but negligible for P (Fig. 2B; Supplementary Table 1).

<!-- P-R1-03 -->

Posterior source interacted with score. q_init gave the highest mean simulation AUC for A (0.8497) and C (0.8662), whereas q_aniso was best for D (0.6948) and q_init was weak for D (0.3757). Aggregation also changed construction performance: max_k6 improved over mean_k6 for D (+0.0263; 95% CI +0.0221 to +0.0303) and A (+0.0193; +0.0170 to +0.0215), whereas C was insensitive (+0.0001; −0.0027 to +0.0030); or_grid4 was below mean_k6 for D (−0.0059), A (−0.0070) and C (−0.0105). Thus, no single posterior source or aggregation was universally best.

<!-- P-R1-04 -->

Of 60 pre-specified posterior-source × edge-score × aggregation candidate cells, 25 improved simulation edge-level mean AUC by at least 0.01 and 20 also passed the tau strata, but 0/60 passed all four prespecified advancement gates, including the HER2ST gate. We therefore retained the factorial as a descriptive decomposition rather than selecting a redesigned candidate. The aligned-simulation ranking is not, by itself, evidence for an external best construction.

<!-- P-R1-05 -->

Additional simulation analyses were supplementary: boundary AUC varied strongly with score-input construction (anisotropic overall: marker 0.9356, oracle 0.8979, pc_selected 0.7840, pc1 0.7635), and anisotropic coupling was positive for all four score inputs; across eight prespecified marker/noise conditions (1,920 fits), anisotropic boundary AUC exceeded isotropic in every condition. Full condition-level detail and HER2ST panel re-scoring are reported in Supplementary Tables 3–4 and Supplementary Figs 2–3; these supplemental analyses do not change the primary simulation-to-cohort comparison.

### 2. Simulation ordering does not transport to HER2ST

<!-- P-R2-01 -->

The simulation ordering did not transport to HER2ST. Our HER2ST evaluation used 8 pathologist-annotated sections (of 36), comprising 3,481 labelled spots, 1,758 primary-positive spots and 759 primary boundary-truth spots. Both the score input (noisy true field in simulation versus marker score here) and the data generating process differed. At edge level under q_aniso, D−C was +0.0215 (7/8 sections positive) rather than −0.1320 in simulation, and P−D was −0.0467 rather than +0.2646. At section level, q_aniso−q_iso edge differences were small and not consistently positive: D +0.0204 (4/8), A +0.0131 (4/8), P +0.0086 (5/8) and C +0.0085 (4/8).

<!-- P-R2-02 -->

In the HER2ST pilot, anisotropic and isotropic models had mean primary boundary AUCs of 0.6084 and 0.5994 (mean difference +0.0089; median difference −0.0079; 3/8 sections positive), while tumour AUC was essentially equal (0.6727 vs 0.6722). The sensitivity-label boundary AUCs were 0.6214 vs 0.6093 (mean difference +0.0121; 4/8 positive). These are descriptive section-level summaries without CIs or p values.

<!-- P-R2-03 -->

Simple baselines and a pure disagreement score further limit a superiority reading. Across the 8 sections, marker-gradient and neighbour-contrast baselines scored 0.5370 and 0.5308 on primary boundary AUC, compared with 0.6084 for anisotropic MarginMRF. Three HER2ST D-like numbers must be kept distinct by score, aggregation and truth definition. The anisotropic boundary score 0.6084 is the node-level mean over k6 incident edges of C = D × clip(|m_field_i−m_field_j|/0.5, 0, 1) under q_aniso, evaluated against node-adjacency primary boundary truth (a spot with at least one opposite-label grid4 neighbour). The benchmark comparator D 0.6105 is the edge-level D = 1−Σ_k q_ik q_jk under the same q_aniso posterior, evaluated against unordered grid4 edge truth (endpoint primary-label difference), and is the exact value reused as the frozen reference in Results section 4. The pure q_aniso disagreement 0.6144 applies that same edge-level D formula but aggregates it to the node level as the mean over k6 incident edges, evaluated against node-adjacency truth like 0.6084. Thus 0.6105 and 0.6144 share the D edge formula and posterior but are not the same estimand (edge truth versus node aggregation and node truth), whereas 0.6084 and 0.6144 share aggregation and truth but differ in construction (C versus D); all three are means over the same 8 annotated sections. HER2ST sections also differed strongly in boundary prevalence and label composition: primary boundary prevalence ranged from 8.5% to 33.2%, and H1 was a low-prevalence outlier (52/613 boundary-truth spots; 90/613 primary-positive spots; anisotropic boundary AUC 0.5030).

<!-- P-R2-04 -->

Taken together, the simulation contrast signs did not carry to the 8 annotated HER2ST sections; q_aniso had no consistent section-level advantage, and the pure disagreement score tied the anisotropic score descriptively. These data do not identify a best construction at HER2ST, and section-level heterogeneity—not patient-level replication—is the relevant limitation (Fig. 3A–D; Supplementary Table 2).

### 3. External cohorts: cohort-dependent rankings and the D/A/C-versus-P anisotropy pattern

<!-- P-R3-01 -->

External evaluation used three patient-level analyses: OSCC primary (10 patients, 12 sections), CRC primary (6 patients, 12 sections) and breast S2 (6 patients, 6 sections). All summaries are means across eligible sections within patient, with patients as the unit; sections were never pooled as independent observations. Alias-inclusive summaries, including label-set aliases and breast rows with n=1 or n=2, are reported in the supplement and are not independent confirmations (Table 1; Supplementary Table 2). Breast S2 uses a tumour-containing-versus-non-tumour label definition and is a different estimand from the primary-label cohorts.

<!-- P-R3-02 -->

Among the three main patient-level analyses, the highest patient-mean q_aniso AUC construction differed. In OSCC primary (10 patients, 12 sections; A 0.6597, D 0.6565, C 0.6271, P 0.5735), A was highest; in CRC primary (6 patients, 12 sections; P 0.7055, C 0.6820, D 0.6031, A 0.5744), P was highest; in breast S2 (6 patients, 6 sections; P 0.6501, C 0.5798, D 0.5735, A 0.5600), P was highest. For OSCC primary, A−C (+0.0326 [95% CI 0.0168 to 0.0476]) and D−C (+0.0294 [0.0109 to 0.0492]) were positive; P−D was −0.0830 [−0.1457 to 0.0009] and A−D was +0.0032 [−0.0096 to 0.0163]. For CRC primary, A−C was −0.1077 [−0.1385 to −0.0698], D−C was −0.0789 [−0.1198 to −0.0460] and A−D was −0.0288 [−0.0516 to −0.0030], whereas P−D was +0.1023 [−0.0419 to 0.2452]. All four breast S2 contrasts had CIs crossing zero.

<!-- P-R3-03 -->

Across the primary-label cohorts (OSCC primary and CRC primary only; breast primary had n=1 and was excluded), every prespecified contrast range included zero: A−C from −0.1077 to +0.0326, D−C from −0.0789 to +0.0294, P−D from −0.0830 to +0.1023 and A−D from −0.0288 to +0.0032. C was not the highest-scoring D/A/P/C construction in these main analyses, but the scope has an exception: in CRC S1 (6 patients), C was highest among D/A/P/C (0.6874 vs D 0.6018, A 0.5884 and P 0.6350), although baselines remained higher. In CRC primary, S1 and S3, gradient baselines exceeded every D/A/P/C mean (baseline maximum vs best D/A/P/C: 0.729 vs 0.7055, 0.7412 vs 0.6874 and 0.729 vs 0.7055). In OSCC primary, both gradient baselines were below all D/A/P/C values (max 0.5375 vs 0.6597), while in breast S2 the baseline maximum was 0.5756 vs 0.6501. Baseline competitiveness is therefore cohort-dependent.

<!-- P-R3-04 -->

Anisotropic coupling showed a more consistent external pattern for scores retaining the domain-disagreement factor. In the three main patient-level analyses, patient-mean q_aniso−q_iso differences were positive for D, A and C in every cohort (D +0.0229/+0.0576/+0.0590; A +0.0225/+0.0600/+0.0583; C +0.0151/+0.0183/+0.0434 in OSCC/CRC/breast S2), whereas P was near zero or mixed (+0.0124/−0.0043/+0.0033). Alias-inclusive 12-group and 16-row summaries, including four-score posterior averages and the breast ERBB2 sensitivity panel, are placed in Supplementary Table 2 and were not treated as independent evidence; in CRC primary, q_init exceeded q_aniso for C (0.723 vs 0.682) and P (0.732 vs 0.705).

<!-- P-R3-05 -->

The external synthesis is therefore not a hierarchy: the highest-scoring construction depended on cohort and label definition; every primary-label cross-cohort contrast range (OSCC primary and CRC primary) included zero; C had a sensitivity exception; and baselines can exceed all four constructions. The one recurring directional pattern was that scores retaining a domain-disagreement factor (D, A, C) showed more consistent anisotropic-coupling gains than P. These are descriptive patient-mean rankings, not proof of a best score; multiple label sets and small patient counts preclude universal selection (Fig. 4A–D; Table 2; Supplementary Table 2).

### 4. Matched-input, fixed-K benchmark against three published spatial-domain methods

<!-- P-R4-01 -->

We evaluated three locally installed published spatial-domain methods—BayesSpace 1.18.4, SpaGCN 1.2.2 and GraphST 1.1.1—on matched inputs at fixed domain numbers K=4 (primary) and K=2 (sensitivity). The 38 primary-analysis sections comprised 8 HER2ST sections and 30 external sections (OSCC primary 10 patients, CRC primary 6, breast S2 6); 3 methods × 38 sections × 2 K gave 228 fits, all 228 of which produced domain labels, with 227/228 section-method-K primary AUCs defined. The single undefined AUC was BayesSpace at K=2 in one CRC section, which returned a 690:1 two-domain partition with zero hard-label disagreement on every frozen edge; following the prespecified rule it was reported as undefined and not imputed, leaving 5 of 6 patients in that paired comparison. This is a matched-input, fixed-K benchmark, not a native end-to-end pipeline comparison and not a comprehensive benchmark of the field. Cottrazm and TUSCAN were excluded because local H&E images and their packages were unavailable, and Synora and SPIAT because cell-level inputs were unavailable. Three asymmetries govern every reading of the comparison: MarginMRF D is a continuous disagreement score whereas the benchmark primary estimand is binary hard-label disagreement, whose AUC is tie-limited; MarginMRF's q is coupled to a tumour/stroma marker score whereas the three methods received expression and coordinates only; and all three methods were adapted to matched inputs at fixed K (BayesSpace all-gene PCA, SpaGCN k-means initialization without histology, GraphST matched highly-variable-gene marking and non-centred scaling).

<!-- P-R4-02 -->

Under the prespecified hard-label estimand, the three domain methods induced edge rankings below anisotropic MarginMRF D in 23 of 24 method×cohort×K cells; the sole positive point estimate was SpaGCN in CRC primary at K=4 (+0.0464; 95% patient-bootstrap CI −0.0109 to +0.1037, spanning zero). At K=4, HER2ST mean AUCs were BayesSpace 0.5438, SpaGCN 0.5914 and GraphST 0.5802 versus D 0.6105 and the frozen best gradient 0.5473; OSCC primary means were 0.5751, 0.5596 and 0.5587 versus D 0.6565 and best gradient 0.5375; CRC primary means were 0.5695, 0.6496 and 0.5460 versus D 0.6031 and best gradient 0.7289; breast S2 means were 0.5073, 0.5362 and 0.5338 versus D 0.5735 and best gradient 0.5756. Frozen best-gradient baselines exceeded all three methods in CRC and breast S2 at both K values. In OSCC primary, all six method×K mean differences versus D were negative and all six bootstrap intervals lay below zero. Domain-recovery ARI against the binary pathology label was a separate descriptive secondary outcome and is reported in Supplementary Fig. 4; it is not tumour-segmentation accuracy and did not enter any comparison (Fig. 4E; Supplementary Table 6).

<!-- P-R4-03 -->

The prespecified SpaGCN soft-D secondary result isolates the construction effect within one published posterior using the same D formula as MarginMRF. At K=4, SpaGCN hard-label AUC rose from 0.5914 to soft 0.6233 in HER2ST (above D 0.6105), from 0.6496 to soft 0.6888 in CRC (above D 0.6031), from 0.5362 to soft 0.5721 in breast S2 (approximately equal to D 0.5735), and from 0.5596 to soft 0.5953 in OSCC (still below D 0.6565). SpaGCN soft-D means at K=2 were 0.5305 in HER2ST, 0.6037 in OSCC, 0.5025 in CRC and 0.6457 in breast S2, alongside the full K=2 cells and ARI in Supplementary Fig. 4. These are uncalibrated DEC responsibilities, not calibrated probabilities, and no soft assignments were fabricated for BayesSpace or GraphST. Within a single published posterior, changing only the edge-score construction narrowed or reversed the gap to MarginMRF D in HER2ST and CRC. The permitted summary is therefore descriptive: hard partitions from three domain methods induced edge rankings below soft D in 23/24 cells, gradient baselines remained higher in CRC and breast S2, and SpaGCN soft D narrowed or reversed the gap in HER2ST and CRC. No method is declared superior.

### 5. Candidate explanations tested and not confirmed

<!-- P-R5-01 -->

We next asked whether the simulation-to-HER2ST reversal could be attributed to one factor. In a 13-regime transportability simulation, quality-weak and independent-Voronoi regimes each reversed one contrast only; only the combined weak-score, independent-domain regime reversed both. Single-factor reversals did not reproduce the joint reversal, and no candidate advanced from this screen. Transportability failure was therefore multifactorial (Fig. 5D; Supplementary Table 1).

<!-- P-R5-02 -->

We tested the score-AUC moderator hypothesis in the 22 external patients in a post hoc analysis. Pooled Spearman correlations were −0.072 (p=0.751) for score tumour AUC with P−D and −0.313 (p=0.156) with D−C; median score AUC did not separate sign groups, and within-cohort correlations were small and non-significant (all p≥0.40). The score-AUC moderation hypothesis was not supported (Fig. 5A; Supplementary Table 5).

<!-- P-R5-03 -->

In an expanded truth-sign simulation (360 datasets), P−D was positive in 350/360 datasets (mean +0.231); score SNR rather than τ or geometry dominated the D−C sign-flip pattern. Band-exclusion label variants reached ceiling and cannot be interpreted as a structural mechanism. Regime means, eta-squared values and sign-flip strata are reported in Supplementary Table 5 (Fig. 5B).

<!-- P-R5-04 -->

We tested the affinity-mismatch hypothesis in a 240-dataset simulation. Pooled mean P−D declined from 0.1959 to 0.1678 across delta levels but never crossed zero (minimum cell mean 0.1408; 0/24 cell means and 0/240 datasets negative), while D AUC was nearly unchanged (0.7634 to 0.7679). The prespecified gate failed; no proxy threshold was frozen and no external patient check was performed. This null does not falsify the OSCC hypothesis; it leaves the mechanism unconfirmed (Fig. 5C).

<!-- P-R5-05 -->

Finally, the width estimator was not a supported endpoint. Apparent τ estimates were strongly biased and spacing-dependent, and no ground-truth boundary width exists here, so these are apparent estimators and not a calibrated boundary width (Supplementary Fig. 1; Supplementary Table 3).

<!-- P-R5-06 -->

Across these analyses, no candidate explanation was confirmed: the expanded simulation was multifactorial, the score-AUC moderator did not separate contrasts, the label-variant differences were ceiling-limited, and the affinity-mismatch gate failed. These are bounds on interpretation, not evidence for an alternative mechanism.

## Discussion

<!-- P-DISC-01 -->

The central result is that a domain posterior does not by itself yield a transportable boundary ranking. In aligned simulation, q_aniso gave a clear ordering and anisotropic coupling improved D, A and C. On the 8 annotated HER2ST sections, the signs of D−C and P−D changed; across the three main patient-level cohorts, the highest patient-mean construction differed, every primary-label cross-cohort contrast range (OSCC primary and CRC primary) included zero, and a sensitivity label set made C highest among D/A/P/C. The only recurring directional pattern was that scores retaining a domain-disagreement factor (D/A/C) showed more consistent anisotropic-coupling gains than P. Crucially, simulation supplied a noisy version of the true malignant field as the score input whereas cohorts used a tumour/stroma marker score, so simulation-to-cohort transport confounds a score-input change with the setting change; within-setting factorial and fixed-posterior comparisons do isolate construction.

<!-- P-DISC-02 -->

The comparison with prior work is complementary rather than competitive. Cottrazm's BoundaryDefine already defines tumour-boundary spots, TUSCAN segments tumour regions, Synora scores boundary cells, and SPIAT and stLVG provide margin or angle-aware spatial tools (Xun et al., 2023; Zang et al., 2026; Li et al., 2026; Feng et al., 2023; Lou et al., 2025). Those methods answer different questions and operate at different units. Similarly, spatial-domain benchmarks evaluate domain recovery and continuity rather than edge-boundary transportability (Kang et al., 2025; Hu et al., 2024; Descoeudres et al., 2026). Our contribution is to hold the posterior fixed conceptually and ask whether alternative edge-score functions travel. This is a narrow gap and not a priority claim.

<!-- P-DISC-03 -->

Several observations weaken any single-score narrative. Ranking depends on cohort and label definition, and the CRC S1 exception shows the danger of extending an observed regularity beyond its prespecified scope. In CRC, gradient baselines exceeded all four constructions; in OSCC, they did not. The HER2ST sections were heterogeneous, with a low-prevalence outlier. In addition, q_init beat q_aniso for CRC primary C and P, so even the most consistent posterior source in average does not dominate pointwise. Reports should therefore name the cohort, label set, posterior source, score input and score construction rather than declare a general best construction.

<!-- P-DISC-04 -->

Mechanistic explanations remain unresolved. The expanded simulation showed multifactorial reversals, the post hoc score-AUC moderator was not supported, an SNR-dominated pattern for D−C coexisted with label-variant ceiling artefacts, and the affinity-mismatch gate failed. These null results do not falsify a real OSCC affinity-related hypothesis; they show that this operationalization did not confirm it. The tau estimator was biased and spacing-dependent and was not treated as a physical width.

<!-- P-DISC-05 -->

The matched-input, fixed-K benchmark of three published spatial-domain methods must be read under three asymmetries. First, hard-label disagreement is a tie-limited binary edge score, whereas MarginMRF D is continuous; AUC differences are not like-for-like. The prespecified SpaGCN soft-D result applies the same D construction to one published posterior and materially changed the ranking without changing the model. Second, MarginMRF's q is coupled to a tumour/stroma marker score, whereas BayesSpace, SpaGCN and GraphST received expression and coordinates only; any D advantage is confounded with this prior information. Third, documented input adaptations and fixed K mean this is not a native end-to-end pipeline comparison; Cottrazm, TUSCAN, Synora and SPIAT were excluded for lack of local histology or cell-level inputs. Across 24 method×cohort×K cells, hard partitions from the three methods induced edge rankings below soft D in 23, the sole positive point estimate was SpaGCN in CRC at K=4 (+0.0464; 95% CI −0.0109 to +0.1037), and frozen best-gradient baselines exceeded all three methods in CRC and breast S2. One BayesSpace K=2 fit gave a degenerate 690:1 partition with an undefined AUC, reported without imputation. No method superiority is established.

<!-- P-DISC-06 -->

A reporting checklist follows directly from these findings. Any boundary-ranking claim should state five elements: (i) the posterior source and how it was fitted, (ii) the exact edge-score construction and aggregation, (iii) the score input supplied to the model, (iv) the cohort and pathology label set, and (v) the unit of replication (section or patient, with the number of contributing units). It should also state whether the estimand is hard-label or soft disagreement and, for a published-method comparison, the domain number and matched-input adaptations. Reporting only an AUC without these fields makes cross-study comparison uninterpretable, as the SpaGCN hard-versus-soft contrast shows within one dataset. Undefined AUCs from degenerate partitions should be reported as missing with their cause rather than imputed, and patient-level uncertainty should retain the contributing patient count.

<!-- P-DISC-07 -->

What would change the conclusion is specific rather than generic. A marker-free MarginMRF posterior evaluated on identical inputs would separate the contribution of marker coupling from that of anisotropic construction. Calibrated soft assignments from published methods, or a formally calibrated version of our own posterior, would permit a like-for-like soft-disagreement comparison. Native-pipeline runs with histology, native gene selection and method-specific domain-number selection would test whether the matched-input findings hold end to end, while a prespecified independent prospective pathology cohort with a frozen score and threshold would test transportability without post hoc label-set exploration. An independent boundary-width reference would be needed to move from edge discrimination to margin width. Probability calibration, an independent prospective pathology cohort and a boundary-width reference remain outside this audit.

<!-- P-DISC-08 -->

ARI against a binary pathology label with K=4 domains is not tumour-segmentation accuracy and measures a different target from edge-level boundary ranking. The hard-versus-soft SpaGCN comparison shows that construction changes the edge ranking even when domain recovery is fixed; these results should not be used to rank spatial-domain methods for boundary detection.

<!-- P-DISC-09 -->

Why does the hard-versus-soft distinction matter so much numerically? Hard-label edge disagreement assigns the same value to every pair of spots in different hard domains, regardless of how confident the posterior is at either endpoint. When a method produces uncertain or nearly balanced responsibilities, thresholding to hard labels discards the ordering information that a continuous D score preserves, and the resulting binary predictor has many ties; ROC-AUC on such a predictor is constrained in a way that a continuous score is not. The SpaGCN comparison holds the posterior fixed and changes only this mapping: at K=4, hard-label AUC rose from 0.5914 to soft 0.6233 in HER2ST (above MarginMRF D 0.6105) and from 0.6496 to soft 0.6888 in CRC (above D 0.6031). These jumps cannot be attributed to a better spatial-domain model or to extra features; they are construction effects. In OSCC, soft D remained below MarginMRF D, showing that construction alone does not erase every cohort difference.

<!-- P-DISC-10 -->

The remaining asymmetry is prior information. Because MarginMRF's scalar field couples q to a tumour/stroma marker score, its advantage under the hard-label estimand is inseparable from that coupling; the three benchmark methods saw expression and coordinates only. Separating the two requires giving benchmark methods comparable marker-informed inputs or removing the marker term from MarginMRF at fixed everything else. Until then, the benchmark is an audit of how published hard partitions convert into boundary edge rankings under matched inputs, not evidence of method superiority. A boundary claim is a joint statement about posterior, construction, score input, label set and unit.

## Methods

### Design and evidence boundary

<!-- P-METH-01 -->

All primary analyses reported here derive from the frozen analysis plan and dataset registry. No model refits, new outcome analyses, moderator searches, threshold analyses or cohort downloads were performed for the primary manuscript analyses; the published-method benchmark was executed later under a separately accepted, outcome-blind protocol. The literature audit is a targeted primary-source review conducted on 2026-12-21; its search strategy, records and verification levels are reported in the supplementary audit tables. Section-level and patient-level units are kept distinct throughout.

### Simulation

<!-- P-METH-02 -->

Simulated tissues were square lattices on [−1,500, 1,500] µm at 100-µm spacing (31×31 = 961 locations). The signed distance d was defined by one of three geometries: compact, d=r−800; infiltrative, d=r−[700+180 sin(3θ)+90 sin(7θ+0.7)]; and multifocal, the minimum of distances to circles centred at (−450,0) and (500,200) with radii 550 and 450 µm. The tumour field was m_true=−tanh(d/τ) with τ∈{25,75,150,300} µm. A 12-factor latent representation included field, band and four-domain components; 60 genes were generated with Gaussian loadings scaled by 0.7 (first five factors ×1.6), Gaussian noise (sd 0.35), and a 0.7/0.3 mix with the four-neighbour mean. A noisy malignant score m_true+N(0,0.15) was supplied to the model. The factorial crossed three geometries, four τ values and ten seeds (120 datasets).

<!-- P-METH-03 -->

Primary simulation truth was an unordered grid4 edge being boundary-positive when its endpoints had opposite signs of d; node-adjacency truth marked a spot with at least one opposite-sign grid4 neighbour, and node-band truth was |d|≤100 µm. These were kept separate and not pooled. Four edge scores and five node aggregations were evaluated; the primary estimand was edge-level AUC. Edge-level q_aniso contrasts used percentile bootstrap 95% CIs (10,000 resamples, seed 0) over datasets.

### HER2ST and external cohorts

<!-- P-METH-04 -->

The HER2ST evaluation (Andersson et al., 2021) used 8 pathologist-annotated sections (A1, B1, C1, D1, E1, F1, G2, H1) from the 36-section source; the section was the analysis unit throughout. The primary label was invasive cancer versus all other labels; the sensitivity label additionally counted cancer in situ as positive. A spot was boundary_true when it had a grid4 neighbour of the opposite label; the edge truth was an unordered grid4 edge with opposite labels. The labelled evaluation set included 3,481 spots, 1,758 primary-positive spots and 759 primary boundary-truth spots. The 200-µm array spacing defined the grid4 coordinates and edges. Section-level AUCs were descriptive; no section-level CIs or p values were computed.

<!-- P-METH-05 -->

HER2ST preprocessing normalized each spot's counts to 10,000, applied log1p, selected the top 2,000 variable genes (variance, ddof=0) while always retaining the marker panel, and excluded zero-library spots. The marker score was the mean z-scored expression of six tumour markers (EPCAM, KRT8, KRT18, KRT19, CDH1, ERBB2) minus the mean of six stromal markers (COL1A1, COL3A1, DCN, LUM, ACTA2, PDGFRA), with z-scores across fit spots. Spot selection followed the pathologist-annotated selection file; labels did not enter model fitting.

<!-- P-METH-06 -->

External evaluation used three cohorts: OSCC (Arora et al., 2023; 10 patients, 12 sections), CRC (Valdeolivas et al., 2024; 6 primary-eligible patients, 12 sections; the source had 7 patients/14 sections and one non-neoplastic sample was excluded) and breast (Wu et al., 2021; 6 patients, 6 sections). OSCC patient mapping came from the article supplement and GEO characteristics, CRC mapping from publication Table 1, and breast mapping from file metadata. Primary labels were unambiguous tumour versus unambiguous non-tumour; mixed categories and artifacts were excluded. Four prespecified label sets were used: primary; S1 (tumour vs stroma only); S2 (tumour-containing mixed categories counted as tumour); and S3 (additional DCIS-positive for breast). OSCC S2/S3 and CRC S3 are aliases of primary. The 16 cohort × label-set × panel rows include these aliases and breast rows with n=1 or n=2; they are not independent.

<!-- P-METH-07 -->

External preprocessing matched a log1p(count/total×10,000) transform, top-2,000 HVG selection with marker genes always retained, and a marker score computed from per-gene z-scores across fit spots (mean tumour-side minus mean stromal-side). The epithelial_primary panel contained tumour markers EPCAM, KRT8, KRT18, KRT19 and CDH1, and stromal markers COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA and ACTA2. The breast_erbb2_sensitivity panel added ERBB2 to the tumour side. External coordinates were array_col×50 and array_row×50√3 µm; hex edges followed the six Visium offsets and required both endpoints to be labelled. Eligibility required at least 100 labelled spots, 20 positive, 20 negative and 10 boundary edges. Edge truth was an endpoint label difference.

<!-- P-METH-08 -->

Section-level AUCs were averaged within patient before cohort summaries (patient-first aggregation); sections were not pooled across patients or cohorts, and no cross-cohort pooled estimate was formed. Prespecified AUC contrasts were A−C, D−C, P−D and A−D. Uncertainty was a patient-level percentile bootstrap (10,000 resamples, seed 0, within cohort); analyses with fewer than 8 patients were descriptive, and all patient values and sign counts were retained. Cross-cohort ranges are minimum-to-maximum cohort patient-mean contrasts (breast primary n=1 excluded). No p-value-based selection was used.

### Fixed encoder and domain posterior

<!-- P-METH-09 -->

Let X be the spots × genes expression matrix after preprocessing. Each column (gene) was standardized to zero mean and unit variance; X=USV^T; the embedding was H=U[:, :6] * S[:6], with each column of H divided by its standard deviation. Two smoothing passes then set H←0.5H+0.5MH, where M averages the k=6 nearest-neighbour spots (Euclidean distance) per spot. This encoder is fixed: it has no trainable parameters, unlike parameter-learning hidden-MRF segmentation (Zhang et al., 2001).

<!-- P-METH-10 -->

The model's scalar field was initialized from a continuous score s. Let (q2,q98) be its 2nd and 98th percentiles; m0=clip(2(s−q2)/max(q98−q2,10⁻⁸)−1,−1,1). In simulation, s was the simulator's noisy malignant score; in HER2ST and external cohorts, s was the marker score. Four-domain KMeans (k=4, n_init=10, random_state=0; simulation fits used the simulation seed) initialized centroids c_k on H.

<!-- P-METH-11 -->

With δ_ik=2||h_i−c_k||²/median_{j,l}||h_j−c_l||² and affinity a_k equal to the mean m0 over KMeans cluster k (0 if empty), the initial posterior was q_init,ik ∝ exp[−δ_ik−λ_c(m0_i−a_k)²], with λ_c=0.6. The mean-field iteration used q_ik ∝ exp[−δ_ik−λ_c(m0_i−a_k)²+Σ_{j∈N_i}β_ij q_jk], initialized at q_init, for at most 40 iterations and stopped when max_i,k|q_new−q| <10⁻⁶. q_iso used uniform β_ij=β0=0.45; q_aniso used the anisotropic weights below. q_init is the pre-message posterior and was common to both fits. The update is a mean-field approximation to the MRF posterior (Besag, 1974; Jordan et al., 1999).

<!-- P-METH-12 -->

Anisotropic weights were built for directed k6 edges. Define f_ij=||h_i−h_j||, m_ij=|m0_i−m0_j|, and gate g_ij=[1+exp(−(1.2(f_ij−median(f))/(sd(f)+10⁻⁸)+2m_ij−0.5))]⁻¹. Let G_i be the least-squares gradient of m0 from the k=6 neighbour differences (fallback least squares if singular), n_i=G_i/||G_i||, u_ij=(x_j−x_i)/||x_j−x_i|| and c_ij=|u_ij·n_i|. Then w_ij=(1−g_ij)exp(−κc_ij), with κ=1.5, and β_ij=β0 w_ij/mean(w), β0=0.45. This downweights edges across strong expression transitions and retains coupling for edges perpendicular to the local marker gradient. Anisotropic pairwise penalties have precedent in MRF segmentation (Chen et al., 2019); the gated formulation is study-specific. All constants were fixed a priori; no parameter was learned.

<!-- P-METH-13 -->

For each q source, m_field_i=0.7m0_i+0.3Σ_k q_ik a_k. The m_field gradient baseline used |m_field_i−m_field_j| (q_aniso); the marker gradient baseline used |s_i−s_j|. Both were prespecified edge-level comparators.

### Boundary-score constructions, graphs and aggregation

<!-- P-METH-14 -->

All four edge scores are functions of q, affinity a and m_field. For edge (i,j): D_ij = 1 − Σ_k q_ik q_jk. A_ij = Σ_{k,l} q_ik q_jl |a_k−a_l|/(max a−min a) when the range is positive (otherwise 0, flagged). P is a tumour-state disagreement, not a product score: with w_k=clip((a_k+1)/2,0,1) and p_i=Σ_k q_ik w_k, P_ij=p_i(1−p_j)+(1−p_i)p_j. C_ij=D_ij clip(|m_field_i−m_field_j|/0.5,0,1). This pairwise disagreement formulation follows a Potts-type MRF prior (Potts, 1952; Geman and Geman, 1984). Each score was clipped to [0,1]. q_init, q_iso and q_aniso were each combined with the same formulas (using the matching m_field) to define 12 q×score settings.

<!-- P-METH-15 -->

Node aggregations over directed edges were: mean_k6 and mean_grid4 (mean), max_k6 (maximum), and or_k6/or_grid4 (1−∏(1−e_ij)). For mean_grid4/or_grid4, isolated spots were set to 0. Node-adjacency truth in simulation was a node with any opposite-sign grid4 neighbour; node-band truth was |d|≤spacing. These distinct estimands were not pooled. Node-level results were secondary; edge-level AUC was the primary estimand.

### Baselines, statistics and exploratory analyses

<!-- P-METH-16 -->

Two edge-level gradient baselines were prespecified: |marker score_i−marker score_j| and |m_field_i−m_field_j| using q_aniso. A nine-method HER2ST baseline panel (including marker gradients, GMM2, KMeans4 domain disagreement and anisotropic/isotropic MarginMRF variants) informed baseline selection before external evaluation; Results reports the two prespecified simple gradients and pure q_aniso domain disagreement. Baseline performance was descriptive.

<!-- P-METH-17 -->

ROC-AUC was the primary discrimination measure; AUPRC was secondary. Bootstrap confidence intervals were percentile intervals from 10,000 patient-level resamples (seed 0, within cohort) for prespecified contrasts; with fewer than 8 patients, individual patient values and sign counts are retained in the source tables and intervals are descriptive. We did not apply multiple-testing corrections. Moderator Spearman correlations were post hoc and unadjusted, with two-sided p values reported descriptively only.

<!-- P-METH-18 -->

The candidate-explanation analyses were simulation-only except for one post hoc external check. A 13-regime transportability simulation used 120 datasets per regime (1,560 datasets; fixed loadings) and q_aniso edge AUC; quality λ levels 0, 0.6, 1.2 and 2.0 gave score tumour AUC 1.000, 0.988, 0.915 and 0.805. An expanded truth-sign simulation crossed geometry (3), τ (4), score-SNR level (3) and seed (10), giving 360 datasets and Delaunay edges, plus band-exclusion variants (100 and 200 µm). Cell means (108 cells) were summarised with one-way eta² and sign-flip counts. An affinity-mismatch simulation crossed geometry (3), δ score SD (0, 0.5, 1.0, 1.5) and edge fraction (0.2, 0.4) at τ=150 µm and medium SNR, generating 240 datasets; its prespecified gate required P−D to become negative at δ=1.5, D to be approximately stable, and A to remain between D and P. No proxy threshold was frozen because the gate failed.

<!-- P-METH-19 -->

A post hoc external moderator check used patient-level marker-score tumour AUC and contrasts in the 22 patients (OSCC primary 10, CRC primary 6, breast S2 6). Spearman correlations were computed pooled and within cohort for the prespecified moderator set; the pooled analysis mixes label definitions and is hypothesis-generating. The tau estimator was recorded as an apparent width: τ_est=1/median(|∇m_field|) over spots with |m_field|<0.35 (requiring at least 10), with a corrected variant using the 98th–2nd percentile amplitude divided by 2 and then by the band median gradient; a profile estimator fitted m(s)=b−a tanh(s/τ) (s_max=800 µm) in a separate τ-profile analysis. HER2ST apparent tau values used spacing 200 µm. No width ground truth was available.

### Reproducibility and literature-audit report

<!-- P-METH-20 -->

Analysis settings are recorded in frozen configuration files; dataset keys and accessions are listed in the cohort table; frozen summaries, scripted diagnostics and source-data tables are held in the project workspace. The analysis environment recorded Python 3.12.7 with numpy 2.2.6, scipy 1.13.1, pandas 2.3.3, scikit-learn 1.6.1 and matplotlib 3.9.3; requirements are not pinned. Seeds were 0–9 for simulation datasets, 0 for HER2ST/external model fits, and 0 for patient bootstrap. A public analysis-code repository and archive DOI are available; the code licence is declared in Data and code availability.

<!-- P-METH-21 -->

The literature audit used Europe PMC (including NCBI/PMC full text), OpenAlex, Crossref, publisher pages and official documentation on 2026-12-21. Query strings, sources and DOI-verification steps are recorded in the supplementary search log; the 25 included records and verification levels are in the supplementary audit table. This was a targeted search, not a systematic review; no priority or bibliometric claim is made.

### Figure and table callouts

<!-- P-METH-22 -->

Figure and table callouts follow the accepted plan with the lead-requested correction: Fig. 2 contains simulation panels only, and the HER2ST comparison formerly sketched as a Fig. 2 panel is placed in Fig. 3. Fig. 1 is the conceptual schematic; Fig. 3 is HER2ST; Fig. 4 is external-cohort evidence, including a new benchmark panel showing K=4 cohort means with MarginMRF D, best-gradient reference markers and SpaGCN soft D as a distinct marker, with patient/section points where source data allow; Fig. 5 is candidate explanations. Table 1 describes cohorts and labels; Table 2 lists external absolute AUCs and prespecified contrasts. Supplementary Fig. 4 shows K=2 cells, ARI and the undefined-AUC failure detail; Supplementary Tables 1–5 provide the simulation, external, tau, panel and post hoc detail described in the Results callouts.

### Published-method benchmark

<!-- P-METH-23 -->

Three locally installed packages were evaluated on a frozen matched-input snapshot: BayesSpace 1.18.4 (R/Bioconductor), SpaGCN 1.2.2 and GraphST 1.1.1 (Python). Each section used the same fit spots, selected genes, log-normalised expression matrix and coordinates as the frozen MarginMRF evaluation, adapted only through documented package input paths: BayesSpace received all 2,005 matched genes through its skip-PCA route (ST platform for HER2ST square grid4, Visium platform for external hex grid; nrep=50000, burn.in=1000, thin=100, q=K, d=15, model=t); SpaGCN ran without histology with k-means initialization at n_clusters=K, num_pcs=50 and coordinate-scale-aware length-scale search; GraphST marked matched genes as highly_variable to bypass its own HVG reselection, used non-centred max-10 scaling and training seed=0, with fixed mclust clustering. Domain number was fixed at K=4 (primary) and K=2 (sensitivity), with one prespecified seed per method and section and no outcome-based tuning. Labels never entered fitting, domain-number selection, seed selection or failure handling. The primary estimand was hard-label edge disagreement, scored as 1 when endpoint hard domain labels differed and 0 otherwise, evaluated on the same frozen edges and truth as MarginMRF. SpaGCN's native soft responsibilities were used only for the prespecified soft-D secondary outcome (D=1−Σ_k q_ik q_jk), and adjusted Rand index against the binary pathology label on labelled spots was a separate descriptive secondary outcome. All protocol details, method versions, seeds and comparators were fixed before any benchmark outcome was computed. Exclusions (Cottrazm, TUSCAN, Synora, SPIAT) and comparator-selection timing are documented in the supplementary benchmark protocol.

## Data and code availability

<!-- P-AVAIL-01 -->

Public datasets and accessions are listed in Table 1 and the project dataset registry; source licences are recorded in the literature audit where verified. Processed data and results remain in the project workspace, and raw public data are not redistributed. [PLACEHOLDER: processed-data archive DOI, exact data licence for the OSCC Figshare record, and a reusable public repository remain unresolved.]

<!-- P-AVAIL-02 -->

Code is released under the MIT License (see the LICENSE file in the repository root). This licence applies to the code only; the third-party datasets are cited by accession and are not redistributed, and no rights in those datasets are granted. An archived snapshot is available through the concept DOI https://doi.org/10.5281/zenodo.25567635 (latest version); the initial submission snapshot is at https://doi.org/10.5281/zenodo.25567636 (superseded by later versions). Repository: https://github.com/tjogzt/MarginMRF. Frozen metrics and source-data tables are included in the archived release.

## Limitations

<!-- P-LIM-01 -->

Two limitations most change interpretation. First, the pathology-labelled cohorts are small and heterogeneous (OSCC primary 10 patients; CRC primary 6; breast S2 6; HER2ST 8 annotated sections; breast label-set rows with one or two patients are descriptive), and label and graph definitions differ. Second, the boundary scores were not calibrated as probabilities; they are heuristic rankings, not probability estimates.

<!-- P-LIM-02 -->

Further constraints are that section-level HER2ST results are not patient-level replication (the section-to-patient mapping was not re-audited here), no treatment, survival or immune-cell measurements were analysed, exploratory moderator p values were not multiplicity-corrected, and no boundary-width ground truth exists. Tau values are apparent estimators, not a physical width. The published-method benchmark was a matched-input, fixed-K comparison of three locally installed methods, not a native end-to-end pipeline comparison or a comprehensive field benchmark. Its primary hard-label estimand is tie-limited relative to continuous soft D; MarginMRF's q is coupled to a tumour/stroma marker score whereas the three benchmark methods received expression and coordinates only; and each method required documented input adaptations and fixed K. One of 228 fits produced a degenerate 690:1 partition with an undefined AUC, which was reported without imputation. Alias-inclusive external summaries were not treated as independent replication.

<!-- P-LIM-03 -->

Within these limits the evidence supports a transportability audit, not a universal boundary construction, a method superiority claim, or a mechanism. Probability calibration, a marker-free matched-posterior comparison, native-pipeline evaluation, an independent prospective pathology cohort and a boundary-width reference would be required before stronger claims.
