# EXP009 — simulation transportability and construct-validity decomposition

- Status: COMPLETE
- Date: 2026-12-20 (Asia/Shanghai)
- Task: docs/tasks/TASK009_exp009_simulation_transportability.md
- Communication: manual relay; archived bridge not used.
- Model used: DeepSeek Flash (deepseek-flash); DSH 0.2.1-rc.5.
- Actual permission preset: danger-full-access (standing waiver; recorded as-is).
- Environment: Python 3.12.7; numpy 2.2.6; pandas 2.3.3; scikit-learn 1.6.1; scipy 1.13.1; matplotlib 3.9.3.
- Seeds: simulation seeds 0-9; MarginMRF seed = simulation seed; bootstrap seed 0, 10000 resamples. q_init diagnostic from q_aniso fit.
- Git: not a git repository; no commit/push.

## 0. 中文摘要

按确认的 13-regime 参数表完成 1,560 个配对数据集（3 geometry × 4 tau × 10 seeds；每个 2 fits = 3,120 fits）。无调参、无新 score 变体、无 HER2ST 选优，无 boundary-score winner 选择。HER2ST 未重新 fit。

**机制结论（按预注册判读规则）：transportability failure 是多因素的（multifactorial）。** 单因素没有同时完成完整排序反号：quality_weak / quality_veryweak 将 D−C 从 baseline −0.1061 推到 +0.0167 / +0.0365，但 P−D 仍为正（+0.2701 / +0.2170，未一致下降）；domain_independent_voronoi 把 P−D 推到 −0.0758，但 D−C 仍为 −0.0557；annotation_smooth 是最强单因素衰减（D−C −0.0395、P−D +0.1304），但 D−C 仍是负向、属于 attenuation 而非 reversal；spacing_200 同样只部分衰减；expression_realism 和 annotation_majority_minregion 基本不改变基线方向。只有 combined_weak_independent 将两个对比同时反转：D−C **+0.0388**（95% CI 0.0312–0.0463；83.3% 数据集为正），P−D **−0.0528**（−0.0715 至 −0.0346；42.5% 为正）；相应 interaction 分别为 +0.1449（100% 正）与 −0.2819（0% 正），方向一致；而 combined_moderate_region 未通过（D−C −0.0421，P−D +0.2214）。按预定规则，这支持“无单因素足够、combined realistic 才反转 → 多因素”的结论，不推进任何 redesign candidate。

需要明确校准限制：预注册 quality ladder 从 marker strong（score tumour AUC 1.000）到 veryweak（0.805）；**仍未到达 HER2ST marker tumour AUC 0.6479 的弱度**。因此 score-quality 结果检验的是强到中等偏弱范围，不能声称完整复现 HER2ST 的 score quality；其余机制与 combined 结果不依赖这一 claim 才成立。

## 1. Regimes actually executed (exact parameter table)

Common: fixed-loading simulation (fixed_loadings=True, seed 20261219); extent_um=1500, n_genes=60, noise=0.35; geometries compact/infiltrative/multifocal; tau 25/75/150/300 (not rescaled); seeds 0-9; 120 datasets/regime; 2 fits (aniso+iso) per dataset. All MarginMRF settings fixed: n_domains=4, beta0=.45, kappa=1.5, lambda_couple=.6, n_iter=40, knn_k=6. q_aniso primary, q_iso secondary, q_init diagnostic. Domain amplitude: same fixed W, same one-hot domain columns (5-8), sum_k ||W_k||^2 identical across modes, no rescale. Dataset index geometry_index*40 + tau_index*10 + seed; aux RNG seeds as in the approved plan (quality 1,000,000+idx; smooth 2,000,000+idx; Voronoi 3,000,000+idx; overlap 4,000,000+idx; counts 5,000,000+idx).

| ID | regime | score input / quality | spacing×extent (spots) | domain mode | expression | evaluation labels |
|---|---|---|---:|---|---|---|
| R0 | baseline_oracle_100 | oracle malignant_score | 100×1500 (961) | current | E0 continuous | exact sign |
| R1 | marker_input | fixed 8+8 panel marker, λ=0 | 100×1500 (961) | current | E0 | exact sign |
| R2 | quality_moderate | marker + Qλ, λ=0.6 | 100×1500 (961) | current | E0 | exact sign |
| R3 | quality_weak | marker + Qλ, λ=1.2 | 100×1500 (961) | current | E0 | exact sign |
| R4 | quality_veryweak | marker + Qλ, λ=2.0 | 100×1500 (961) | current | E0 | exact sign |
| R5 | spacing_200 | oracle | 200×1500 (256) | current | E0 | exact sign |
| R6 | domain_tumour_stroma | oracle | 100×1500 (961) | tumour/stroma bands | E0 | exact sign |
| R7 | domain_independent_voronoi | oracle | 100×1500 (961) | independent Voronoi4 | E0 | exact sign |
| R8 | expression_realism | oracle | 100×1500 (961) | current | E_real | exact sign |
| R9 | annotation_smooth | oracle | 100×1500 (961) | current | E0 | L_smooth |
| R10 | annotation_majority_minregion | oracle | 100×1500 (961) | current | E0 | L_majority |
| R11 | combined_moderate_region | E_real marker + Qλ=0.6 | 200×1500 (256) | tumour/stroma | E_real | L_smooth |
| R12 | combined_weak_independent | E_real marker + Qλ=1.2 | 200×1500 (256) | independent Voronoi4 | E_real | L_majority |

Operational definitions exactly as confirmed: Qλ = zscore(marker)+λN(0,1). E0 = legacy continuous X (Z@W + N(0,0.35²), then 0.7 self +0.3 grid4-neighbour mean). E_real: W_eff = W + 0.35*1_12 v^T (v_g~N(0,1)), same noise/smoothing, then per-spot softmax logits -> p; L_i~LogNormal(log10000,0.5) clipped [1000,50000]; counts ~ NB(mean=L_i p_ig, dispersion .20), library normalize to 10k + log1p; marker panel fixed. L_smooth: d_ann=d+100*g_smooth (Gaussian-filtered iid N(0,1), sigma=200µm, standardised SD1), positive iff d_ann<0. L_majority: two 3×3 majority passes then 4-connected components <20 spots flipped, repeated. Domain modes: current legacy; tumour_stroma depth bands; independent Voronoi centres from fixed aux RNG. Exact sign is d<0.

## 2. Commands, environment, and validity gates

    python3 scripts/20_run_transportability_regimes.py > experiments/EXP009_simulation_transportability/EXP009_run_stdout_v01.txt 2> experiments/EXP009_simulation_transportability/EXP009_run_stderr_v01.txt
    python3 -m pytest -q > experiments/EXP009_simulation_transportability/EXP009_pytest_stdout_v01.txt 2> experiments/EXP009_simulation_transportability/EXP009_pytest_stderr_v01.txt

- Full run exit code 0; 1,560 datasets; 3,120 MarginMRF fits; 18,720 regime-metric rows; 1,560 calibration rows; 520 primary-contrast rows. Validation passed all finite AUC/AUPRC and cell counts.
- Full test suite: 28 passed, 111 warnings in 1.29s; 28 tests includes new tests/81_test_simulation_transportability.py (legacy fixed-loading simulator invariance, signed-distance convention, deterministic seeding, label prevalence sanity, domain-mode W invariance, expression-realism output).
- Legacy regression: simulate_exp009 baseline with current domains/E0/oracle is bit-identical to legacy simulate_margin(fixed_loadings=True) (X, malignant_score, signed_distance, m_true, domain_true) for all 12 geometry×tau checks. simulate_margin itself was not modified.
- All evaluation edges identical across D/A/P/C per dataset/regime; annotation labels are evaluation-only and never used for fitting/q/affinity/aggregation. No missing cells; grid4 isolated spots are absent in these full simulation grids.
- Warnings: 100800 stderr lines of RuntimeWarning (sklearn/Accelerate matmul, numpy mean-of-empty-slice). Known sklearn/Accelerate matmul RuntimeWarnings; no traceback, no failed assertion.
- No EXP001-EXP008 outputs were modified. OUTPUT_MANIFEST.csv appended from 66 to 81 data rows (15 EXP009 rows), prior 66 rows byte-identical.

| edge_score | EXP008 mean AUC | EXP009 fixed-loading baseline | delta (baseline − EXP008) |
|---|---:|---:|---:|
| D_disagreement | 0.694755 | 0.738288 | +0.043533 |
| A_affinity_expected | 0.779636 | 0.823555 | +0.043919 |
| P_tumour_state | 0.959314 | 0.967470 | +0.008156 |
| C_current_product | 0.826752 | 0.844425 | +0.017673 |

Baseline is fixed-loading, so it is an approximate anchor to EXP008 rather than an exact reproduction (all four differences are positive, 0.008–0.044 AUC); do not call it exact. In this fixed-loading baseline the order is P > C > A > D (same direction as EXP008) with D−C = −0.1061 (EXP008 −0.1320).

## 3. Calibration diagnostics (means over 120 datasets per regime)

| regime | corr m_true | score AUC exact | score AUC eval | m_field AUC eval | eval prev | edge prev | label agree | domain NMI | affinity range | q entropy | n spots |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| baseline_oracle_100 | 0.976 | 0.999 | 0.999 | 0.999 | 0.178 | 0.036 | 1.000 | 0.371 | 1.590 | 0.262 | 961 |
| marker_input | 0.985 | 1.000 | 1.000 | 1.000 | 0.178 | 0.036 | 1.000 | 0.371 | 1.689 | 0.261 | 961 |
| quality_moderate | 0.845 | 0.988 | 0.988 | 0.993 | 0.178 | 0.036 | 1.000 | 0.371 | 1.196 | 0.291 | 961 |
| quality_weak | 0.631 | 0.915 | 0.915 | 0.951 | 0.178 | 0.036 | 1.000 | 0.371 | 0.860 | 0.313 | 961 |
| quality_veryweak | 0.442 | 0.805 | 0.805 | 0.862 | 0.178 | 0.036 | 1.000 | 0.371 | 0.608 | 0.326 | 961 |
| spacing_200 | 0.975 | 1.000 | 1.000 | 1.000 | 0.171 | 0.071 | 1.000 | 0.376 | 1.604 | 0.318 | 256 |
| domain_tumour_stroma | 0.976 | 0.999 | 0.999 | 0.999 | 0.178 | 0.036 | 1.000 | 0.668 | 1.612 | 0.282 | 961 |
| domain_independent_voronoi | 0.976 | 0.999 | 0.999 | 0.999 | 0.178 | 0.036 | 1.000 | 0.063 | 0.986 | 0.284 | 961 |
| expression_realism | 0.976 | 0.999 | 0.999 | 0.999 | 0.178 | 0.036 | 1.000 | 0.371 | 1.596 | 0.262 | 961 |
| annotation_smooth | 0.976 | 0.999 | 0.978 | 0.987 | 0.181 | 0.039 | 0.961 | 0.371 | 1.590 | 0.262 | 961 |
| annotation_majority_minregion | 0.976 | 0.999 | 0.999 | 0.999 | 0.179 | 0.035 | 0.998 | 0.371 | 1.590 | 0.262 | 961 |
| combined_moderate_region | 0.831 | 0.983 | 0.961 | 0.973 | 0.172 | 0.074 | 0.965 | 0.671 | 1.225 | 0.399 | 256 |
| combined_weak_independent | 0.624 | 0.911 | 0.910 | 0.935 | 0.169 | 0.067 | 0.993 | 0.062 | 0.596 | 0.359 | 256 |

- The quality ladder achieved score tumour AUC 1.000 -> .988 -> .915 -> .805 and Pearson correlation with m_true .985 -> .845 -> .631 -> .442. **It did not reach the HER2ST reference marker tumour AUC .6479**; this is a declared limitation, not hidden or post-hoc tuned.
- Domain alignment NMI with exact inside is .371 for current, .668 for tumour/stroma, .063 for independent Voronoi; confirms the intended alignment manipulation. Label agreement with exact sign is .961 for smooth and .998 for majority-minregion; evaluation-label prevalence .181/.179 vs .178 baseline; boundary-edge prevalence .039/.035 vs .036.
- spacing_200 has 256 spots (vs 961), eval-label prevalence .171 and edge prevalence .071.

## 4. Primary contrasts and interactions (q_aniso edge AUC)

Difference = first score minus second score, mean over 120 paired datasets; interaction = regime contrast minus baseline contrast, paired by geometry/tau/seed. The table reports AUC only (full AUPRC/tau/geometry rows are in EXP009_primary_contrasts.csv). Bootstrap 95% CI is for overall contrast and interaction (seed 0, 10,000 resamples); no p values.

| regime | contrast | mean [95% CI] | median | frac>0 | interaction mean [95% CI] | interaction median | interaction frac>0 |
|---|---|---|---:|---:|---|---:|---:|
| baseline_oracle_100 | D_minus_C | -0.1061 [-0.1112, -0.1009] | -0.1104 | 0.000 | +0.0000 [+0.0000, +0.0000] | +0.0000 | 0.000 |
| baseline_oracle_100 | A_minus_C | -0.0209 [-0.0284, -0.0131] | -0.0338 | 0.225 | +0.0000 [+0.0000, +0.0000] | +0.0000 | 0.000 |
| baseline_oracle_100 | P_minus_C | +0.1230 [+0.1009, +0.1454] | +0.0592 | 1.000 | +0.0000 [+0.0000, +0.0000] | +0.0000 | 0.000 |
| baseline_oracle_100 | A_minus_D | +0.0853 [+0.0812, +0.0895] | +0.0809 | 1.000 | +0.0000 [+0.0000, +0.0000] | +0.0000 | 0.000 |
| baseline_oracle_100 | P_minus_D | +0.2292 [+0.2100, +0.2486] | +0.2034 | 1.000 | +0.0000 [+0.0000, +0.0000] | +0.0000 | 0.000 |
| marker_input | D_minus_C | -0.1561 [-0.1628, -0.1495] | -0.1617 | 0.000 | -0.0499 [-0.0585, -0.0416] | -0.0296 | 0.075 |
| marker_input | A_minus_C | -0.0619 [-0.0662, -0.0577] | -0.0621 | 0.000 | -0.0410 [-0.0506, -0.0316] | -0.0149 | 0.350 |
| marker_input | P_minus_C | +0.0562 [+0.0443, +0.0682] | +0.0258 | 0.958 | -0.0669 [-0.0776, -0.0561] | -0.0432 | 0.008 |
| marker_input | A_minus_D | +0.0942 [+0.0911, +0.0975] | +0.0915 | 1.000 | +0.0090 [+0.0073, +0.0106] | +0.0106 | 0.850 |
| marker_input | P_minus_D | +0.2122 [+0.1955, +0.2294] | +0.1923 | 1.000 | -0.0169 [-0.0202, -0.0137] | -0.0146 | 0.158 |
| quality_moderate | D_minus_C | -0.0329 [-0.0395, -0.0263] | -0.0302 | 0.225 | +0.0732 [+0.0664, +0.0801] | +0.0772 | 0.992 |
| quality_moderate | A_minus_C | +0.0590 [+0.0518, +0.0663] | +0.0621 | 0.908 | +0.0799 [+0.0727, +0.0872] | +0.0770 | 0.975 |
| quality_moderate | P_minus_C | +0.2204 [+0.2006, +0.2403] | +0.2082 | 1.000 | +0.0973 [+0.0892, +0.1055] | +0.0987 | 0.975 |
| quality_moderate | A_minus_D | +0.0919 [+0.0894, +0.0946] | +0.0894 | 1.000 | +0.0067 [+0.0029, +0.0104] | +0.0113 | 0.742 |
| quality_moderate | P_minus_D | +0.2533 [+0.2387, +0.2680] | +0.2332 | 1.000 | +0.0241 [+0.0181, +0.0300] | +0.0330 | 0.750 |
| quality_weak | D_minus_C | +0.0167 [+0.0117, +0.0217] | +0.0149 | 0.708 | +0.1229 [+0.1161, +0.1297] | +0.1236 | 1.000 |
| quality_weak | A_minus_C | +0.0986 [+0.0929, +0.1044] | +0.0940 | 1.000 | +0.1195 [+0.1100, +0.1290] | +0.1272 | 0.967 |
| quality_weak | P_minus_C | +0.2868 [+0.2734, +0.3001] | +0.2776 | 1.000 | +0.1638 [+0.1501, +0.1771] | +0.1843 | 0.975 |
| quality_weak | A_minus_D | +0.0819 [+0.0789, +0.0850] | +0.0814 | 1.000 | -0.0034 [-0.0084, +0.0016] | +0.0027 | 0.550 |
| quality_weak | P_minus_D | +0.2701 [+0.2588, +0.2814] | +0.2550 | 1.000 | +0.0409 [+0.0305, +0.0510] | +0.0575 | 0.800 |
| quality_veryweak | D_minus_C | +0.0365 [+0.0319, +0.0412] | +0.0352 | 0.933 | +0.1426 [+0.1354, +0.1499] | +0.1463 | 1.000 |
| quality_veryweak | A_minus_C | +0.1110 [+0.1050, +0.1173] | +0.1102 | 1.000 | +0.1319 [+0.1203, +0.1432] | +0.1494 | 0.942 |
| quality_veryweak | P_minus_C | +0.2535 [+0.2314, +0.2742] | +0.2751 | 0.942 | +0.1305 [+0.1008, +0.1583] | +0.1866 | 0.825 |
| quality_veryweak | A_minus_D | +0.0745 [+0.0708, +0.0783] | +0.0750 | 1.000 | -0.0108 [-0.0167, -0.0049] | -0.0068 | 0.442 |
| quality_veryweak | P_minus_D | +0.2170 [+0.1955, +0.2370] | +0.2399 | 0.933 | -0.0121 [-0.0384, +0.0119] | +0.0312 | 0.608 |
| spacing_200 | D_minus_C | -0.0832 [-0.0881, -0.0781] | -0.0833 | 0.000 | +0.0230 [+0.0160, +0.0300] | +0.0316 | 0.733 |
| spacing_200 | A_minus_C | -0.0227 [-0.0263, -0.0191] | -0.0158 | 0.050 | -0.0018 [-0.0101, +0.0062] | +0.0176 | 0.658 |
| spacing_200 | P_minus_C | +0.0482 [+0.0386, +0.0579] | +0.0263 | 0.908 | -0.0749 [-0.0883, -0.0615] | -0.0468 | 0.033 |
| spacing_200 | A_minus_D | +0.0605 [+0.0574, +0.0635] | +0.0619 | 1.000 | -0.0248 [-0.0292, -0.0207] | -0.0209 | 0.100 |
| spacing_200 | P_minus_D | +0.1313 [+0.1197, +0.1428] | +0.1251 | 1.000 | -0.0978 [-0.1087, -0.0872] | -0.0858 | 0.008 |
| domain_tumour_stroma | D_minus_C | -0.0858 [-0.1042, -0.0681] | -0.0238 | 0.017 | +0.0203 [+0.0005, +0.0397] | +0.0849 | 0.575 |
| domain_tumour_stroma | A_minus_C | +0.0136 [+0.0064, +0.0208] | +0.0045 | 0.808 | +0.0344 [+0.0296, +0.0391] | +0.0389 | 0.892 |
| domain_tumour_stroma | P_minus_C | +0.0940 [+0.0706, +0.1182] | +0.0198 | 0.917 | -0.0290 [-0.0418, -0.0169] | -0.0087 | 0.342 |
| domain_tumour_stroma | A_minus_D | +0.0994 [+0.0825, +0.1163] | +0.0321 | 1.000 | +0.0141 [-0.0021, +0.0304] | -0.0474 | 0.433 |
| domain_tumour_stroma | P_minus_D | +0.1799 [+0.1465, +0.2136] | +0.0346 | 1.000 | -0.0493 [-0.0781, -0.0204] | -0.1004 | 0.375 |
| domain_independent_voronoi | D_minus_C | -0.0557 [-0.0667, -0.0449] | -0.0229 | 0.117 | +0.0504 [+0.0404, +0.0601] | +0.0672 | 0.767 |
| domain_independent_voronoi | A_minus_C | -0.0444 [-0.0579, -0.0311] | -0.0069 | 0.283 | -0.0236 [-0.0358, -0.0118] | -0.0095 | 0.458 |
| domain_independent_voronoi | P_minus_C | -0.1315 [-0.1641, -0.0993] | -0.0025 | 0.350 | -0.2546 [-0.2859, -0.2228] | -0.2736 | 0.000 |
| domain_independent_voronoi | A_minus_D | +0.0113 [+0.0072, +0.0152] | +0.0092 | 0.758 | -0.0740 [-0.0793, -0.0695] | -0.0661 | 0.000 |
| domain_independent_voronoi | P_minus_D | -0.0758 [-0.0996, -0.0526] | +0.0044 | 0.550 | -0.3050 [-0.3300, -0.2796] | -0.3000 | 0.000 |
| expression_realism | D_minus_C | -0.1259 [-0.1317, -0.1199] | -0.1276 | 0.000 | -0.0197 [-0.0223, -0.0173] | -0.0172 | 0.050 |
| expression_realism | A_minus_C | -0.0352 [-0.0428, -0.0274] | -0.0437 | 0.208 | -0.0143 [-0.0167, -0.0120] | -0.0129 | 0.117 |
| expression_realism | P_minus_C | +0.1339 [+0.1113, +0.1569] | +0.0742 | 1.000 | +0.0108 [+0.0077, +0.0141] | +0.0095 | 0.875 |
| expression_realism | A_minus_D | +0.0907 [+0.0866, +0.0949] | +0.0858 | 1.000 | +0.0054 [+0.0032, +0.0075] | +0.0065 | 0.800 |
| expression_realism | P_minus_D | +0.2597 [+0.2398, +0.2798] | +0.2371 | 1.000 | +0.0305 [+0.0258, +0.0356] | +0.0298 | 0.900 |
| annotation_smooth | D_minus_C | -0.0395 [-0.0456, -0.0333] | -0.0386 | 0.125 | +0.0666 [+0.0603, +0.0730] | +0.0691 | 0.983 |
| annotation_smooth | A_minus_C | +0.0207 [+0.0142, +0.0271] | +0.0225 | 0.717 | +0.0416 [+0.0343, +0.0489] | +0.0373 | 0.842 |
| annotation_smooth | P_minus_C | +0.0909 [+0.0780, +0.1038] | +0.0747 | 0.950 | -0.0321 [-0.0459, -0.0188] | -0.0181 | 0.383 |
| annotation_smooth | A_minus_D | +0.0602 [+0.0567, +0.0639] | +0.0616 | 1.000 | -0.0251 [-0.0281, -0.0219] | -0.0236 | 0.050 |
| annotation_smooth | P_minus_D | +0.1304 [+0.1165, +0.1443] | +0.1266 | 0.967 | -0.0988 [-0.1116, -0.0862] | -0.0963 | 0.067 |
| annotation_majority_minregion | D_minus_C | -0.1028 [-0.1083, -0.0973] | -0.1083 | 0.000 | +0.0033 [+0.0021, +0.0045] | +0.0000 | 0.508 |
| annotation_majority_minregion | A_minus_C | -0.0175 [-0.0253, -0.0095] | -0.0289 | 0.250 | +0.0034 [+0.0021, +0.0047] | +0.0000 | 0.492 |
| annotation_majority_minregion | P_minus_C | +0.1281 [+0.1061, +0.1504] | +0.0679 | 1.000 | +0.0051 [+0.0037, +0.0065] | +0.0021 | 0.567 |
| annotation_majority_minregion | A_minus_D | +0.0853 [+0.0813, +0.0896] | +0.0823 | 1.000 | +0.0001 [-0.0002, +0.0003] | +0.0000 | 0.383 |
| annotation_majority_minregion | P_minus_D | +0.2309 [+0.2118, +0.2505] | +0.2041 | 1.000 | +0.0018 [+0.0008, +0.0027] | +0.0000 | 0.367 |
| combined_moderate_region | D_minus_C | -0.0421 [-0.0488, -0.0352] | -0.0377 | 0.133 | +0.0641 [+0.0568, +0.0714] | +0.0684 | 0.925 |
| combined_moderate_region | A_minus_C | +0.0873 [+0.0807, +0.0942] | +0.0887 | 1.000 | +0.1082 [+0.0987, +0.1177] | +0.1167 | 0.942 |
| combined_moderate_region | P_minus_C | +0.1794 [+0.1653, +0.1932] | +0.1720 | 1.000 | +0.0563 [+0.0365, +0.0756] | +0.0741 | 0.750 |
| combined_moderate_region | A_minus_D | +0.1294 [+0.1228, +0.1359] | +0.1295 | 0.992 | +0.0441 [+0.0363, +0.0520] | +0.0465 | 0.825 |
| combined_moderate_region | P_minus_D | +0.2214 [+0.2062, +0.2359] | +0.2137 | 1.000 | -0.0078 [-0.0282, +0.0120] | -0.0031 | 0.483 |
| combined_weak_independent | D_minus_C | +0.0388 [+0.0312, +0.0463] | +0.0365 | 0.833 | +0.1449 [+0.1376, +0.1521] | +0.1426 | 1.000 |
| combined_weak_independent | A_minus_C | +0.0588 [+0.0488, +0.0686] | +0.0590 | 0.825 | +0.0797 [+0.0693, +0.0898] | +0.0862 | 0.917 |
| combined_weak_independent | P_minus_C | -0.0140 [-0.0358, +0.0068] | +0.0190 | 0.550 | -0.1370 [-0.1648, -0.1105] | -0.1225 | 0.250 |
| combined_weak_independent | A_minus_D | +0.0200 [+0.0159, +0.0242] | +0.0200 | 0.775 | -0.0652 [-0.0710, -0.0597] | -0.0616 | 0.000 |
| combined_weak_independent | P_minus_D | -0.0528 [-0.0715, -0.0346] | -0.0390 | 0.425 | -0.2819 [-0.3084, -0.2565] | -0.2830 | 0.000 |

### D−C by tau and geometry (mean AUC difference)

| regime | tau25 | tau75 | tau150 | tau300 | compact | infiltrative | multifocal |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_oracle_100 | -0.120 | -0.106 | -0.070 | -0.128 | -0.102 | -0.102 | -0.114 |
| marker_input | -0.185 | -0.110 | -0.185 | -0.144 | -0.154 | -0.143 | -0.171 |
| quality_moderate | -0.013 | -0.078 | +0.004 | -0.044 | -0.031 | -0.033 | -0.035 |
| quality_weak | +0.028 | -0.001 | +0.025 | +0.016 | +0.019 | +0.018 | +0.013 |
| quality_veryweak | +0.037 | +0.040 | +0.026 | +0.043 | +0.037 | +0.043 | +0.030 |
| spacing_200 | -0.104 | -0.057 | -0.085 | -0.087 | -0.108 | -0.073 | -0.069 |
| domain_tumour_stroma | -0.055 | -0.099 | -0.096 | -0.094 | -0.037 | -0.178 | -0.042 |
| domain_independent_voronoi | -0.069 | -0.079 | -0.005 | -0.071 | -0.036 | -0.062 | -0.069 |
| expression_realism | -0.138 | -0.133 | -0.084 | -0.148 | -0.122 | -0.117 | -0.139 |
| annotation_smooth | -0.067 | -0.010 | -0.024 | -0.056 | -0.042 | -0.040 | -0.036 |
| annotation_majority_minregion | -0.117 | -0.101 | -0.066 | -0.127 | -0.102 | -0.094 | -0.112 |
| combined_moderate_region | -0.045 | -0.038 | -0.025 | -0.059 | -0.038 | -0.055 | -0.033 |
| combined_weak_independent | +0.041 | +0.021 | +0.070 | +0.023 | +0.055 | +0.033 | +0.029 |

- Pre-specified interpretation: no single mechanism both crossed D−C to ≥0 and moved P−D consistently downward. Quality weak/veryweak reverse D−C; annotation_smooth and spacing_200 attenuate both but D−C remains negative; independent domains reverse P−D but leave D−C negative; expression realism is not helpful.
- annotation_smooth is the strongest single attenuation: D−C −0.0395 (interaction +0.0666, 98.3% positive), P−D +0.1304 (interaction −0.0988, 6.7% positive). It is attenuation, not a reversal (D−C still negative). spacing_200: D−C −0.0832, P−D +0.1313, both toward zero, also attenuation.
- quality_weak/quality_veryweak flip D−C but P−D stays high; domain_independent_voronoi flips P−D but D−C stays negative. Only combined_weak_independent flips both in mean: D−C +0.0388 (95% CI .0312-.0463; 83.3% positive), P−D −0.0528 (-.0715--.0346; 42.5% positive), with consistent interactions (D−C interaction +.1449, 100% positive; P−D interaction −.2819, 0% positive). combined_moderate_region does not (D−C −.0421, P−D +.2214).

## 5. Secondary outcomes (q_aniso; mean over 120 datasets)

| regime | edge AUPRC D | edge AUPRC C | node mean_k6 D | node mean_k6 C | node max_k6 D | node max_k6 C |
|---|---:|---:|---:|---:|---:|---:|
| baseline_oracle_100 | 0.097 | 0.263 | 0.793 | 0.894 | 0.818 | 0.895 |
| marker_input | 0.092 | 0.255 | 0.800 | 0.932 | 0.826 | 0.928 |
| quality_moderate | 0.065 | 0.106 | 0.777 | 0.833 | 0.805 | 0.842 |
| quality_weak | 0.058 | 0.068 | 0.767 | 0.780 | 0.791 | 0.790 |
| quality_veryweak | 0.056 | 0.057 | 0.761 | 0.757 | 0.783 | 0.766 |
| spacing_200 | 0.309 | 0.542 | 0.924 | 0.970 | 0.875 | 0.930 |
| domain_tumour_stroma | 0.401 | 0.582 | 0.775 | 0.909 | 0.832 | 0.911 |
| domain_independent_voronoi | 0.303 | 0.497 | 0.871 | 0.943 | 0.860 | 0.932 |
| expression_realism | 0.077 | 0.214 | 0.762 | 0.875 | 0.794 | 0.878 |
| annotation_smooth | 0.120 | 0.183 | 0.816 | 0.885 | 0.838 | 0.887 |
| annotation_majority_minregion | 0.093 | 0.249 | 0.791 | 0.892 | 0.817 | 0.894 |
| combined_moderate_region | 0.181 | 0.217 | 0.741 | 0.828 | 0.798 | 0.831 |
| combined_weak_independent | 0.354 | 0.351 | 0.851 | 0.855 | 0.825 | 0.842 |

Edge AUPRC and node-adjacency AUC (mean_k6 and max_k6 only) are secondary; they are reported for all regimes in EXP009_regime_metrics.csv and summarized above. No secondary endpoint is used to select a candidate. q_iso secondary and q_init diagnostic are in the same metrics CSV.

## 6. Mechanism conclusion (using the pre-specified rules)

- **No single mechanism alone achieved a full ordering reversal.** Score-quality gradient crosses D−C but leaves P−D positive; domain-independent Voronoi flips P−D but not D−C; annotation_smooth and spacing_200 move both in the expected direction but are attenuation only; expression realism does not help.
- **Combined weak independent reverses the ordering on mean** and has consistent interaction directions across paired datasets (D−C interaction 100% positive; P−D interaction 0% positive). Per the pre-fixed rule, the transportability failure is **multifactorial**: no single factor suffices, but a realistic combination can reverse the simulation ordering.
- **No boundary-score candidate is selected or advanced from EXP009.** The result does not identify a winner; it identifies construct/label/resolution/score-quality dependencies that must be disentangled before using the simulation as a selection oracle.
- The quality gradient's weak end (AUC .805) is not as weak as HER2ST (.648), so the quality contrast is not a full HER2ST-like weak-score test; interpret score-quality findings within that limitation.

## 7. Deviations, limitations, blockers

- No parameter was changed after seeing results; the 13 regimes table as approved was executed. No D/A/P/C formula or MarginMRF hyperparameter changed. No HER2ST refit.
- Fixed loadings across all regimes is the declared baseline protocol change; it anchors approximately, not exactly (see anchor table). It allows a single predeclared marker panel and paired departures.
- Simulation n=1,560 synthetic datasets; HER2ST values from EXP007/008 are reference calibration only and not bootstrapped. No p values; percentile bootstrap CIs only for overall contrasts/interactions.
- No model or data downloads; no packages installed; no prior outputs overwritten; no commit.
- Unresolved blockers: none.

## 8. Artifacts and SHA256

SHA256 below are final file contents after the run; RUN_REPORT.md itself excluded. Manifest was appended after outputs and before this report; RUN_REPORT is not in manifest, following prior precedent.

| path | sha256 |
|---|---|
| configs/EXP009_config_v01.json | f6f969bffb975dfc0e63e695ef58ce00037e3e20420554108a59e3fc98d27235 |
| scripts/20_run_transportability_regimes.py | 82b039a594ebc65e10621cd883656e0c41e805b591db8edf81998d4de4f8ce86 |
| src/marginmrf/04_regime_transportability_simulator.py | 628024338abe40e0c4acec2612d8afffc851a3dfbd5ea1a0cc8eacc0f58ee6df |
| tests/81_test_simulation_transportability.py | 009322b79fb7a1a06df8b182ce006d29efce42afee2a39cc4bbf4c8440063a31 |
| results/metrics/EXP009_regime_metrics.csv | 8ec669bae23988aba659e9542683e8569691752d3ca1404f86c492168c2d8eb8 |
| results/metrics/EXP009_primary_contrasts.csv | da49c40a077b8e20849efe9f1eaefdd89763a2435052cff5b8ac34c33e48cace |
| results/metrics/EXP009_calibration_diagnostics.csv | 8a90b8064a3c1a6c3d54d37c0687594debb757a3fd9602c638ce76636171be1c |
| results/metrics/EXP009_regime_summary_v01.csv | a7e90935291b1283c4a2a4e1101716f4d0590e151c9c9abeaff9368e16be4332 |
| results/figures/main/FigEXP009_simulation_transportability_v01.pdf | badc8a1f61bd5b37313d9e3f985b760e0cfeeebfb851499b52ea8bb93e1adba8 |
| results/figures/main/FigEXP009_simulation_transportability_v01.png | 7cd8617e1bcf4f0d787ecc30f5780e1a1061fce20a182eda7b19f7ecb7f6b234 |
| results/figures/source_data/FigEXP009_simulation_transportability_v01_source_data.csv | 236e05f1a5c7886f12d3b117079848843693105628276016df8b9a47e9ff8639 |
| experiments/EXP009_simulation_transportability/EXP009_run_stdout_v01.txt | 9db5e7eaf0f5933860a7ca85a4e4c55d364f6cc9f06a30306f1ef009056c24d9 |
| experiments/EXP009_simulation_transportability/EXP009_run_stderr_v01.txt | 1d8ded20f8f522af48500435714bca10d978b5ddc75dcb0dd51994334f4f94d2 |
| experiments/EXP009_simulation_transportability/EXP009_pytest_stdout_v01.txt | ff68032c548b1e83c3f85083ac21f6157c45a00407ab4517271357b7d29a98f5 |
| experiments/EXP009_simulation_transportability/EXP009_pytest_stderr_v01.txt | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 |
| results/OUTPUT_MANIFEST.csv | 97dba3e598360e76b9e667af6b19571e32fcb74812ec3e333e55a08acd976cd2 |

## 9. Acceptance / compliance checklist

- [x] Exact approved regime table executed (13 regimes, 120 datasets each; 3,120 fits).
- [x] Legacy simulator invariant (baseline bit-identical to fixed-loading simulate_margin); simulator module separate.
- [x] D/A/P/C definitions and MarginMRF settings frozen; no threshold/weight/exponent added.
- [x] q_aniso primary; q_iso secondary; q_init diagnostic; no HER2ST refit.
- [x] Primary contrasts D−C, A−C, P−C, A−D, P−D; interactions vs baseline; tau/geometry strata; bootstrap seed 0.
- [x] Secondary edge AUPRC and node adjacency AUC with mean_k6/max_k6 only.
- [x] Calibration per dataset for every regime; achieved quality and HER2ST-reference limitation explicit.
- [x] No boundary-score winner selected; no claim from HER2ST n=8; no post-hoc tuning.
- [x] Tests green, manifest hashes verify, prior rows byte-identical.
