# Stata vs R vs Python: stage-by-stage comparison of the `sae` ports

Data: `Stata/do/sae/survey.dta` (4,000 households, 400 areas) and `census.dta` (20,000 households). Commands: do-files 2–5, reproduced option for option in `Python/stata_tests` and `R/stata_tests`. Stata reference: the texdoc logs in `run_results/stata/do` plus the full outputs, full-precision transform parameters and the 2f ydump written by `stata/export_validation_fixtures.do`.

## Summary

| Stage | Comparison | Result | Verdict |
|---|---|---|---|
| 1. First-stage models (untransformed y) | Stata log vs R, Python | 241/241 values (Python), 241/241 (R) equal to every digit Stata prints | **Identical** |
| 1b. Transformed y (lnskew, lnskew_w, bcox) | same, with Stata's full-precision λ / k | 70/71 values equal to every printed digit (one REML sd off by 1.4e-7, REML tolerance) | **Identical** once λ/k pinned |
| 2. Simulation logic | R vs Python on one shared stream of random numbers | max relative difference 8e-12 (ELL, H3); 1e-06 (REML, optimiser tolerance) | **Identical** |
| 3. Indicator / aggregation code | ports' indicator code run on Stata's own 2f ydump vs Stata's output | FGT0 and its s.e.: max diff 6e-16; Mean / StdErr 3e-08 (ydump exported as float) | **Identical** |
| 4. Simulation outputs, all areas | Stata full output, your R and Python runs vs Monte Carlo spread of 25–40 seeded runs | 132 calibrated tests, 2 at p ≤ 0.05 (≈13 expected by chance); Stata: 1 of 44 | **Same distribution**, no bias |

Bottom line: R and Python reproduce Stata **exactly** at every deterministic stage. Simulated estimates differ only by Monte Carlo noise, because Stata, numpy and R use different random-number generators. The differences have the same size as those between two Stata runs of the same command.

## Stage 1 — First-stage model fit

Every coefficient, standard error and `e()` scalar Stata prints (OLS, alpha model, GLS, σ²η, ratio, σ²ε, sampling variance of σ²η, R², adj. R², RMSE, F; REML coefficients and sd's) compared with the port. A value **matches** when |port − Stata| ≤ half a unit in the last digit Stata displays. `worst` is the largest difference in those units (≤ 1 means equal to every displayed digit).

| step | model | values | match_Python | match_R | worst_Python | worst_R |
|---|---|---|---|---|---|---|
| 2a | ELL | 20 | 20 | 20 | 0.96 | 0.96 |
| 2b | ELL + zvar(x1) alfatest | 28 | 28 | 28 | 0.96 | 0.96 |
| 2c | ELL + yhat(x1) | 28 | 28 | 28 | 0.96 | 0.96 |
| 2d | ELL + yhat2(x1) | 28 | 28 | 28 | 0.96 | 0.96 |
| 2e | ELL (first stage of sim ell) | 20 | 20 | 20 | 0.96 | 0.96 |
| 3a | H3 | 19 | 19 | 19 | 0.96 | 0.96 |
| 3b | H3 + zvar(x1) alfatest | 27 | 27 | 27 | 0.96 | 0.96 |
| 3c | H3 + yhat(x1) | 27 | 27 | 27 | 0.98 | 0.99 |
| 3d | H3 + yhat2(x1) | 27 | 27 | 27 | 0.96 | 0.96 |
| 3g | H3 lnskew_w zvar(x2) [aw] | 27 | 9 | 9 | 3659.88 | 3659.88 |
| 3h | H3 bcox zvar(x2) [aw] | 27 | 0 | 0 | 2108248.38 | 2108248.38 |
| 4a | REML one-fold | 8 | 8 | 8 | 0.85 | 0.85 |
| 4c | REML lnskew | 8 | 3 | 3 | 20.69 | 20.72 |
| 5a | REML two-fold | 9 | 9 | 9 | 0.93 | 0.93 |
| 5c | REML two-fold lnskew | 9 | 2 | 2 | 21.62 | 21.67 |

Steps 3g, 3h, 4c, 5c use a transformed dependent variable, and differ **only** through the transformation parameter (Stage 1b).

Example: GLS, `sae model ell Y x1 x2, area(HID)` (2a)

| item | Stata | Python | R |
|---|---|---|---|
| gls _cons coef | 2.989547 | 2.98954723 | 2.98954723 |
| gls _cons se | 0.0107443 | 0.0107443363 | 0.0107443363 |
| gls x1 coef | 0.0378435 | 0.0378435011 | 0.0378435011 |
| gls x1 se | 0.0089481 | 0.00894805746 | 0.00894805746 |
| gls x2 coef | -0.0362157 | -0.0362157253 | -0.0362157253 |
| gls x2 se | 0.0106211 | 0.0106210798 | 0.0106210798 |

## Stage 1b — Transformation parameters (bcskew0, lnskew0, lnskew0w)

| parameter | stata | wbsae_exact_root | diff |
|---|---|---|---|
| bcskew0_lambda | -0.0363522715746 | -0.0369605355017 | -0.000608263927035 |
| lnskew0_k | 0.687687635486 | 0.687764421287 | 7.6785800843e-05 |
| lnskew0w_k | 0.687687635486 | 0.687764421287 | 7.67858007631e-05 |

Stata's `bcskew0` / `lnskew0` stop iterating once |skewness| < 0.001. At Stata's λ the skewness of the transformed E_Y is 0.000564, which is what Stata prints. The ports solve for zero skewness to machine precision. Re-running the ports with Stata's full-precision values:

| step | model | values | match | worst |
|---|---|---|---|---|
| 3g | H3 lnskew_w zvar(x2) [aw] | 27 | 27 | 0.97 |
| 3h | H3 bcox zvar(x2) [aw] | 27 | 27 | 0.95 |
| 4c | REML lnskew | 8 | 8 | 0.99 |
| 5c | REML two-fold lnskew | 9 | 8 | 2.71 |

The single 5c miss is the area sd: 0.15338306 vs Stata 0.1533832 (difference 1.4e-7). That is REML convergence tolerance, not the transform. **Conclusion:** the transformed-model differences come entirely from λ/k precision. To replicate Stata digit for digit, the ports need an option to take λ/k as input.

## Stage 2 — Simulation logic with identical random numbers (R vs Python)

Every `sae sim` of the do-files runs in both languages, with numpy's generator and R's `rnorm`/`rgamma` replaced by readers of one shared stream (`03_common_draws.*`). The runs use mcrep=20, bsrep=5 and rep=50 to keep the stream small. Max relative difference over all areas:

| step | Mean | StdErr | avg_fgt0_16_57419 | avg_fgt0_24_65453 | avg_fgt0_pvar | mse_Mean | mse_avg_fgt0_16_57419 | mse_avg_fgt0_24_65453 | mse_avg_fgt0_pvar | se_fgt0_pvar |
|---|---|---|---|---|---|---|---|---|---|---|
| 2e | 5.5e-15 | 5.0e-15 |  |  | 8.8e-16 |  |  |  |  | 3.8e-15 |
| 3f | 6.9e-14 |  |  |  | 6.3e-15 | 5.0e-12 |  |  | 4.4e-13 |  |
| 3g | 8.9e-14 |  |  |  | 5.9e-15 | 7.5e-12 |  |  | 2.1e-13 |  |
| 3h | 5.8e-14 |  |  |  | 5.9e-15 | 4.3e-12 |  |  | 8.5e-13 |  |
| 4b | 8.0e-09 |  | 8.6e-15 | 3.3e-15 |  | 2.4e-07 | 1.1e-13 | 9.6e-14 |  |  |
| 4c | 8.6e-09 |  | 6.3e-15 | 4.9e-16 |  | 6.9e-07 | 4.4e-13 | 9.8e-14 |  |  |
| 5b | 1.9e-08 |  |  |  | 7.6e-15 | 4.2e-07 |  |  | 3.1e-13 |  |
| 5c | 5.2e-08 |  | 7.5e-15 | 4.9e-16 |  | 1.2e-06 | 3.1e-13 | 2.9e-13 |  |  |

ELL and H3 agree to rounding error, MSEs included. REML runs agree to ~1e-7 to 1e-6 because the REML optimisers stop at slightly different points; the FGT indicators are still identical. So R and Python execute the same algorithm, draw for draw. 2f (non-normal, resampled errors) uses index draws and is covered by Stages 3 and 4.

Against Stata, the same algorithm was checked by reading the Mata/ado code side by side (`_s2cs_base0`, `_s2sc_sim_cols2`, `_s2sc_sim_molina`, `_ebcensus4`, `_s2sc_sim_ebp`, `_s2sc_sim_ebp2`, `ebp_match_double`, bootstrap loops in `sae_mc_bs.ado` / `sae_ebp*.ado`). See README, code review.

## Stage 3 — Indicator and aggregation stage on Stata's own simulated welfare

The ports' indicator code (`compute_block` + `SimAccumulator`) was run on the 100 welfare vectors Stata saved in the 2f ydump (20,000 households, aggids 0 and 5) and compared with Stata's 2f output for all 401 rows. This isolates aggregation, FGT and standard errors from the random draws.

| stat | areas | max_abs_diff |
|---|---|---|
| nHHLDs | 401 | 0.00e+00 |
| nIndividuals | 401 | 0.00e+00 |
| Mean | 401 | 3.05e-08 |
| avg_fgt0_16_57419 | 401 | 2.22e-16 |
| avg_fgt0_24_65453 | 401 | 5.55e-16 |
| StdErr | 401 | 2.61e-08 |
| se_fgt0_16_57419 | 401 | 1.39e-16 |
| se_fgt0_24_65453 | 401 | 1.11e-16 |

FGT0 and its standard error agree to machine precision. Mean/StdErr differ at 3e-8 only because `sae data export` stores `_YHAT*` as float (7 digits).

## Stage 4 — Simulation outputs on all areas

### 4a. Side by side

Average over areas of each statistic, and the root-mean-square difference between each pair compared with `expected_rms`, the RMS difference between two correct runs (√2 × Monte Carlo sd from 25–40 seeded Python runs). `corr` is the correlation across areas.

| sim | stat | areas | mean_Stata | mean_Python | mean_R | expected_rms | rms_Stata_Python | rms_Stata_R | rms_Python_R | corr_Stata_Python | corr_Stata_R | corr_Python_R |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2e_sim_ell_normal | Mean | 400 | 21.13 | 21.15 | 21.13 | 0.4941 | 0.5014 | 0.4799 | 0.4895 | 0.1102 | 0.1619 | 0.1683 |
| 2e_sim_ell_normal | avg_fgt0_pvar | 400 | 0.2546 | 0.2535 | 0.2546 | 0.02626 | 0.02599 | 0.02431 | 0.02551 | 0.1533 | 0.2298 | 0.174 |
| 2e_sim_ell_normal | StdErr | 400 | 3.495 | 3.475 | 3.469 | 0.393 | 0.4152 | 0.3996 | 0.4113 | -0.01475 | 0.008758 | -0.0487 |
| 2e_sim_ell_normal | se_fgt0_pvar | 400 | 0.1863 | 0.1852 | 0.1856 | 0.01977 | 0.01975 | 0.01798 | 0.01964 | 0.08475 | 0.1789 | 0.008016 |
| 2f_sim_ell_nonnormal | Mean | 401 | 21.13 | 21.11 | 21.12 | 0.551 | 0.5569 | 0.5816 | 0.5621 | 0.1625 | 0.05118 | 0.1226 |
| 2f_sim_ell_nonnormal | avg_fgt0_16_57419 | 401 | 0.2524 | 0.254 | 0.2536 | 0.0293 | 0.02834 | 0.02885 | 0.02909 | 0.2075 | 0.1234 | 0.1349 |
| 2f_sim_ell_nonnormal | avg_fgt0_24_65453 | 401 | 0.747 | 0.7476 | 0.7476 | 0.02889 | 0.02946 | 0.0304 | 0.02986 | 0.1449 | 0.05363 | 0.1054 |
| 2f_sim_ell_nonnormal | StdErr | 401 | 3.824 | 3.848 | 3.85 | 0.4875 | 0.5103 | 0.5068 | 0.5049 | 0.1714 | 0.2245 | 0.1717 |
| 2f_sim_ell_nonnormal | se_fgt0_16_57419 | 401 | 0.2041 | 0.206 | 0.2053 | 0.02382 | 0.02291 | 0.02281 | 0.02306 | 0.2978 | 0.3182 | 0.2653 |
| 2f_sim_ell_nonnormal | se_fgt0_24_65453 | 401 | 0.2016 | 0.2022 | 0.2023 | 0.02323 | 0.02423 | 0.02449 | 0.02402 | 0.2442 | 0.2327 | 0.2245 |
| 3f_sim_h3_lny | Mean | 400 | 21.11 | 21.12 | 21.12 | 0.2426 | 0.2466 | 0.2399 | 0.2537 | 0.9967 | 0.9969 | 0.9965 |
| 3f_sim_h3_lny | avg_fgt0_pvar | 400 | 0.2541 | 0.2541 | 0.254 | 0.01384 | 0.01389 | 0.01432 | 0.01436 | 0.9961 | 0.9959 | 0.9959 |
| 3f_sim_h3_lny | mse_Mean | 400 | 2.946 | 2.976 | 2.926 | 0.6438 | 0.668 | 0.6425 | 0.6356 | -0.08935 | -0.05294 | -0.0235 |
| 3f_sim_h3_lny | mse_avg_fgt0_pvar | 400 | 0.009777 | 0.009889 | 0.00992 | 0.002293 | 0.002313 | 0.002278 | 0.002431 | 0.05827 | 0.01512 | -0.03925 |
| 3g_sim_h3_lnskew_w | Mean | 400 | 21.14 | 21.15 | 21.16 | 0.2451 | 0.249 | 0.2423 | 0.2564 | 0.9967 | 0.9969 | 0.9965 |
| 3g_sim_h3_lnskew_w | avg_fgt0_pvar | 400 | 0.2583 | 0.2582 | 0.2582 | 0.01382 | 0.01383 | 0.01432 | 0.01439 | 0.9961 | 0.9959 | 0.9958 |
| 3g_sim_h3_lnskew_w | mse_Mean | 400 | 3.011 | 3.04 | 2.987 | 0.662 | 0.6841 | 0.659 | 0.6539 | -0.08842 | -0.04848 | -0.02305 |
| 3g_sim_h3_lnskew_w | mse_avg_fgt0_pvar | 400 | 0.009741 | 0.009846 | 0.009854 | 0.002262 | 0.002286 | 0.002231 | 0.002377 | 0.03985 | 0.01614 | -0.03358 |
| 3h_sim_h3_bcox | Mean | 400 | 21.14 | 21.15 | 21.16 | 0.2452 | 0.2491 | 0.2426 | 0.2566 | 0.9967 | 0.9969 | 0.9965 |
| 3h_sim_h3_bcox | avg_fgt0_pvar | 400 | 0.258 | 0.258 | 0.2581 | 0.01381 | 0.01385 | 0.0143 | 0.01439 | 0.9961 | 0.9959 | 0.9958 |
| 3h_sim_h3_bcox | mse_Mean | 400 | 3.012 | 3.044 | 2.991 | 0.6637 | 0.6854 | 0.6604 | 0.6553 | -0.08787 | -0.04845 | -0.02271 |
| 3h_sim_h3_bcox | mse_avg_fgt0_pvar | 400 | 0.009728 | 0.009834 | 0.009842 | 0.00226 | 0.002281 | 0.002228 | 0.002376 | 0.04166 | 0.01707 | -0.03213 |
| 4b_sim_reml_appendsvy | Mean | 400 | 21.12 | 21.13 | 21.13 | 0.2022 | 0.1988 | 0.2051 | 0.1991 | 0.998 | 0.9979 | 0.998 |
| 4b_sim_reml_appendsvy | avg_fgt0_16_57419 | 400 | 0.2523 | 0.2517 | 0.2516 | 0.01151 | 0.01153 | 0.01197 | 0.01176 | 0.9975 | 0.9973 | 0.9974 |
| 4b_sim_reml_appendsvy | avg_fgt0_24_65453 | 400 | 0.7492 | 0.7484 | 0.7486 | 0.01168 | 0.01129 | 0.01197 | 0.01151 | 0.9976 | 0.9973 | 0.9975 |
| 4b_sim_reml_appendsvy | mse_Mean | 400 | 2.046 | 2.058 | 2.043 | 0.4474 | 0.4273 | 0.4507 | 0.4562 | 0.1021 | 0.006491 | -0.05064 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_16_57419 | 400 | 0.006899 | 0.006942 | 0.006857 | 0.001588 | 0.001539 | 0.001579 | 0.001591 | 0.1143 | 0.05925 | 0.01854 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_24_65453 | 400 | 0.006825 | 0.006875 | 0.006775 | 0.001593 | 0.001459 | 0.001607 | 0.001574 | 0.1106 | -0.00169 | 0.0004575 |
| 4c_sim_reml_lnskew | Mean | 400 | 21.12 | 21.13 | 21.14 | 0.2437 | 0.2396 | 0.2471 | 0.2398 | 0.9969 | 0.9967 | 0.9969 |
| 4c_sim_reml_lnskew | avg_fgt0_16_57419 | 400 | 0.2539 | 0.2533 | 0.2531 | 0.01385 | 0.01378 | 0.01437 | 0.01412 | 0.9962 | 0.9958 | 0.9959 |
| 4c_sim_reml_lnskew | avg_fgt0_24_65453 | 400 | 0.7497 | 0.7486 | 0.7489 | 0.01401 | 0.01354 | 0.01437 | 0.01389 | 0.9962 | 0.9957 | 0.996 |
| 4c_sim_reml_lnskew | mse_Mean | 400 | 2.972 | 2.989 | 2.968 | 0.6539 | 0.6242 | 0.6582 | 0.6658 | 0.1014 | 0.00783 | -0.04942 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_16_57419 | 400 | 0.009973 | 0.01003 | 0.009908 | 0.002295 | 0.002224 | 0.002289 | 0.002311 | 0.1188 | 0.05945 | 0.01545 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_24_65453 | 400 | 0.009814 | 0.009876 | 0.009732 | 0.002292 | 0.002104 | 0.002313 | 0.002255 | 0.1055 | -0.001468 | 0.004826 |
| 5b_sim_reml2_lny | Mean | 440 | 21.13 | 21.13 | 21.12 | 0.1071 | 0.1059 | 0.1053 | 0.1046 | 0.9995 | 0.9995 | 0.9995 |
| 5b_sim_reml2_lny | avg_fgt0_pvar | 440 | 0.2535 | 0.2534 | 0.2539 | 0.007681 | 0.007588 | 0.007074 | 0.007615 | 0.9989 | 0.9991 | 0.9989 |
| 5b_sim_reml2_lny | mse_Mean | 440 | 1.784 | 1.8 | 1.775 | 0.4062 | 0.3852 | 0.3963 | 0.4118 | 0.7423 | 0.7247 | 0.7121 |
| 5b_sim_reml2_lny | mse_avg_fgt0_pvar | 440 | 0.006462 | 0.006374 | 0.00645 | 0.001576 | 0.001565 | 0.001604 | 0.001622 | 0.7011 | 0.6869 | 0.6743 |
| 5c_sim_reml2_lnskew | Mean | 440 | 21.13 | 21.13 | 21.13 | 0.1077 | 0.1066 | 0.106 | 0.1052 | 0.9995 | 0.9995 | 0.9995 |
| 5c_sim_reml2_lnskew | avg_fgt0_16_57419 | 440 | 0.2537 | 0.2537 | 0.2541 | 0.007678 | 0.007562 | 0.007072 | 0.007589 | 0.9989 | 0.9991 | 0.9989 |
| 5c_sim_reml2_lnskew | avg_fgt0_24_65453 | 440 | 0.7495 | 0.7497 | 0.7498 | 0.007621 | 0.007734 | 0.007439 | 0.007257 | 0.9989 | 0.999 | 0.999 |
| 5c_sim_reml2_lnskew | mse_Mean | 440 | 1.802 | 1.818 | 1.792 | 0.4128 | 0.3921 | 0.403 | 0.4188 | 0.7396 | 0.7221 | 0.7095 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_16_57419 | 440 | 0.00647 | 0.006385 | 0.006462 | 0.001576 | 0.001565 | 0.001605 | 0.001624 | 0.7016 | 0.6877 | 0.6745 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_24_65453 | 440 | 0.006365 | 0.00647 | 0.006396 | 0.001577 | 0.00149 | 0.001538 | 0.001553 | 0.7215 | 0.6986 | 0.7022 |

Every RMS difference between packages (Stata–Python, Stata–R, Python–R) is the size expected from Monte Carlo noise alone. Averages over areas agree to about 0.1% for the Mean and 0.001 for FGT0. For EB/CensusEB, area point estimates correlate 0.996–0.9995 across packages. For ELL, which does not condition on the survey, area differences are pure noise. Area MSEs from 100 bootstraps are noisy in every package (run-to-run sd ≈ 15%).

### 4b. Calibrated consistency test

z = (external − mean of K Python runs) / (sd·√(1+1/K)) per area. `mean_z` should be ≈ 0 (no shift) and `mean_z2` ≈ 1 (no extra noise). p-values come from leave-one-out on the Python runs, with a minimum of 1/(K+1).

**Stata (all areas)**

| sim | stat | n_areas | K | mean_z | mean_z2 | p_bias | p_spread | rel_diff_of_means |
|---|---|---|---|---|---|---|---|---|
| 2e_sim_ell_normal | Mean | 400 | 40 | 0.008 | 0.916 | 0.878 | 0.951 | 0.000 |
| 2e_sim_ell_normal | avg_fgt0_pvar | 400 | 40 | 0.006 | 0.906 | 0.951 | 0.951 | 0.001 |
| 2e_sim_ell_normal | StdErr | 400 | 40 | 0.065 | 1.158 | 0.293 | 0.049 | 0.005 |
| 2e_sim_ell_normal | se_fgt0_pvar | 400 | 40 | 0.046 | 1.100 | 0.659 | 0.341 | 0.004 |
| 2f_sim_ell_nonnormal | Mean | 401 | 40 | 0.011 | 1.094 | 0.927 | 0.268 | 0.000 |
| 2f_sim_ell_nonnormal | avg_fgt0_16_57419 | 401 | 40 | -0.042 | 1.014 | 0.463 | 0.732 | -0.004 |
| 2f_sim_ell_nonnormal | avg_fgt0_24_65453 | 401 | 40 | -0.006 | 1.095 | 0.927 | 0.341 | -0.000 |
| 2f_sim_ell_nonnormal | StdErr | 401 | 40 | -0.089 | 1.161 | 0.073 | 0.073 | -0.008 |
| 2f_sim_ell_nonnormal | se_fgt0_16_57419 | 401 | 40 | -0.028 | 1.033 | 0.659 | 0.561 | -0.003 |
| 2f_sim_ell_nonnormal | se_fgt0_24_65453 | 401 | 40 | -0.072 | 1.172 | 0.220 | 0.122 | -0.005 |
| 3f_sim_h3_lny | Mean | 400 | 25 | -0.080 | 1.115 | 0.192 | 0.346 | -0.001 |
| 3f_sim_h3_lny | avg_fgt0_pvar | 400 | 25 | 0.028 | 1.208 | 0.692 | 0.115 | 0.001 |
| 3f_sim_h3_lny | mse_Mean | 400 | 25 | 0.015 | 1.091 | 0.808 | 0.615 | 0.000 |
| 3f_sim_h3_lny | mse_avg_fgt0_pvar | 400 | 25 | -0.040 | 1.087 | 0.615 | 0.577 | -0.008 |
| 3g_sim_h3_lnskew_w | Mean | 400 | 25 | -0.080 | 1.113 | 0.192 | 0.346 | -0.001 |
| 3g_sim_h3_lnskew_w | avg_fgt0_pvar | 400 | 25 | 0.024 | 1.197 | 0.769 | 0.154 | 0.001 |
| 3g_sim_h3_lnskew_w | mse_Mean | 400 | 25 | 0.018 | 1.084 | 0.769 | 0.654 | 0.001 |
| 3g_sim_h3_lnskew_w | mse_avg_fgt0_pvar | 400 | 25 | -0.033 | 1.069 | 0.654 | 0.731 | -0.007 |
| 3h_sim_h3_bcox | Mean | 400 | 25 | -0.086 | 1.114 | 0.154 | 0.346 | -0.001 |
| 3h_sim_h3_bcox | avg_fgt0_pvar | 400 | 25 | 0.006 | 1.198 | 0.923 | 0.115 | 0.001 |
| 3h_sim_h3_bcox | mse_Mean | 400 | 25 | 0.014 | 1.083 | 0.808 | 0.654 | 0.000 |
| 3h_sim_h3_bcox | mse_avg_fgt0_pvar | 400 | 25 | -0.033 | 1.064 | 0.692 | 0.731 | -0.007 |
| 4b_sim_reml_appendsvy | Mean | 400 | 25 | -0.025 | 1.117 | 0.654 | 0.346 | -0.000 |
| 4b_sim_reml_appendsvy | avg_fgt0_16_57419 | 400 | 25 | -0.016 | 1.121 | 0.731 | 0.385 | -0.000 |
| 4b_sim_reml_appendsvy | avg_fgt0_24_65453 | 400 | 25 | 0.064 | 1.136 | 0.346 | 0.269 | 0.001 |
| 4b_sim_reml_appendsvy | mse_Mean | 400 | 25 | 0.004 | 1.090 | 0.885 | 0.615 | -0.000 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_16_57419 | 400 | 25 | 0.074 | 1.218 | 0.269 | 0.115 | 0.010 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_24_65453 | 400 | 25 | 0.003 | 1.004 | 0.885 | 0.885 | 0.000 |
| 4c_sim_reml_lnskew | Mean | 400 | 25 | -0.025 | 1.117 | 0.654 | 0.346 | -0.000 |
| 4c_sim_reml_lnskew | avg_fgt0_16_57419 | 400 | 25 | -0.018 | 1.115 | 0.731 | 0.462 | -0.001 |
| 4c_sim_reml_lnskew | avg_fgt0_24_65453 | 400 | 25 | 0.063 | 1.135 | 0.346 | 0.231 | 0.001 |
| 4c_sim_reml_lnskew | mse_Mean | 400 | 25 | 0.003 | 1.087 | 0.923 | 0.615 | -0.000 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_16_57419 | 400 | 25 | 0.075 | 1.222 | 0.269 | 0.115 | 0.010 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_24_65453 | 400 | 25 | 0.006 | 1.012 | 0.808 | 0.885 | 0.001 |
| 5b_sim_reml2_lny | Mean | 440 | 25 | 0.027 | 1.067 | 0.692 | 0.731 | 0.000 |
| 5b_sim_reml2_lny | avg_fgt0_pvar | 440 | 25 | -0.024 | 0.919 | 0.731 | 0.962 | -0.000 |
| 5b_sim_reml2_lny | mse_Mean | 440 | 25 | 0.009 | 0.913 | 0.846 | 1.000 | 0.003 |
| 5b_sim_reml2_lny | mse_avg_fgt0_pvar | 440 | 25 | 0.025 | 1.102 | 0.769 | 0.462 | 0.004 |
| 5c_sim_reml2_lnskew | Mean | 440 | 25 | 0.026 | 1.067 | 0.692 | 0.731 | 0.000 |
| 5c_sim_reml2_lnskew | avg_fgt0_16_57419 | 440 | 25 | -0.019 | 0.914 | 0.769 | 0.962 | 0.000 |
| 5c_sim_reml2_lnskew | avg_fgt0_24_65453 | 440 | 25 | -0.037 | 1.090 | 0.385 | 0.615 | -0.000 |
| 5c_sim_reml2_lnskew | mse_Mean | 440 | 25 | 0.009 | 0.915 | 0.808 | 1.000 | 0.003 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_16_57419 | 440 | 25 | 0.023 | 1.099 | 0.769 | 0.462 | 0.003 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_24_65453 | 440 | 25 | -0.006 | 0.934 | 0.923 | 0.923 | -0.003 |

**r (your run)**

| sim | stat | n_areas | K | mean_z | mean_z2 | p_bias | p_spread | rel_diff_of_means |
|---|---|---|---|---|---|---|---|---|
| 2e_sim_ell_normal | Mean | 400 | 40 | -0.011 | 1.023 | 0.805 | 0.683 | -0.000 |
| 2e_sim_ell_normal | avg_fgt0_pvar | 400 | 40 | 0.011 | 0.964 | 0.902 | 0.927 | 0.001 |
| 2e_sim_ell_normal | StdErr | 400 | 40 | -0.018 | 1.033 | 0.829 | 0.732 | -0.003 |
| 2e_sim_ell_normal | se_fgt0_pvar | 400 | 40 | 0.019 | 0.910 | 0.805 | 0.951 | 0.000 |
| 2f_sim_ell_nonnormal | Mean | 401 | 40 | -0.018 | 1.070 | 0.732 | 0.463 | -0.000 |
| 2f_sim_ell_nonnormal | avg_fgt0_16_57419 | 401 | 40 | 0.019 | 1.024 | 0.732 | 0.659 | 0.001 |
| 2f_sim_ell_nonnormal | avg_fgt0_24_65453 | 401 | 40 | 0.009 | 1.071 | 0.902 | 0.415 | 0.000 |
| 2f_sim_ell_nonnormal | StdErr | 401 | 40 | -0.001 | 1.184 | 1.000 | 0.073 | -0.001 |
| 2f_sim_ell_nonnormal | se_fgt0_16_57419 | 401 | 40 | 0.042 | 1.062 | 0.488 | 0.439 | 0.003 |
| 2f_sim_ell_nonnormal | se_fgt0_24_65453 | 401 | 40 | -0.009 | 1.116 | 0.829 | 0.220 | -0.001 |
| 3f_sim_h3_lny | Mean | 400 | 25 | 0.002 | 1.043 | 1.000 | 0.846 | 0.000 |
| 3f_sim_h3_lny | avg_fgt0_pvar | 400 | 25 | 0.009 | 1.101 | 0.923 | 0.577 | 0.001 |
| 3f_sim_h3_lny | mse_Mean | 400 | 25 | -0.050 | 0.924 | 0.308 | 1.000 | -0.006 |
| 3f_sim_h3_lny | mse_avg_fgt0_pvar | 400 | 25 | 0.049 | 1.088 | 0.538 | 0.577 | 0.006 |
| 3g_sim_h3_lnskew_w | Mean | 400 | 25 | 0.002 | 1.046 | 1.000 | 0.846 | 0.000 |
| 3g_sim_h3_lnskew_w | avg_fgt0_pvar | 400 | 25 | 0.018 | 1.117 | 0.808 | 0.462 | 0.001 |
| 3g_sim_h3_lnskew_w | mse_Mean | 400 | 25 | -0.053 | 0.927 | 0.308 | 0.962 | -0.007 |
| 3g_sim_h3_lnskew_w | mse_avg_fgt0_pvar | 400 | 25 | 0.036 | 1.076 | 0.654 | 0.692 | 0.005 |
| 3h_sim_h3_bcox | Mean | 400 | 25 | 0.002 | 1.046 | 1.000 | 0.846 | 0.000 |
| 3h_sim_h3_bcox | avg_fgt0_pvar | 400 | 25 | 0.018 | 1.110 | 0.769 | 0.462 | 0.001 |
| 3h_sim_h3_bcox | mse_Mean | 400 | 25 | -0.054 | 0.927 | 0.269 | 0.962 | -0.007 |
| 3h_sim_h3_bcox | mse_avg_fgt0_pvar | 400 | 25 | 0.037 | 1.077 | 0.654 | 0.654 | 0.005 |
| 4b_sim_reml_appendsvy | Mean | 400 | 25 | 0.078 | 1.019 | 0.192 | 0.885 | 0.000 |
| 4b_sim_reml_appendsvy | avg_fgt0_16_57419 | 400 | 25 | -0.076 | 1.119 | 0.308 | 0.423 | -0.003 |
| 4b_sim_reml_appendsvy | avg_fgt0_24_65453 | 400 | 25 | -0.043 | 0.992 | 0.423 | 0.923 | -0.000 |
| 4b_sim_reml_appendsvy | mse_Mean | 400 | 25 | -0.005 | 1.058 | 0.885 | 0.731 | -0.002 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_16_57419 | 400 | 25 | 0.027 | 1.117 | 0.731 | 0.423 | 0.004 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_24_65453 | 400 | 25 | -0.047 | 1.105 | 0.385 | 0.500 | -0.007 |
| 4c_sim_reml_lnskew | Mean | 400 | 25 | 0.078 | 1.018 | 0.192 | 0.885 | 0.000 |
| 4c_sim_reml_lnskew | avg_fgt0_16_57419 | 400 | 25 | -0.080 | 1.105 | 0.269 | 0.538 | -0.004 |
| 4c_sim_reml_lnskew | avg_fgt0_24_65453 | 400 | 25 | -0.049 | 1.004 | 0.385 | 0.923 | -0.000 |
| 4c_sim_reml_lnskew | mse_Mean | 400 | 25 | -0.005 | 1.058 | 0.846 | 0.692 | -0.002 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_16_57419 | 400 | 25 | 0.025 | 1.125 | 0.731 | 0.269 | 0.004 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_24_65453 | 400 | 25 | -0.049 | 1.105 | 0.346 | 0.462 | -0.008 |
| 5b_sim_reml2_lny | Mean | 440 | 25 | -0.041 | 1.099 | 0.577 | 0.538 | -0.000 |
| 5b_sim_reml2_lny | avg_fgt0_pvar | 440 | 25 | 0.032 | 1.024 | 0.692 | 0.808 | 0.001 |
| 5b_sim_reml2_lny | mse_Mean | 440 | 25 | 0.003 | 1.224 | 1.000 | 0.115 | -0.003 |
| 5b_sim_reml2_lny | mse_avg_fgt0_pvar | 440 | 25 | 0.048 | 1.133 | 0.577 | 0.346 | 0.002 |
| 5c_sim_reml2_lnskew | Mean | 440 | 25 | -0.040 | 1.098 | 0.577 | 0.538 | -0.000 |
| 5c_sim_reml2_lnskew | avg_fgt0_16_57419 | 440 | 25 | 0.030 | 1.018 | 0.731 | 0.846 | 0.001 |
| 5c_sim_reml2_lnskew | avg_fgt0_24_65453 | 440 | 25 | 0.001 | 0.946 | 1.000 | 0.962 | 0.000 |
| 5c_sim_reml2_lnskew | mse_Mean | 440 | 25 | 0.003 | 1.227 | 1.000 | 0.115 | -0.003 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_16_57419 | 440 | 25 | 0.051 | 1.143 | 0.538 | 0.308 | 0.002 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_24_65453 | 440 | 25 | 0.019 | 1.109 | 0.615 | 0.615 | 0.002 |

**python (your run)**

| sim | stat | n_areas | K | mean_z | mean_z2 | p_bias | p_spread | rel_diff_of_means |
|---|---|---|---|---|---|---|---|---|
| 2e_sim_ell_normal | Mean | 400 | 40 | 0.061 | 1.115 | 0.463 | 0.220 | 0.001 |
| 2e_sim_ell_normal | avg_fgt0_pvar | 400 | 40 | -0.057 | 1.053 | 0.512 | 0.512 | -0.004 |
| 2e_sim_ell_normal | StdErr | 400 | 40 | 0.002 | 1.126 | 0.951 | 0.122 | -0.001 |
| 2e_sim_ell_normal | se_fgt0_pvar | 400 | 40 | -0.030 | 1.051 | 0.780 | 0.585 | -0.002 |
| 2f_sim_ell_nonnormal | Mean | 401 | 40 | -0.035 | 1.002 | 0.537 | 0.756 | -0.001 |
| 2f_sim_ell_nonnormal | avg_fgt0_16_57419 | 401 | 40 | 0.036 | 0.981 | 0.585 | 0.902 | 0.003 |
| 2f_sim_ell_nonnormal | avg_fgt0_24_65453 | 401 | 40 | 0.010 | 1.047 | 0.902 | 0.537 | 0.000 |
| 2f_sim_ell_nonnormal | StdErr | 401 | 40 | -0.008 | 1.011 | 0.829 | 0.756 | -0.002 |
| 2f_sim_ell_nonnormal | se_fgt0_16_57419 | 401 | 40 | 0.096 | 0.907 | 0.049 | 0.976 | 0.006 |
| 2f_sim_ell_nonnormal | se_fgt0_24_65453 | 401 | 40 | -0.019 | 1.066 | 0.756 | 0.439 | -0.002 |
| 3f_sim_h3_lny | Mean | 400 | 25 | -0.020 | 1.248 | 0.769 | 0.077 | -0.000 |
| 3f_sim_h3_lny | avg_fgt0_pvar | 400 | 25 | 0.037 | 1.216 | 0.538 | 0.115 | 0.001 |
| 3f_sim_h3_lny | mse_Mean | 400 | 25 | 0.074 | 1.123 | 0.231 | 0.462 | 0.010 |
| 3f_sim_h3_lny | mse_avg_fgt0_pvar | 400 | 25 | 0.045 | 1.276 | 0.538 | 0.077 | 0.003 |
| 3g_sim_h3_lnskew_w | Mean | 400 | 25 | -0.019 | 1.248 | 0.769 | 0.077 | -0.000 |
| 3g_sim_h3_lnskew_w | avg_fgt0_pvar | 400 | 25 | 0.027 | 1.213 | 0.731 | 0.115 | 0.001 |
| 3g_sim_h3_lnskew_w | mse_Mean | 400 | 25 | 0.075 | 1.127 | 0.192 | 0.462 | 0.011 |
| 3g_sim_h3_lnskew_w | mse_avg_fgt0_pvar | 400 | 25 | 0.048 | 1.267 | 0.462 | 0.077 | 0.004 |
| 3h_sim_h3_bcox | Mean | 400 | 25 | -0.019 | 1.248 | 0.769 | 0.077 | -0.000 |
| 3h_sim_h3_bcox | avg_fgt0_pvar | 400 | 25 | 0.027 | 1.218 | 0.731 | 0.115 | 0.001 |
| 3h_sim_h3_bcox | mse_Mean | 400 | 25 | 0.075 | 1.126 | 0.192 | 0.462 | 0.011 |
| 3h_sim_h3_bcox | mse_avg_fgt0_pvar | 400 | 25 | 0.049 | 1.269 | 0.462 | 0.077 | 0.004 |
| 4b_sim_reml_appendsvy | Mean | 400 | 25 | 0.039 | 1.000 | 0.538 | 0.923 | 0.000 |
| 4b_sim_reml_appendsvy | avg_fgt0_16_57419 | 400 | 25 | -0.051 | 1.027 | 0.423 | 0.808 | -0.003 |
| 4b_sim_reml_appendsvy | avg_fgt0_24_65453 | 400 | 25 | -0.026 | 0.966 | 0.615 | 0.962 | -0.000 |
| 4b_sim_reml_appendsvy | mse_Mean | 400 | 25 | 0.046 | 1.124 | 0.308 | 0.462 | 0.006 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_16_57419 | 400 | 25 | 0.113 | 1.145 | 0.077 | 0.269 | 0.016 |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_24_65453 | 400 | 25 | 0.065 | 0.979 | 0.231 | 0.962 | 0.008 |
| 4c_sim_reml_lnskew | Mean | 400 | 25 | 0.038 | 0.999 | 0.538 | 0.923 | 0.000 |
| 4c_sim_reml_lnskew | avg_fgt0_16_57419 | 400 | 25 | -0.055 | 1.026 | 0.385 | 0.808 | -0.003 |
| 4c_sim_reml_lnskew | avg_fgt0_24_65453 | 400 | 25 | -0.029 | 0.971 | 0.615 | 0.962 | -0.000 |
| 4c_sim_reml_lnskew | mse_Mean | 400 | 25 | 0.046 | 1.121 | 0.346 | 0.462 | 0.006 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_16_57419 | 400 | 25 | 0.109 | 1.140 | 0.077 | 0.269 | 0.016 |
| 4c_sim_reml_lnskew | mse_avg_fgt0_24_65453 | 400 | 25 | 0.061 | 0.973 | 0.231 | 0.962 | 0.007 |
| 5b_sim_reml2_lny | Mean | 440 | 25 | 0.075 | 1.027 | 0.192 | 0.808 | 0.000 |
| 5b_sim_reml2_lny | avg_fgt0_pvar | 440 | 25 | -0.013 | 1.196 | 0.923 | 0.154 | -0.000 |
| 5b_sim_reml2_lny | mse_Mean | 440 | 25 | 0.095 | 1.122 | 0.154 | 0.423 | 0.012 |
| 5b_sim_reml2_lny | mse_avg_fgt0_pvar | 440 | 25 | -0.057 | 1.080 | 0.423 | 0.538 | -0.010 |
| 5c_sim_reml2_lnskew | Mean | 440 | 25 | 0.075 | 1.026 | 0.192 | 0.808 | 0.000 |
| 5c_sim_reml2_lnskew | avg_fgt0_16_57419 | 440 | 25 | -0.011 | 1.181 | 0.923 | 0.154 | -0.000 |
| 5c_sim_reml2_lnskew | avg_fgt0_24_65453 | 440 | 25 | -0.014 | 1.078 | 0.808 | 0.769 | -0.000 |
| 5c_sim_reml2_lnskew | mse_Mean | 440 | 25 | 0.097 | 1.128 | 0.154 | 0.423 | 0.012 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_16_57419 | 440 | 25 | -0.055 | 1.074 | 0.462 | 0.538 | -0.010 |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_24_65453 | 440 | 25 | 0.077 | 1.075 | 0.269 | 0.731 | 0.013 |

2 of 132 tests reach p ≤ 0.05. About 13 would by chance, and the hits are spread across sources (one is your own Python run). No statistic shows a systematic shift in any package.

### 4c. Stata against itself

Re-running the do-file commands in Stata (`export_validation_fixtures.do`) and comparing with the logged run (10 listed areas):

| sim | stat | areas | max_rel_diff | identical |
|---|---|---|---|---|
| 2e_sim_ell_normal | Mean | 10 | 0.00106 | False |
| 2e_sim_ell_normal | avg_fgt0_pvar | 10 | 0.00438 | False |
| 2e_sim_ell_normal | StdErr | 10 | 0.00405 | False |
| 2e_sim_ell_normal | se_fgt0_pvar | 10 | 0.00853 | False |
| 2f_sim_ell_nonnormal | Mean | 10 | 2.32e-08 | True |
| 2f_sim_ell_nonnormal | avg_fgt0_16_57419 | 10 | 2.13e-16 | True |
| 2f_sim_ell_nonnormal | avg_fgt0_24_65453 | 10 | 1.58e-16 | True |
| 2f_sim_ell_nonnormal | StdErr | 10 | 1.15e-08 | True |
| 2f_sim_ell_nonnormal | se_fgt0_16_57419 | 10 | 3.2e-07 | True |
| 2f_sim_ell_nonnormal | se_fgt0_24_65453 | 10 | 1.03e-07 | True |
| 3f_sim_h3_lny | Mean | 10 | 2.28e-08 | True |
| 3f_sim_h3_lny | avg_fgt0_pvar | 10 | 1.76e-16 | True |
| 3f_sim_h3_lny | mse_Mean | 10 | 0.302 | False |
| 3f_sim_h3_lny | mse_avg_fgt0_pvar | 10 | 0.524 | False |
| 3g_sim_h3_lnskew_w | Mean | 10 | 2.32e-08 | True |
| 3g_sim_h3_lnskew_w | avg_fgt0_pvar | 10 | 1.45e-16 | True |
| 3g_sim_h3_lnskew_w | mse_Mean | 10 | 0.304 | False |
| 3g_sim_h3_lnskew_w | mse_avg_fgt0_pvar | 10 | 0.532 | False |
| 3h_sim_h3_bcox | Mean | 10 | 2.29e-08 | True |
| 3h_sim_h3_bcox | avg_fgt0_pvar | 10 | 0 | True |
| 3h_sim_h3_bcox | mse_Mean | 10 | 0.304 | False |
| 3h_sim_h3_bcox | mse_avg_fgt0_pvar | 10 | 0.541 | False |
| 4b_sim_reml_appendsvy | Mean | 10 | 2.2e-08 | True |
| 4b_sim_reml_appendsvy | avg_fgt0_16_57419 | 10 | 3.11e-08 | True |
| 4b_sim_reml_appendsvy | avg_fgt0_24_65453 | 10 | 5.24e-09 | True |
| 4b_sim_reml_appendsvy | mse_Mean | 10 | 0.166 | False |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_16_57419 | 10 | 0.334 | False |
| 4b_sim_reml_appendsvy | mse_avg_fgt0_24_65453 | 10 | 0.553 | False |
| 4c_sim_reml_lnskew | Mean | 10 | 2.7e-08 | True |
| 4c_sim_reml_lnskew | avg_fgt0_16_57419 | 10 | 0 | True |
| 4c_sim_reml_lnskew | avg_fgt0_24_65453 | 10 | 0 | True |
| 4c_sim_reml_lnskew | mse_Mean | 10 | 0.163 | False |
| 4c_sim_reml_lnskew | mse_avg_fgt0_16_57419 | 10 | 0.317 | False |
| 4c_sim_reml_lnskew | mse_avg_fgt0_24_65453 | 10 | 0.554 | False |
| 5b_sim_reml2_lny | Mean | 10 | 2.45e-08 | True |
| 5b_sim_reml2_lny | avg_fgt0_pvar | 10 | 0 | True |
| 5b_sim_reml2_lny | mse_Mean | 10 | 0.25 | False |
| 5b_sim_reml2_lny | mse_avg_fgt0_pvar | 10 | 0.332 | False |
| 5c_sim_reml2_lnskew | Mean | 10 | 2.22e-08 | True |
| 5c_sim_reml2_lnskew | avg_fgt0_16_57419 | 10 | 0 | True |
| 5c_sim_reml2_lnskew | avg_fgt0_24_65453 | 10 | 0 | True |
| 5c_sim_reml2_lnskew | mse_Mean | 10 | 0.254 | False |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_16_57419 | 10 | 0.348 | False |
| 5c_sim_reml2_lnskew | mse_avg_fgt0_24_65453 | 10 | 0.285 | False |

H3/REML point estimates repeat exactly, because their Monte Carlo step is seeded. The **bootstrap MSEs do not**. In `sae_mc_bs.ado` / `sae_ebp.ado` the bootstrap survey errors are drawn with Stata's `rnormal()` and the refits get `seed(c(rngstate))`, so they depend on the session's RNG state rather than on the default seed. ELL 2e also changes, because it depends on what ran before it in the session. On these 10 areas, Stata's two runs differ in MSE by as much as Stata differs from R or Python. So MSE differences between packages are not evidence of a porting problem.

## What remains different by design

* **λ / k precision** (Stage 1b): ports solve exactly, while Stata stops at |skew| < 0.001. Add a λ/k input option for Stata-replication runs.
* **Random-number generators**: Stata, numpy (PCG64) and R (Mersenne-Twister) can never give the same draws. Agreement of simulated outputs is therefore statistical (Stage 4), and exact only with a shared stream (Stage 2).
* **Deliberate deviations listed in the top-level README §6** (missing simulated welfare, negative-skew lnskew, stepvif, model auto, multi-level benchmarking, reml2 appendsvy): none is triggered by do-files 2–5.
* **Stata's bootstrap MSEs are not reproducible across sessions** even with the default seed (4c). Set `set seed` before each `sae sim` in the article's do-files if the published MSEs must be reproducible.

## Files

`results/01_model_compare.csv` (every value), `02_pinned_transform.csv`, `03_common_draws_compare.csv`, `05_sim_consistency.csv`, `06_*.csv`, `07_pairwise_summary.csv`, `07_stata_rerun_vs_log.csv`. Rebuild this file with `python 08_build_comparison_md.py`.
