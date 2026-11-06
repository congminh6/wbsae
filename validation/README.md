# Stata ↔ R ↔ Python validation of the `sae` ports

> **Full stage-by-stage comparison with the Stata fixtures: see [COMPARISON.md](COMPARISON.md).**

Checks, stage by stage, that `wbsae` (R and Python) reproduce the Stata `sae` package on the
**same data** (`Stata/do/sae/survey.dta`, `census.dta`) and the **same commands** as do-files 2–5.

## Results (run of 23 Oct 2026)

| Stage | What is compared | Result |
|---|---|---|
| 1. First-stage models | every coefficient, SE, σ²η, σ²ε, ratio, sampling var. of σ²η, alpha model, R², adj. R², RMSE, F, REML sd's — Stata log vs R vs Python | **Identical to the last digit Stata prints** for all untransformed models (2a–2e, 3a–3d, 4a, 5a: 241 of 241 values in each language). |
| 1b. Transformed models (3g, 3h, 4c, 5c) | same, with `lnskew_w` / `bcox` / `lnskew` | Differ in the 4th–7th digit **only because of λ / k**: Stata's `bcskew0`/`lnskew0` stop at \|skewness\| < 0.001 (λ = −0.0363523, skewness 0.000564 — exactly what Stata prints), the ports solve the root exactly (λ = −0.0369605). With Stata's λ / k pinned, all 54 of 54 values match within the rounding of the printed λ / k. |
| 2. Simulation logic | every `sae sim` of the do-files run in R and Python on **one shared stream of random numbers** | **Identical**: ≤ 1e-12 relative (point estimates, StdErr, bootstrap MSEs); REML runs ≤ 1e-6 (REML optimiser tolerance). So R and Python implement the same algorithm; their differences on your runs are purely random-number-generator noise. |
| 3. Simulation outputs vs Stata | Stata's listed areas, your R run and your Python run vs the Monte Carlo distribution from K seeded Python runs | **Consistent with Monte Carlo noise; no systematic shift** in any point estimate, StdErr or MSE (see `results/05_sim_consistency.csv`). |
| 4. Exact Stata checks (after `export_validation_fixtures.do`) | Stata's full-precision λ / k pinned; port indicators on Stata's own ydump; all areas of every sim | 70/71 transformed-model values identical (one REML sd at 1.4e-7); FGT0 identical to 1e-16 on Stata's ydump; all-area outputs consistent with MC noise. Details in COMPARISON.md. |

### How much two correct runs differ (median over areas, mcrep = bsrep = rep = 100)

| sim | Mean | FGT0 | StdErr / MSE |
|---|---|---|---|
| ELL (2e, 2f) | 0.35 (1.6–1.8%) | 0.018–0.021 (≈8% of FGT0 at p25) | StdErr ±8–9% |
| H3 CensusEB (3f–3h) | 0.16 (0.8%) | 0.009–0.010 (≈4%) | MSE ±15–16% |
| REML EB (4b, 4c) | 0.14–0.16 (0.7–0.8%) | 0.008–0.009 (≈4%) | MSE ±15–16% |

These are run-to-run standard deviations of a single area's estimate. Differences of this size
between Stata, R and Python are expected even if all three were perfect; area-level MSEs from
100 bootstrap replicates are especially noisy.

## Code review (ports vs `lsae_povmap.mata` / `sae_mc_bs.ado` / `sae_ebp*.ado`)

The simulation code was read side by side with the Mata routines (`_s2cs_base0`,
`_s2sc_sim_cols2`, `_s2sc_sim_molina`, `_ebcensus4`, `_s2sc_sim_ebp`, `ebp_match`,
`_s2sc_sim_ebp2`, `ebp_match_double`) and the ado bootstrap loops. Each element below matches
Stata: parametric β ~ N(b_GLS, V_GLS) and σ²η ~ Gamma(s²/v, v/s) for ELL; the ELL ε variance
(MSE − σ²η); empirical η / ε vectors for `nonnormal`; H3 census ε variance = Henderson σ²ε with the
bootstrap survey ε from √(MSE − σ²η); the EB conditional mean/variance of η (`_f_ebmatch`) and
(0, σ²η) for non-sampled areas; one-fold EB variance σ²u(1 − γ); two-fold mean/sd and the
area-only fallback; `appendsvy` weighting; FGT with `y <= z`; bootstrap "true" population from
one draw with σ²η of the original fit.

Points worth acting on:

1. **Transform precision (the only model-stage difference).** Add an argument to pass λ / k
   explicitly (e.g. `lam=` in `sim_h3/sim_reml/sim_reml2`, R `lambda =`), or a
   `stata_tol = TRUE` mode that stops at |skewness| < 0.001. Without it no Stata replication run
   with `bcox`/`lnskew` can match digit for digit. Also print λ / k at full precision.
2. **Deliberate deviations from Stata** (top-level README §6–8) will make the ports differ from
   Stata whenever they are triggered: missing simulated welfare gets weight 0 (Stata counts it as
   welfare 0, i.e. poor), negative-skew `lnskew`, `stepvif`, `model auto` `_cons`, multi-level
   benchmarking, `reml2 appendsvy`. None is triggered by do-files 2–5. Consider a single
   `stata_compat` switch so "replicate Stata" and "corrected" behaviour are both available and
   documented.
3. **Inherited Stata quirks kept on purpose — worth a methods note.**
   (a) Two-fold CensusEB (`_s2sc_sim_ebp2`) draws every household independently from
   N(xβ + μ_j, sd_j) instead of one subarea/area effect shared by the households of a subarea. Means and
   FGT are unaffected in expectation, but inequality indicators (Gini, GE) computed per
   simulation are biased upward, because the conditional variance of the area effects is added
   as within-area dispersion.
   (b) H3 CensusEB with an alpha model (`zvar`/`yhat`): census errors use the *unscaled*
   alpha-model variance, the bootstrap survey errors the variance rescaled to mean σ²ε
   (`allest[3,25]`), so the bootstrap "truth" and the census simulation use different
   heteroskedasticity levels. This affects 3g/3h.
4. **R and Python use different draw conventions** (β-draw matrix filled by row in numpy and by
   column in R; `sample.int` vs `Generator.integers`). Statistically irrelevant. If you want CI
   to show R ≡ Python digit for digit, route all draws through one small internal RNG interface
   (normal / gamma / index) with a pluggable shared-stream backend, as `03_common_draws.*` does
   by monkey-patching.
5. **R `.set_seed()` calls `set.seed()` on the user's global RNG** and leaves it changed. Restore
   `.Random.seed` on exit (or use a local stream) so calling `sae_sim_*` has no side effect.
6. **Seeds in the do-files.** They rely on `sae`'s default seeds, so 3f/3g/3h (and 4b/4c, 5b/5c)
   are driven by almost the same random stream in each package; their agreement or disagreement
   repeats across them and is not independent evidence. Set `seed()` explicitly in the article's
   do-files.
7. **The texdoc logs only show `list in 1/10`.** That caps the Stata-side test at 10 areas.
   `stata/export_validation_fixtures.do` saves the full outputs; `05_sim_consistency.py` uses them
   automatically when present.

## Scripts

Run from this folder (Python ≥ 3.9 with numpy/scipy/pandas; R with `wbsae` and `haven`
installed). `SAE_ROOT` can point to another copy of `sae_new`.

| Script | Stage | Output |
|---|---|---|
| `01_compare_models.py` | 1 | `results/01_model_compare*.csv` |
| `02_pin_transform.py [--bcox-lambda L --lnskew-k K]` | 1b | `results/02_pinned_transform*.csv` |
| `03_common_draws.py`, then `Rscript 03_common_draws.R`, then `03_compare_common_draws.py` | 2 | `results/03_common_draws_compare.csv` |
| `04_python_replicates.py [K]` (resumable; ~1–2 h for K = 25 on one core) | 3 | `work/reps/*.csv` |
| `05_sim_consistency.py` | 3 | `results/05_sim_consistency.csv` |
| `stata/export_validation_fixtures.do` (in Stata; writes into `validation/stata`), then `06_exact_from_stata_fixtures.py` | 4 | `results/06_*.csv` |
| `07_pairwise_summary.py` | 4 | `results/07_*.csv` |
| `08_build_comparison_md.py` | report | `COMPARISON.md` |

### Reading `05_sim_consistency.csv`
For each area and statistic, z = (external − mean of K Python runs) / (sd · √(1 + 1/K)).
`mean_z` ≈ 0 means there is no shift and `mean_z2` ≈ 1 means the run is no noisier than a Python run.
`p_bias` and `p_spread` are calibrated by leave-one-out on the Python runs (smallest
attainable p = 1/(K+1)). With ~100 tests, about 10 will show p ≤ 0.05 by chance.

### Stage 4: what the Stata export adds
* Full-precision λ / k, so that `02_pin_transform.py` becomes an exact (not a bracketing) test.
* All 400/440 areas of every `sae sim`, so stage 3 is tested on all areas.
* The 2f ELL ydump: `06_exact_from_stata_fixtures.py` runs the ports' own indicator code
  (`compute_block` / `SimAccumulator`) on Stata's simulated welfare vectors and compares with
  Stata's output. This is an exact check of the indicator/aggregation stage, independent of the RNG.
