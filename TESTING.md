# Testing wbsae (R and Python) against Stata `sae`

All test data and all reference numbers are produced **by Stata**, once, and committed.
The R and Python suites read the same `.dta` files, so both ports are tested on identical
households and against the same Stata results.

```
Stata/fixtures/make_test_fixtures.do   ──►  fixtures/stata/*.dta  (single source, committed)
                                                 │  python tools/sync_fixtures.py
                       ┌─────────────────────────┴──────────────────────────┐
     Python/tests/fixtures/stata/                         R/wbsae/tests/testthat/fixtures/stata/
     (pytest)                                             (testthat, R CMD check)
```

## Three layers of tests

| Layer | Files | Compares | Tolerance | Runs |
|---|---|---|---|---|
| 1. Unit tests | `test_models.py`, `test_sim.py`, … / `test-models.R`, `test-sim.R`, … | vectorised code vs loop-by-loop translations of the Mata routines; parameter recovery; option checks | 1e-8 – 1e-10 | every push / PR |
| 2. Exact Stata tests | `test_stata_exact.py`, `test_stata_auto.py` / `test-stata-exact.R`, `test-stata-auto.R` | every `e()` scalar and matrix of 13 `sae model` / `xtmixed` cases; transform skewness at Stata's λ / k; `sae proc indicator` and `sae sim ell` output recomputed from **Stata's own** simulated vectors; the two selection steps of `model auto` (VIFs of `_f_vif_mata`, variables kept by `stepwise, pr(): regress [aw=]`) | see below | every push / PR |
| 3. Distribution tests | `test_stata_stat.py` / `test-stata-stat.R` | `sim h3`, `sim ell`, `sim elleb`, `sim reml`, `sim reml2`, and `sim lmm` twice (H3 + EB + alpha model; ELL + non-normal errors + bootstrap): K = 20 Stata seeds vs K = 20 port seeds, per area and statistic (Mean, FGT0, MSE / StdErr) | z-tests, below | weekly, on demand, on push to `main` |

R ≡ Python is covered twice: transitively (both equal Stata) and directly by the parity
fixture (`test_crosslang.py` / `test-crosslang.R`, ≤ 1e-9, and each package reads the other's files).

### Tolerances (one table, used by both languages)

| Quantity | Tolerance | Why |
|---|---|---|
| OLS / H3 / ELL / GLS / alpha coefficients and scalars | rel 1e-8 | same formulas; differences are floating-point order of operations |
| their variance matrices | rel 1e-7 | |
| REML β | rel 1e-6 | optimiser stopping rule (xtmixed vs ours) |
| REML variance components | rel 1e-5 | likelihood is flat in σ² near the optimum |
| REML log likelihood | rel 1e-9 | |
| skewness of a transform at Stata's λ / k | rel 1e-8 | exact check of `boxcox`, `ln(y−k)`, weighted skewness |
| λ / k themselves | abs 5e-3 | Stata stops at \|skewness\| < 0.001; the ports solve the root exactly (known, documented difference) |
| indicators from Stata's simulated vectors | rel 5e-7; counts and FGT0 exact | aggregation and FGT / GE / Gini code, no random numbers involved; `sae data export` stores the ydump as float, so smooth indicators differ from Stata's (computed in double) at ~1e-8 |
| VIFs (`model auto`) | rel 1e-9 | same formula |
| simulations | \|mean z\| < 4/√n + 0.25; ≤ 5% of \|z\| > 4; median sd ratio in (0.6, 1.6) | different random-number generators: equality only in distribution |

## Workflow

### When the Stata package or the test design changes (rare)

1. In Stata: `global REPO "D:/Minh/sae_new"` then `do Stata/fixtures/make_test_fixtures.do` (a few minutes).
2. `python Python/tests/fixtures/make_fixtures.py` (rebuilds the R ↔ Python parity file from the new data).
3. `python tools/sync_fixtures.py` (copies into both packages, writes `SHA256SUMS`).
4. Run both suites locally, then commit `fixtures/`, `Python/tests/fixtures/`, `R/wbsae/tests/testthat/fixtures/`.

### Day to day

```bat
cd Python && python -m pytest -m "not slow"          :: ~20 s
cd Python && python -m pytest -m slow -s             :: distribution tests, a few minutes
```
```r
devtools::test("R/wbsae")                             # layers 1-2
Sys.setenv(WBSAE_SLOW_TESTS = "true"); devtools::test("R/wbsae", filter = "stata-stat")
```

### GitHub Actions (`.github/workflows/`)

| Workflow | Trigger | What it does |
|---|---|---|
| `python.yml` | push / PR touching `Python/` or `fixtures/` | pytest on Windows, macOS, Linux × Python 3.9 / 3.11 / 3.13, coverage |
| `r.yml` | push / PR touching `R/` or `fixtures/` | `R CMD check` on Windows, macOS, Linux × R release / devel / oldrel, plus R 4.1 (the minimum in DESCRIPTION) on Linux, coverage |
| `fixtures.yml` | every push / PR | package copies match `fixtures/stata`; parity file regenerates from the current code (≤ 1e-8; the REML optimum moves ~1e-9 across numpy / BLAS versions); no file > 50 MB |
| `stata-distribution.yml` | Mondays 04:17 UTC, manual, push to `main` | layer 3 in both languages; reports uploaded as artifacts |

`sae model auto` as a whole has no Stata reference: sae 2.2.4 does not ship `sae_model_auto.ado`,
and the GitHub version stops with a Mata conformability error against `lsae_povmap` 0.6. Its two
selection steps are tested instead (layer 2).

Stata itself never runs on GitHub (licence). It is needed only to regenerate the fixtures.

## What is deliberately **not** compared exactly

* Simulated welfare, point estimates and MSEs: random-number streams differ (layer 3 instead).
* λ / k of `bcskew0` / `lnskew0`: see tolerance table.
* The deliberate deviations listed in `README.md` §6 (bugs fixed rather than reproduced). None is
  triggered by the fixture cases; if a test case is added that triggers one, compare against the
  documented behaviour, not against Stata.

## Adding a test case

1. Add one `fx_case <id> <dataset> <Stata command>` line to section 2 of `make_test_fixtures.do`.
2. Add `<id>` with the equivalent port call to `LMM_CASES` in `test_stata_exact.py` **and** `test-stata-exact.R`
   (`test_cases_cover_the_do_file` fails until both lists match the do-file).
3. Regenerate (steps 1–4 above).
