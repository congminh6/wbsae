# wbsae: unit-level small area estimation of poverty in R and Python

`wbsae` is an R and Python implementation of the World Bank Stata package
[`sae`](https://github.com/pcorralrodas/SAE-Stata-Package) (version 2.2.4, Mata library
`lsae_povmap` 0.6). Both packages provide the same commands, option names, outputs and file formats
as the Stata package. On the same data and options they give the same model estimates as Stata, and
simulated estimates with the same distribution (see [Validation](#10-validation-against-stata)).

This guide is for users of the R and Python packages. Command-by-command equivalences with Stata
are in [`syntax_comparison.md`](syntax_comparison.md).

**Contents**

1. [Installation](#1-installation)
2. [Methods covered](#2-methods-covered)
3. [Workflow](#3-workflow)
4. [Preparing the data](#4-preparing-the-data)
5. [Step 1: import the census](#5-step-1-import-the-census)
6. [Step 2: fit and select the model](#6-step-2-fit-and-select-the-model)
7. [Step 3: simulate small area estimates](#7-step-3-simulate-small-area-estimates)
8. [Step 4 (optional): simulated welfare vectors and post-processing](#8-step-4-optional-simulated-welfare-vectors-and-post-processing)
9. [Random numbers, reproducibility and Monte Carlo error](#9-random-numbers-reproducibility-and-monte-carlo-error)
10. [Validation against Stata](#10-validation-against-stata)
11. [Differences from the Stata package](#11-differences-from-the-stata-package)
12. [Function reference](#12-function-reference)

---

## 1. Installation

Both packages are pure code (no compiled extensions or plug-ins) and run on Windows, macOS and Linux.

**Python** (≥ 3.9; depends on numpy, scipy, pandas)

```bash
pip install ./Python            # from the repository folder
pip install "./Python[test]"    # + pytest, statsmodels for the test suite
```

On Windows, `Python\install_packages.bat` installs the package in editable mode with all dependencies.

```python
import wbsae
print(wbsae.__version__)        # 1.0.0
```

**R** (≥ 4.1; depends on jsonlite; haven is recommended for reading `.dta` files)

```r
install.packages(c("jsonlite", "haven"))
install.packages("R/wbsae", repos = NULL, type = "source")   # from the repository folder
library(wbsae)
```

`Rscript R/install_packages.R` does the same and also installs the packages used by the tests
(testthat, lme4).

## 2. Methods covered

| Method | Location effects / errors | MSE | Python | R |
|---|---|---|---|---|
| ELL (Elbers, Lanjouw and Lanjouw 2003) | parametric or bootstrap draws of β, σ²η; normal or empirical (non-normal) η and ε | simulation s.e. | `sim_ell`, `sim_lmm` | `sae_sim_ell`, `sae_sim_lmm` |
| CensusEB, Henderson III fit (Corral, Molina and Nguyen 2021) | EB conditional η for sampled areas | parametric bootstrap | `sim_h3` | `sae_sim_h3` |
| CensusEB, ELL fit | as above, ELL variance components | parametric bootstrap | `sim_elleb` | `sae_sim_elleb` |
| EB / CensusEB, REML one-fold (Molina and Rao 2010) | EB η; `appendsvy` gives EB proper | parametric bootstrap | `sim_reml` | `sae_sim_reml` |
| CensusEB, REML two-fold (Marhuenda et al. 2017) | area and subarea effects | parametric bootstrap | `sim_reml2` | `sae_sim_reml2` |

All methods support heteroskedastic household errors through an alpha model (ELL and H3 fits),
survey weights, the transformations `lny`, `bcox`, `lnskew` and `lnskew_w`, several poverty lines
or a poverty-line variable, any set of aggregation levels, and the indicators FGT0–2, GE(0), GE(1),
GE(2) and the Gini. CensusEB with an H3 fit can also benchmark the estimates to direct survey
estimates.

## 3. Workflow

```
survey data ──► (model selection) ──► model fit ──► simulation ──► estimates (+ MSE)
census data ──► data_import ─────────────────────────┘        └──► ydump ──► proc_indicators / proc_stats
```

1. **Import the census** once into a column file (`.wbsae`). This is the equivalent of `sae data import`.
2. **Fit and select the model** on the survey (`model_*`).
3. **Simulate** welfare in the census and compute the indicators and their noise (`sim_*`). Each
   `sim_*` call refits the model itself, so step 2 is for model selection and inspection only.
4. Optionally **save the simulated welfare vectors** (`ydump`) and compute further indicators
   later (`proc_indicators`, `proc_stats`).

## 4. Preparing the data

**Survey** (a pandas DataFrame or R data.frame): the dependent variable, the covariates, the area
identifier, a unique household identifier and, optionally, survey weights. Create dummies for
categorical covariates beforehand; Stata's factor-variable syntax (`i.var`) is not supported.

**Census** (a DataFrame/data.frame or a path to a `.dta`, `.csv`, `.parquet` (Python) or `.rds` (R)
file): the same covariates, the same area identifier, a household identifier, the expansion factor
(e.g. household size) and, if used, the poverty-line variable and any variables needed by the alpha
model.

**Area identifiers must be numeric and hierarchical**, as in Stata: `aggids` truncates the
identifier by powers of ten. With `HID = 10101` (domain 101, area 01), `aggids = [0]` reports by
`HID`, `aggids = [2]` by `trunc(HID/100)` = domain, and an `aggids` value of at least the number of
digits gives the national total. The two-fold commands use the same rule: `area = 2` means
the larger area is `trunc(subarea/100)`.

Variables in the model must have the same names and definitions in survey and census. Observations
with missing values in any model variable are dropped (survey) or excluded (census). Neither data
set needs to be sorted.

## 5. Step 1: import the census

Python:

```python
import pandas as pd
import wbsae

census = pd.read_stata("census.dta")
wbsae.data_import(census, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
                  dataout="census.wbsae")
```

R:

```r
library(wbsae)
census <- haven::read_dta("census.dta")
sae_data_import(census, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
                dataout = "census.wbsae")
```

`varlist` lists every census variable the simulation will need: covariates, expansion factor,
poverty-line variable, alpha-model variables and any `addvars`. The `.wbsae` file is the same in
both languages, so a census imported in R can be used from Python and vice versa. Stata's Mata
census files cannot be read; re-import the census from the original data.

## 6. Step 2: fit and select the model

### Fitting

| Stata | Python | R |
|---|---|---|
| `sae model ell y x1 x2, area(HID)` | `wbsae.model_ell(svy, "y", ["x1","x2"], "HID")` | `sae_model_ell(svy, y ~ x1 + x2, area = "HID")` |
| `sae model h3 …` | `wbsae.model_h3(…)` | `sae_model_h3(…)` |
| `sae model reml y x1 x2, area(HID)` | `wbsae.model_reml(svy, "y", ["x1","x2"], "HID")` | `sae_model_reml(svy, y ~ x1 + x2, area = "HID")` |
| `sae model reml2 y x1 x2, subarea(HID) area(2)` | `wbsae.model_reml2(svy, "y", ["x1","x2"], "HID", 2)` | `sae_model_reml2(svy, y ~ x1 + x2, subarea = "HID", area = 2)` |

In R the dependent variable and covariates can be given as a formula (`y ~ x1 + x2`) or as
`y = "y", x = c("x1", "x2")`. A formula takes variable names only, since the same names are read
from the census: create transformed variables, such as `log(y)`, first. Survey weights (Stata `[aw=w]`) are given with `weights = "w"`.

```python
svy = pd.read_stata("survey.dta")
m = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", weights="hhweight", zvar=["x1"])
print(m.summary())            # Stata-style display: OLS, alpha and GLS tables, diagnostics
m.coef_table("gls")           # also "ols" and "alpha": coef, std_err, z, p_value
m.scalars()                   # rmse_beta, r2_beta, F_beta, eta_var, eps_var, eta_ratio, ...
```

```r
svy <- as.data.frame(haven::zap_labels(haven::read_dta("survey.dta")))
m <- sae_model_h3(svy, Y ~ x1 + x2, area = "HID", weights = "hhweight", zvar = "x1")
summary(m)
coef_table(m, "gls")
lmm_scalars(m)
```

REML fits return the coefficients, the variance components and the BLUPs:

```python
r = wbsae.model_reml(svy, "Y", ["x1", "x2"], "HID")
print(r.summary()); r.coef_table(); r.variance_components()   # var(area), var(Residual)
```

```r
r <- sae_model_reml(svy, Y ~ x1 + x2, area = "HID")
print(r); r$beta
```

### Heteroskedasticity (alpha model)

`zvar`, `yhat` and `yhat2` specify the alpha model as in Stata: `zvar` enters directly, `yhat`
interacts with the OLS linear prediction and `yhat2` with its square. `alfatest = "name"` returns
the alpha model's dependent variable and the OLS prediction (`name_alfa`, `name_xb`), which you can use to
select alpha-model variables. In Stata these are added to the data; in the ports they are returned
as `m.alfatest` (Python) / `m$alfatest` (R).

### Model selection

`model_auto` / `sae_model_auto` reproduce `sae model auto`. They run a stepwise selection of the beta
model at significance `pr` (in percent), drop collinear variables by VIF (`stepvif_threshold`),
and select the alpha model.

## 7. Step 3: simulate small area estimates

### H3 CensusEB (recommended for ELL-type data)

```python
res = wbsae.sim_h3(svy, "Y", ["x1", "x2"], "HID", matin="census.wbsae", pwcensus="hhsize",
                   uniqid="hhid", lny=True, plinevar="pvar", indicators=["fgt0", "fgt1"],
                   aggids=[0, 2], mcrep=100, bsrep=100)
res.estimates
```

```r
res <- sae_sim_h3(svy, Y ~ x1 + x2, area = "HID", matin = "census.wbsae", pwcensus = "hhsize",
                  uniqid = "hhid", lny = TRUE, plinevar = "pvar", indicators = c("fgt0", "fgt1"),
                  aggids = c(0, 2), mcrep = 100, bsrep = 100)
res$estimates
```

### REML EB and two-fold CensusEB

```python
eb = wbsae.sim_reml(svy, "Y", ["x1", "x2"], "HID", matin="census.wbsae", pwcensus="hhsize",
                    uniqid="hhid", lny=True, plines=[16.57, 24.65], indicators="fgt0",
                    aggids=[0], mcrep=100, bsrep=100, appendsvy=True)
eb2 = wbsae.sim_reml2(svy, "Y", ["x1", "x2"], "HID", 2, matin="census.wbsae", pwcensus="hhsize",
                      uniqid="hhid", lny=True, plinevar="pvar", indicators="fgt0",
                      aggids=[0, 2], mcrep=100, bsrep=100)
```

```r
eb  <- sae_sim_reml(svy, Y ~ x1 + x2, area = "HID", matin = "census.wbsae", pwcensus = "hhsize",
                    uniqid = "hhid", lny = TRUE, plines = c(16.57, 24.65), indicators = "fgt0",
                    aggids = 0, mcrep = 100, bsrep = 100, appendsvy = TRUE)
eb2 <- sae_sim_reml2(svy, Y ~ x1 + x2, subarea = "HID", area = 2, matin = "census.wbsae",
                     pwcensus = "hhsize", uniqid = "hhid", lny = TRUE, plinevar = "pvar",
                     indicators = "fgt0", aggids = c(0, 2), mcrep = 100, bsrep = 100)
```

### ELL

```python
ell = wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", weights="hhweight", matin="census.wbsae",
                    pwcensus="hhsize", uniqid="hhid", eta="normal", epsilon="normal", lny=True,
                    plinevar="pvar", indicators="fgt0", aggids=[0], rep=100)
ell.estimates
```

```r
ell <- sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", weights = "hhweight", matin = "census.wbsae",
                   pwcensus = "hhsize", uniqid = "hhid", eta = "normal", epsilon = "normal",
                   lny = TRUE, plinevar = "pvar", indicators = "fgt0", aggids = 0, rep = 100)
ell$estimates
```

`sim_ell` uses `vce = "robust"` by default (Stata's `new` behaviour). `sim_lmm` exposes every
option of `sae sim lmm`, including `varest`, `bootstrap`, `ebest`, `psu` and `vce`.

### Key options

| Option | Meaning |
|---|---|
| `matin` | census file written by `data_import` |
| `pwcensus` | census expansion factor (e.g. household size); results are per individual |
| `uniqid` | household identifier, needed for reproducible ordering |
| `aggids` | aggregation levels (digits truncated from the area id; see §4) |
| `indicators` | any of `fgt0 fgt1 fgt2 ge0 ge1 ge2 gini`; the mean is always reported |
| `plines` / `plinevar` | poverty lines as numbers, or a census variable (one of the two) |
| `lny` / `bcox` / `lnskew` / `lnskew_w` | model `ln y`, a zero-skewness Box–Cox, or a zero-skewness log-shift (weighted with `lnskew_w`); results are back-transformed |
| `mcrep`, `bsrep` | Monte Carlo and bootstrap replications (EB methods) |
| `rep` | simulations (ELL) |
| `appendsvy` | REML: combine census simulations with the observed survey households (EB proper) |
| `benchmarklevel`, `bmindicator`, `wbm` | H3/ELL CensusEB: benchmark FGT0 and/or the mean to direct survey estimates at a higher level |
| `seed` | random-number seed (defaults as in Stata: ELL 123456789, H3/ELL-EB 3498743, REML 12345) |
| `ydump` | file for the simulated welfare vectors (§8) |

### Output

`estimates` is a DataFrame/data.frame with one row per unit of every aggregation level.

| Column | Content |
|---|---|
| `Unit` | area code at that level (0 for the national total) |
| `nHHLDs`, `nIndividuals` | census households and individuals (sum of `pwcensus`) |
| `Mean` | mean welfare |
| `avg_fgt0_<line>` … | indicators; `<line>` is the poverty-line variable (`_pvar`) or the value with `.` replaced by `_` (`16.574192` → `_16_57419`, as Stata's `strtoname`) |
| `mse_<column>` | EB methods: bootstrap MSE of each estimate; the CV is `sqrt(mse)/estimate` |
| `StdErr`, `se_<column>` | ELL: standard deviation over simulations |
| `MC`, `BS`, `nSim` | replications used |

The fitted model is in `res.model` / `res$model`, and for transformed models the transformation and
its parameter are in `res.transform` / `res$transform` (`.lam`: λ for `bcox`, k for `lnskew`).

## 8. Step 4 (optional): simulated welfare vectors and post-processing

`ydump = "file.wbsae"` writes every simulated welfare vector (columns `_ByID _ID _WEIGHT _YHAT1 …`
plus `addvars`, which `proc_stats` can use as groups). Indicators can then be computed for other lines, groups or levels without
re-simulating:

```python
wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", matin="census.wbsae", pwcensus="hhsize",
              uniqid="hhid", lny=True, rep=100, ydump="ydump.wbsae", addvars=["x1"])
wbsae.proc_indicators("ydump.wbsae", aggids=[0], indicators=["fgt0", "gini"], plines=[20])
wbsae.proc_stats("ydump.wbsae", aggids=[0], plines=[20], catvar="x1")
wbsae.data_export("ydump.wbsae", datasave="ydump.dta")     # also .csv, .parquet
```

```r
sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", matin = "census.wbsae", pwcensus = "hhsize",
            uniqid = "hhid", lny = TRUE, rep = 100, ydump = "ydump.wbsae", addvars = "x1")
sae_proc_indicators("ydump.wbsae", aggids = 0, indicators = c("fgt0", "gini"), plines = 20)
sae_proc_stats("ydump.wbsae", aggids = 0, plines = 20, catvar = "x1")
sae_data_export("ydump.wbsae", datasave = "ydump.dta")     # also .csv, .rds
```

A Stata-style dispatcher is available in both languages: `wbsae.sae("sim", "h3", svy, "Y", ["x1"],
"HID", …)` and `sae("sim", "h3", svy, "Y", "x1", area = "HID", …)`.

## 9. Random numbers, reproducibility and Monte Carlo error

Every `sim_*` call is reproducible given its `seed`. The three platforms use different random-number
generators: Stata (Mersenne Twister, 64-bit), R (Mersenne Twister, 32-bit) and numpy (PCG64). The
same seed therefore gives different draws in Stata, R and Python, and **simulated estimates and
MSEs will differ in the last digits between the three**, as they would between two Stata runs with
different seeds. Model estimates (Step 2) do not involve random numbers and agree exactly.

How large are these differences? For the validation data (§10), with `mcrep = bsrep = rep = 100`,
the run-to-run standard deviation of a single area's estimate was:

| Method | Mean welfare | FGT0 | Uncertainty measure |
|---|---|---|---|
| ELL | 1.7% | 0.02 | s.e. ± 8% |
| H3 CensusEB, REML EB | 0.8% | 0.01 | MSE ± 15% |
| Two-fold REML CensusEB (subareas) | 0.4% | 0.006 | MSE ± 15% |

These shrink with `1/sqrt(mcrep)` (point estimates) and `1/sqrt(bsrep)` (MSE). Use more
replications for final estimates than for exploration. A difference between two implementations, or
between two runs, should be judged against this Monte Carlo error.

In R, `seed` is set for the duration of a call (via `set.seed`) and the session's random-number state
is restored afterwards. Python uses a local generator and does not change numpy's global state.

## 10. Validation against Stata

The ports were validated stage by stage against `sae` 2.2.4 on the data of the Stata examples
(4,000 survey and 20,000 census households in 400 areas). The full report is in
`validation/COMPARISON.md`.

* **Model fit:** all 241 displayed quantities of the eleven untransformed fits (coefficients, standard errors,
  variance components, alpha model, diagnostics) equal Stata's to every displayed digit, in both
  languages.
* **Transformed models** (`bcox`, `lnskew`, `lnskew_w`): identical once Stata's transformation
  parameter is used. The ports solve for zero skewness exactly, Stata stops at |skewness| < 0.001
  (§11).
* **Simulation code:** fed the same random numbers, R and Python give the same estimates and
  MSEs to 1e-12 (ELL, H3) and 1e-6 (REML).
* **Indicators:** computed by the ports on Stata's own simulated welfare, FGT0 matches Stata's output
  to 1e-15.
* **Simulated estimates:** Stata, R and Python differ only by Monte Carlo error, with no systematic
  shift.

## 11. Differences from the Stata package

1. **Random numbers** (§9): estimates from `sim_*` agree with Stata in distribution, not digit
   for digit.
2. **Transformation parameters:** `bcskew0` / `lnskew0` roots are found to machine precision.
   Stata stops when |skewness| < 0.001, so λ or k differ from Stata's in the 4th–5th digit (on the
   validation data λ = −0.03696 vs −0.03635). Model coefficients on the transformed scale move
   accordingly, while back-transformed welfare estimates are unaffected beyond Monte Carlo error.
3. **File format:** Mata census and ydump files are replaced by the portable `.wbsae` format, shared
   by R and Python.
4. **Indicators** are computed natively; the PovcPlugin DLL is not needed. `allmata` and
   `colprocess` are accepted for compatibility but have no effect.
5. **`method()`** is validated, but per-area GLS matrices are always inverted in closed form, which gives
   the same numbers.
6. **Corrections of Stata behaviour** (results differ from Stata only when triggered):
   simulated welfare that cannot be back-transformed is excluded rather than counted as zero (and poor);
   `stepvif` drops variables only while the largest VIF exceeds the threshold; `model auto` never
   drops `_cons`; `reml2` with `appendsvy` works; the log-shift back-transformation respects the
   sign for negatively skewed variables; census rows with missing model variables are dropped
   before area panels are built.
7. **Benchmarking with several `aggids`:** the ratio is computed at the finest level not above
   `benchmarklevel` and applied level by level (identical to Stata for `aggids(0)`).
8. **Stata behaviour kept on purpose**, for comparability: CensusEB census errors use the unscaled
   alpha-model variance while the bootstrap survey errors use the rescaled one; two-fold CensusEB
   draws each household independently from its conditional distribution (`_s2sc_sim_ebp2`), which
   leaves FGT and means unaffected but raises per-simulation inequality measures; FGT uses
   `y <= z` in simulations and `y < z` in benchmark direct estimates.
9. **Not ported:** factor-variable syntax, legacy or unreachable Mata routines, and the empty
   `sae varselect / varcompare / exp` stubs.

## 12. Function reference

| Stata | Python `wbsae.` | R |
|---|---|---|
| `sae data import` | `data_import` | `sae_data_import` |
| `sae data export` | `data_export` | `sae_data_export` |
| `sae model lmm / ell / h3` | `model_lmm`, `model_ell`, `model_h3` (`fit_lmm`) | `sae_model_lmm`, `sae_model_ell`, `sae_model_h3` (`fit_lmm`) |
| `sae model reml / reml2` | `model_reml`, `model_reml2` | `sae_model_reml`, `sae_model_reml2` |
| `sae model auto` | `model_auto` | `sae_model_auto` |
| `sae sim lmm / ell` | `sim_lmm`, `sim_ell` | `sae_sim_lmm`, `sae_sim_ell` |
| `sae sim h3 / elleb` | `sim_h3`, `sim_elleb` (`sim_censuseb`) | `sae_sim_h3`, `sae_sim_elleb` (`sae_sim_censuseb`) |
| `sae sim reml / reml2` | `sim_reml`, `sim_reml2` | `sae_sim_reml`, `sae_sim_reml2` |
| `sae sim auto` | `sim_auto` | `sae_sim_auto` |
| `sae proc indicator / stats` | `proc_indicators`, `proc_stats` | `sae_proc_indicators`, `sae_proc_stats` |
| `bcskew0`, `lnskew0`, `lnskew0w` | `bcskew0`, `lnskew0(x, weights)` | `bcskew0`, `lnskew0(x, weights)` |
| `_pctile` / `summarize, detail` percentiles | `stata_pctile(x, p, w)` | `stata_pctile(x, p, w)` |
| — | `fgt`, `ge`, `gini`, `direct_indicators`, `vif`, `stepvif`, `read_census` | same names |

Every Python function has a docstring (`help(wbsae.sim_h3)`), and every R function a help page
(`?sae_sim_h3`).

### References

Corral, P., I. Molina and M. Nguyen (2021). Pull your small area estimates up by the bootstraps.
*Journal of Statistical Computation and Simulation* 91(16): 3304–3357.
Elbers, C., J. O. Lanjouw and P. Lanjouw (2003). Micro-level estimation of poverty and inequality.
*Econometrica* 71(1): 355–364.
Marhuenda, Y., I. Molina, D. Morales and J. N. K. Rao (2017). Poverty mapping in small areas under a
twofold nested error regression model. *Journal of the Royal Statistical Society A* 180(4): 1111–1136.
Molina, I. and J. N. K. Rao (2010). Small area estimation of poverty indicators. *Canadian Journal
of Statistics* 38(3): 369–385.
