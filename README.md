# sae_new — R and Python ports of the World Bank `sae` Stata package

Full re-implementation of [pcorralrodas/SAE-Stata-Package](https://github.com/pcorralrodas/SAE-Stata-Package)
(`sae` v2.2.4, Mata library `lsae_povmap` 0.6) in two native packages, each with its own unit tests:

| Folder | Package | Install | Tests |
|---|---|---|---|
| `Python/` | `wbsae` (numpy / scipy / pandas) | `pip install ./Python` | `cd Python && python -m pytest` |
| `R/wbsae/` | `wbsae` (base R + jsonlite) | `R CMD INSTALL R/wbsae` | `devtools::test("R/wbsae")` |

Other folders: `fixtures/` (Stata-generated test data shared by both test suites, see `TESTING.md`),
`Stata/fixtures/` (the do-file that writes them), `docs/` (user guide and Stata ↔ R ↔ Python syntax
comparison), `tools/` and `.github/workflows/` (CI).

Both packages use the same function names, arguments, output columns and file format, so a census
imported in R can be simulated in Python and vice versa.

## Command map

| Stata | Python (`import wbsae`) | R (`library(wbsae)`) |
|---|---|---|
| `sae data import` | `data_import` | `sae_data_import` |
| `sae data export` | `data_export` | `sae_data_export` |
| `sae model lmm / h3 / ell` | `model_lmm / model_h3 / model_ell` (`fit_lmm`) | `sae_model_lmm / sae_model_h3 / sae_model_ell` (`fit_lmm`) |
| `sae model reml / reml2` | `model_reml / model_reml2` | `sae_model_reml / sae_model_reml2` |
| `sae model auto` | `model_auto` | `sae_model_auto` |
| `sae sim lmm / ell` | `sim_lmm / sim_ell` | `sae_sim_lmm / sae_sim_ell` |
| `sae sim h3 / elleb` | `sim_h3 / sim_elleb` | `sae_sim_h3 / sae_sim_elleb` |
| `sae sim reml / reml2` | `sim_reml / sim_reml2` | `sae_sim_reml / sae_sim_reml2` |
| `sae sim auto` | `sim_auto` | `sae_sim_auto` |
| `sae proc indicator / stats` | `proc_indicators / proc_stats` | `sae_proc_indicators / sae_proc_stats` |
| `lnskew0w`, `bcskew0`, `lnskew0` | `lnskew0(x, weights)`, `bcskew0` | `lnskew0(x, weights)`, `bcskew0` |
| Stata-style dispatch | `sae("sim", "h3", ...)` | `sae("sim", "h3", ...)` |

Every option of the Stata commands is available under the same name (lower case): `area`, `uniqid`,
`pwcensus`, `matin`, `mcrep`, `bsrep`, `rep`, `aggids`, `indicators` (fgt0/1/2, ge0/1/2, gini), `plines`,
`plinevar`, `lny`, `bcox`, `lnskew`, `lnskew_w`, `zvar`, `yhat`, `yhat2` (incl. `_one`), `alfatest`, `vce`,
`method`, `psu`, `eta`/`epsilon` (normal / nonnormal), `bootstrap`, `ebest`, `ydump`, `ydumpdta`,
`numfiles`, `prefix`, `addvars`, `results`, `matbeta`, `s2s_spec`, `benchmarklevel`, `bmindicator`, `wbm`,
`appendsvy`, `complex`, `pwsurvey`, `subarea`/`area` (two-fold), `seed`.

## Quick start (Python)

```python
import wbsae
wbsae.data_import(census_df, ["x1", "x2", "hhsize"], area="HID", uniqid="hhid", dataout="census.wbsae")
res = wbsae.sim_h3(survey_df, "Y", ["x1", "x2"], "HID", matin="census.wbsae", pwcensus="hhsize",
                   uniqid="hhid", mcrep=200, bsrep=200, aggids=[0], indicators=["fgt0", "fgt1"],
                   plines=[16.2], lny=True, seed=31916)
res.estimates        # MC BS Unit nHHLDs nIndividuals Mean avg_fgt0_16_2 ... mse_avg_fgt0_16_2 ...
```

## Quick start (R)

```r
library(wbsae)
sae_data_import(census_df, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = "census.wbsae")
res <- sae_sim_h3(survey_df, Y ~ x1 + x2, area = "HID", matin = "census.wbsae", pwcensus = "hhsize",
                  uniqid = "hhid", mcrep = 200, bsrep = 200, aggids = 0, indicators = c("fgt0", "fgt1"),
                  plines = 16.2, lny = TRUE, seed = 31916)
res$estimates
```

`Python/examples/example_do_file.py` and `R/examples/example_do_file.R` reproduce the package's
`Sae example do file.do` end to end.

## How the port was built and checked

Each Stata command and Mata routine was translated directly into R and Python, keeping the Stata
names and formulas, then rewritten in vectorised form. Three layers of tests keep the three versions
in line (details in `TESTING.md`):

* **Exact checks against Stata.** Model fits, transformations and indicators are compared with
  results saved from Stata 2.2.4 and must match to the displayed precision.
* **Simulations against Stata.** Because random numbers differ between languages, simulated estimates
  are compared with 20 Stata runs in distribution (no systematic shift, same spread).
* **R ↔ Python.** Both packages reproduce the same reference results and read each other's files.

## Differences from the Stata package (read before comparing numbers)

1. **Random numbers.** Python (`numpy` PCG64) and R (Mersenne-Twister) streams differ from Stata's, so
   simulated estimates and MSEs agree with Stata *in distribution*, not digit for digit. Estimation steps
   (OLS, H3, ELL, alpha model, GLS, EB parameters, REML, transforms, indicators) are deterministic and follow
   the Mata formulas exactly.
2. **File format.** Mata binary files are replaced by a portable `.wbsae` column store (8-byte magic, JSON header,
   float64 columns) readable column-by-column like `_fgetcoldata`. Re-import the census with `data_import`;
   ydumps keep the `_ByID _ID _WEIGHT _YHAT1.. addvars` layout. `data_export` writes .dta/.csv/.parquet (Py) or
   .dta/.csv/.rds (R).
3. **PovcPlugin DLL** is replaced by native indicator code (Gini included in every routine). `allmata` and
   `colprocess` are accepted but have no effect.
4. **`method()`** (invsym/luinv/cholinv…) is validated, but the per-area GLS matrices are inverted in closed form
   (Sherman–Morrison), which gives the same numbers faster.
5. **bcskew0 / lnskew0** roots are found to machine precision (Stata stops at |skewness| < 0.001), so lambda / k
   can differ in the 3rd–4th decimal.
6. **Benchmarking with several `aggids`.** The ratio is computed at the finest level ≤ `benchmarklevel` and
   applied level by level; Stata truncates every row's Unit by 10^level regardless of its own level. Identical
   for the documented `aggids(0)` use.
7. **Not ported:** Stata factor-variable syntax (`i.var`; create dummies first), legacy/unreachable Mata
   routines (`_s2sc_sim_cols`, `_s2sc_sim_break`, `_s2sc_inds_sim`, the `nolocation` path) and the empty
   `sae varselect / varcompare / exp` stubs.
8. **`sim auto`** (both languages) passes `new=TRUE` to the ELL-EB-bootstrap combination so it runs
   instead of stopping the loop.

## Authors

Minh Cong Nguyen (maintainer), Paul Andres Corral Rodas, Joao Pedro Azevedo, Qinghua Zhao,
Diana Carolina Garcia Rojas and Hoa Bao Nguyen, the World Bank.

The Stata `sae` package is by Minh Cong Nguyen, Paul Corral, Joao Pedro Azevedo and Qinghua Zhao.
