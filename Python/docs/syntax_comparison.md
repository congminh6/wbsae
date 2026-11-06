# Syntax comparison: Stata `sae` vs R and Python `wbsae`

The R and Python packages use the same command structure and **the same option names as Stata,
in lower case**. A Stata user can translate a command mechanically with the rules in §1. §2 maps
every command, §3 every option, and §4 gives the examples of the Stata article in all three languages.
The R and Python versions of §4 are the scripts used to validate the ports (`R/stata_tests`,
`Python/stata_tests`), so they are known to reproduce the Stata results (`validation/COMPARISON.md`).

## 1. Translation rules

| Stata element | Python | R |
|---|---|---|
| command `sae model h3` | function `wbsae.model_h3(...)` | function `sae_model_h3(...)` |
| data in memory | first argument: a pandas DataFrame | first argument: a data.frame |
| `depvar indepvars` | `"Y", ["x1", "x2"]` | `Y ~ x1 + x2`, or `"Y", c("x1", "x2")` |
| `[aw=w]` | `weights="w"` | `weights = "w"` |
| `if` / `in` | subset the DataFrame first: `svy[svy.urban == 1]` | subset first: `subset(svy, urban == 1)` |
| option with argument `area(HID)` | keyword `area="HID"` | argument `area = "HID"` |
| switch option `lny` | `lny=True` | `lny = TRUE` |
| numlist `aggids(0 2)` | list `aggids=[0, 2]` | vector `aggids = c(0, 2)` |
| varlist option `zvar(x1 x2)` | list `zvar=["x1", "x2"]` | vector `zvar = c("x1", "x2")` |
| abbreviations `eps()`, `pline()`, `ind()` | full names: `epsilon=`, `plines=`, `indicators=` | same |
| `tempfile census` + `matin(\`census')` | any path, e.g. `"census.wbsae"` | same |
| Mata census / ydump files | `.wbsae` files (shared by R and Python) | same |
| results left in memory (`sae sim`) | returned object: `res.estimates` (DataFrame) | `res$estimates` (data.frame) |
| `e(b_gls)`, `e(V_gls)`, … | `m.b_gls`, `m.V_gls`, `m.coef_table("gls")`, `m.scalars()` | `m$b_gls`, `m$V_gls`, `coef_table(m, "gls")`, `lmm_scalars(m)` |
| variables created in the data (`alfatest()`) | returned in `m.alfatest` | `m$alfatest` |
| `sum y, d` → `r(p25)` | `wbsae.stata_pctile(svy["y"], 25)` | `stata_pctile(svy$y, 25)` |
| `set seed` / `seed()` | `seed=` (same defaults as Stata) | `seed =` |
| Stata-style call | `wbsae.sae("sim", "h3", svy, "Y", ["x1"], "HID", ...)` | `sae("sim", "h3", svy, "Y", "x1", area = "HID", ...)` |

## 2. Commands

| Stata | Python `wbsae.` | R | Returns |
|---|---|---|---|
| `sae data import, datain() varlist() area() uniqid() dataout()` | `data_import(datain, varlist, area, uniqid, dataout)` | `sae_data_import(...)` | path of the `.wbsae` file |
| `sae data export, matasource() [datasave() numfiles() prefix() saveold]` | `data_export(matasource, ...)` | `sae_data_export(...)` | data frame(s) |
| `sae model lmm depvar indepvars, area() varest()` | `model_lmm(data, y, x, area, varest)` | `sae_model_lmm(...)` | `LMMResult` / `sae_lmm` |
| `sae model ell` / `sae model h3` | `model_ell`, `model_h3` | `sae_model_ell`, `sae_model_h3` | same |
| `sae model reml depvar indepvars, area()` | `model_reml(data, y, x, area)` | `sae_model_reml(...)` | `REMLResult` / `sae_reml` |
| `sae model reml2 depvar indepvars, subarea() area(#)` | `model_reml2(data, y, x, subarea, area)` | `sae_model_reml2(...)` | same |
| `sae model auto` | `model_auto` | `sae_model_auto` | selected model |
| `sae sim lmm` / `sae sim ell` | `sim_lmm`, `sim_ell` | `sae_sim_lmm`, `sae_sim_ell` | `SimResult` / `sae_sim` |
| `sae sim h3` / `sae sim elleb` | `sim_h3`, `sim_elleb` | `sae_sim_h3`, `sae_sim_elleb` | `EBResult` / `sae_eb` |
| `sae sim reml` / `sae sim reml2` | `sim_reml`, `sim_reml2` | `sae_sim_reml`, `sae_sim_reml2` | same |
| `sae sim auto` | `sim_auto` | `sae_sim_auto` | estimates |
| `sae proc indicator, matasource() aggids() ...` | `proc_indicators(matasource, aggids, ...)` | `sae_proc_indicators(...)` | estimates |
| `sae proc stats, matasource() aggids() ...` | `proc_stats(...)` | `sae_proc_stats(...)` | estimates |
| `bcskew0`, `lnskew0`, `lnskew0w` | `bcskew0(x)`, `lnskew0(x, weights)` | `bcskew0(x)`, `lnskew0(x, weights)` | transformed values, λ / k |

## 3. Options

All options keep their Stata names. The table lists them by command, with their R/Python type.

| Option | `model ell/h3/lmm` | `sim lmm/ell` | `sim h3/elleb` | `sim reml/reml2` | Python / R value |
|---|:-:|:-:|:-:|:-:|---|
| `area` | ✓ | ✓ | ✓ | ✓ (`reml2`: `subarea` + `area(#)`) | variable name; `reml2` `area` is a number of digits |
| `uniqid` | ✓ | ✓ | ✓ | ✓ | variable name |
| `[aw=]` → `weights` | ✓ | ✓ | ✓ | `pwsurvey` | variable name |
| `varest` | `lmm` | `lmm` | — | — | `"ell"` / `"h3"` |
| `zvar`, `yhat`, `yhat2` | ✓ | ✓ | ✓ | — | list / vector of names (`yhat`/`yhat2` also accept `"_one"`) |
| `alfatest` | ✓ | — | — | — | prefix for the returned variables |
| `vce` | ✓ | ✓ | — | — | `"ell"`, `"robust"`, `"cluster"`, `"none"` |
| `method` | ✓ | ✓ | ✓ | — | `"invsym"`, `"cholinv"`, `"luinv"`, … |
| `matin` | — | ✓ | ✓ | ✓ | path of a `.wbsae` census |
| `pwcensus` | — | ✓ | ✓ | ✓ | census variable name |
| `rep` | — | ✓ | — | — | integer |
| `mcrep`, `bsrep` | — | — | ✓ | ✓ | integers |
| `eta`, `epsilon` (`eps`) | — | ✓ | — | — | `"normal"` / `"nonnormal"` |
| `bootstrap`, `ebest`, `psu` | — | ✓ | — | — | switch / switch / name |
| `lny` | — | ✓ | ✓ | ✓ | switch |
| `bcox`, `lnskew` | — | — | ✓ | ✓ | switch |
| `lnskew_w` | — | — | ✓ | — | switch |
| `plines` (`pline`) | — | ✓ | ✓ | ✓ | list / vector of numbers |
| `plinevar` | — | ✓ | ✓ | ✓ | census variable name |
| `indicators` (`ind`) | — | ✓ | ✓ | ✓ | `fgt0 fgt1 fgt2 ge0 ge1 ge2 gini` (string or list) |
| `aggids` | — | ✓ | ✓ | ✓ | list / vector of integers |
| `seed` | — | ✓ | ✓ | ✓ | integer (defaults 123456789 / 3498743 / 12345) |
| `ydump`, `addvars` | — | ✓ | ✓ (`ydump`, `addvars`) | — | path / names |
| `ydumpdta`, `numfiles`, `prefix`, `saveold`, `results` | — | ✓ | — | — | as in Stata |
| `s2s_spec` | — | — | ✓ | — | switch |
| `benchmarklevel`, `bmindicator`, `wbm` | — | — | ✓ | — | number / `"FGT0"`, `"MEAN"` / name |
| `appendsvy`, `complex` | — | — | — | ✓ | switch |
| `allmata`, `colprocess` | — | ✓ | — | — | accepted, no effect |
| `new` | ✓ | ✓ | — | — | switch (`sim_ell` uses `new=True`) |

## 4. The examples of the Stata article in Stata, Python and R

Data: `survey.dta` and `census.dta` from `1.create_data.do`. Python and R start with:

```python
import pandas as pd, wbsae
svy = pd.read_stata("survey.dta", convert_categoricals=False)
X = ["x1", "x2"]
```

```r
library(wbsae)
svy <- as.data.frame(haven::zap_labels(haven::read_dta("survey.dta")))
X <- c("x1", "x2")
```

### 4.1 First-stage models

| Stata | Python | R |
|---|---|---|
| `sae model ell Y x1 x2, area(HID)` | `wbsae.model_ell(svy, "Y", X, "HID")` | `sae_model_ell(svy, "Y", X, "HID")` |
| `sae model ell Y x1 x2, area(HID) zvar(x1) alfatest(het)` | `wbsae.model_ell(svy, "Y", X, "HID", zvar=["x1"], alfatest="het")` | `sae_model_ell(svy, "Y", X, "HID", zvar = "x1", alfatest = "het")` |
| `sae model ell Y x1 x2, area(HID) yhat(x1)` | `wbsae.model_ell(svy, "Y", X, "HID", yhat=["x1"])` | `sae_model_ell(svy, "Y", X, "HID", yhat = "x1")` |
| `sae model ell Y x1 x2, area(HID) yhat2(x1)` | `wbsae.model_ell(svy, "Y", X, "HID", yhat2=["x1"])` | `sae_model_ell(svy, "Y", X, "HID", yhat2 = "x1")` |
| `sae model h3 Y x1 x2, area(HID)` | `wbsae.model_h3(svy, "Y", X, "HID")` | `sae_model_h3(svy, "Y", X, "HID")` |
| `sae model h3 Y x1 x2, area(HID) method(cholinv)` | `wbsae.model_h3(svy, "Y", X, "HID", method="cholinv")` | `sae_model_h3(svy, "Y", X, "HID", method = "cholinv")` |
| `sae model reml Y x1 x2, area(HID)` | `wbsae.model_reml(svy, "Y", X, "HID")` | `sae_model_reml(svy, "Y", X, "HID")` |
| `sae model reml2 Y x1 x2, subarea(HID) area(2)` | `wbsae.model_reml2(svy, "Y", X, "HID", 2)` | `sae_model_reml2(svy, "Y", X, "HID", 2)` |

With `alfatest(het)`, Stata adds `het_alfa` and `het_xb` to the data. The ports return them in
`m.alfatest` / `m$alfatest`.

### 4.2 Importing the census

```stata
tempfile census_mata
sae data import, datain("census.dta") varlist(x1 x2 hhsize pvar) area(HID) uniqid(hhid) dataout(`census_mata')
```

```python
cen = wbsae.data_import("census.dta", ["x1", "x2", "hhsize", "pvar"], "HID", "hhid", "census.wbsae")
```

```r
cen <- sae_data_import("census.dta", c("x1", "x2", "hhsize", "pvar"), "HID", "hhid", "census.wbsae")
```

### 4.3 ELL

```stata
sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(normal) eps(normal) lny uniqid(hhid) ///
    pwcensus(hhsize) plinevar(pvar) rep(100) indicators(fgt0) aggids(0) matin(`census_mata')
```

```python
r = wbsae.sim_ell(svy, "Y", X, "HID", weights="hhweight", eta="normal", epsilon="normal", lny=True,
                  uniqid="hhid", pwcensus="hhsize", plinevar="pvar", rep=100, indicators="fgt0",
                  aggids=[0], matin=cen)
```

```r
r <- sae_sim_ell(svy, "Y", X, "HID", weights = "hhweight", eta = "normal", epsilon = "normal", lny = TRUE,
                 uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar", rep = 100, indicators = "fgt0",
                 aggids = 0, matin = cen)
```

Non-normal errors, two poverty lines, national and area level, with the simulated vectors saved:

```stata
sum E_Y, d
local pline25 = r(p25)
local pline75 = r(p75)
tempfile thedump
sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(nonnormal) eps(nonnormal) lny uniqid(hhid) ///
    pwcensus(hhsize) pline(`pline25' `pline75') rep(100) indicators(fgt0) aggids(0 5) ///
    matin(`census_mata') allmata ydump(`thedump')
sae data export, matasource(`thedump')
```

```python
p25, p75 = wbsae.stata_pctile(svy["E_Y"], 25), wbsae.stata_pctile(svy["E_Y"], 75)
r = wbsae.sim_ell(svy, "Y", X, "HID", weights="hhweight", eta="nonnormal", epsilon="nonnormal",
                  lny=True, uniqid="hhid", pwcensus="hhsize", plines=[p25, p75], rep=100,
                  indicators="fgt0", aggids=[0, 5], matin=cen, ydump="thedump.wbsae")
ydump = wbsae.data_export("thedump.wbsae")
```

```r
p25 <- stata_pctile(svy$E_Y, 25); p75 <- stata_pctile(svy$E_Y, 75)
r <- sae_sim_ell(svy, "Y", X, "HID", weights = "hhweight", eta = "nonnormal", epsilon = "nonnormal",
                 lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plines = c(p25, p75), rep = 100,
                 indicators = "fgt0", aggids = c(0, 5), matin = cen, ydump = "thedump.wbsae")
ydump <- sae_data_export("thedump.wbsae")
```

### 4.4 H3 CensusEB

```stata
sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
    mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata')
sae sim h3 E_Y x1 x2 [aw=hhweight], area(HID) zvar(x2) lnskew_w uniqid(hhid) pwcensus(hhsize) ///
    plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata')
sae sim h3 E_Y x1 x2 [aw=hhweight], area(HID) zvar(x2) bcox uniqid(hhid) pwcensus(hhsize) ///
    plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata')
```

```python
C = dict(uniqid="hhid", pwcensus="hhsize", plinevar="pvar", mcrep=100, bsrep=100,
         indicators="fgt0", aggids=[0], matin=cen)
r1 = wbsae.sim_h3(svy, "Y", X, "HID", lny=True, **C)
r2 = wbsae.sim_h3(svy, "E_Y", X, "HID", weights="hhweight", zvar=["x2"], lnskew_w=True, **C)
r3 = wbsae.sim_h3(svy, "E_Y", X, "HID", weights="hhweight", zvar=["x2"], bcox=True, **C)
```

```r
r1 <- sae_sim_h3(svy, "Y", X, "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
                 mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0, matin = cen)
r2 <- sae_sim_h3(svy, "E_Y", X, "HID", weights = "hhweight", zvar = "x2", lnskew_w = TRUE, uniqid = "hhid",
                 pwcensus = "hhsize", plinevar = "pvar", mcrep = 100, bsrep = 100, indicators = "fgt0",
                 aggids = 0, matin = cen)
r3 <- sae_sim_h3(svy, "E_Y", X, "HID", weights = "hhweight", zvar = "x2", bcox = TRUE, uniqid = "hhid",
                 pwcensus = "hhsize", plinevar = "pvar", mcrep = 100, bsrep = 100, indicators = "fgt0",
                 aggids = 0, matin = cen)
```

### 4.5 REML EB (one-fold) and two-fold CensusEB

```stata
sum E_Y [aw=hhweight], d
local pline25 = r(p25)
local pline75 = r(p75)
sae sim reml Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) pline(`pline25' `pline75') ///
    mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata') appendsvy
sae sim reml2 Y x1 x2, subarea(HID) area(2) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
    mcrep(100) bsrep(100) indicators(fgt0) aggids(0 2) matin(`census_mata')
```

```python
w25 = wbsae.stata_pctile(svy["E_Y"], 25, svy["hhweight"])
w75 = wbsae.stata_pctile(svy["E_Y"], 75, svy["hhweight"])
eb = wbsae.sim_reml(svy, "Y", X, "HID", lny=True, uniqid="hhid", pwcensus="hhsize", plines=[w25, w75],
                    mcrep=100, bsrep=100, indicators="fgt0", aggids=[0], matin=cen, appendsvy=True)
eb2 = wbsae.sim_reml2(svy, "Y", X, "HID", 2, lny=True, uniqid="hhid", pwcensus="hhsize", plinevar="pvar",
                      mcrep=100, bsrep=100, indicators="fgt0", aggids=[0, 2], matin=cen)
```

```r
w25 <- stata_pctile(svy$E_Y, 25, svy$hhweight); w75 <- stata_pctile(svy$E_Y, 75, svy$hhweight)
eb  <- sae_sim_reml(svy, "Y", X, "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plines = c(w25, w75),
                    mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0, matin = cen, appendsvy = TRUE)
eb2 <- sae_sim_reml2(svy, "Y", X, "HID", 2, lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
                     mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = c(0, 2), matin = cen)
```

### 4.6 Reading the results

| Stata (after `sae sim`) | Python | R |
|---|---|---|
| `list in 1/10` | `r1.estimates.head(10)` | `head(r1$estimates, 10)` |
| `gen cv = sqrt(mse_avg_fgt0_pvar)/avg_fgt0_pvar` | `e = r1.estimates.copy(); e["cv"] = e.mse_avg_fgt0_pvar**0.5 / e.avg_fgt0_pvar` | `e <- r1$estimates; e$cv <- sqrt(e$mse_avg_fgt0_pvar) / e$avg_fgt0_pvar` |
| `save results.dta` | `r1.estimates.to_stata("results.dta")` | `haven::write_dta(r1$estimates, "results.dta")` |
| model shown in the log | `print(r1.model.summary())` | `summary(r1$model)` |
| `r(lambda)` / `r(gamma)` of the transform | `r3.transform.lam` | `r3$transform$lam` |

The output columns have the same names as in Stata (`MC BS Unit nHHLDs nIndividuals Mean
avg_fgt0_pvar mse_Mean mse_avg_fgt0_pvar`, and `StdErr se_*` for ELL). The exceptions are ELL
columns that Stata's plug-in writes in upper case (`avg_FGT0_pvar`), which are lower case in the ports, and the
diagnostic columns of the plug-in (`nDroppedHHLD`, `YTrimed`, `Min_Y`, `Max_Y`), which are not
produced.
