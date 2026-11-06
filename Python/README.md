# wbsae

Unit-level small area estimation of poverty and inequality in Python: a port of the World Bank
Stata package `sae` (version 2.2.4).

`wbsae` implements

- the ELL (PovMap) method of Elbers, Lanjouw and Lanjouw (2003): `sim_lmm`, `sim_ell`;
- CensusEB under a Henderson III or ELL fit, with heteroskedastic errors, survey weights and
  parametric bootstrap MSE (Corral, Molina and Nguyen 2021): `sim_h3`, `sim_elleb`;
- EB and CensusEB under one-fold (Molina and Rao 2010) and two-fold (Marhuenda et al. 2017)
  nested error models fitted by REML: `sim_reml`, `sim_reml2`;
- zero-skewness Box-Cox and log-shift transformations, benchmarking, FGT, generalized entropy and
  Gini indicators, model selection (`model_auto`) and post-processing of saved simulations
  (`proc_indicators`, `proc_stats`).

Functions and options carry the names of the Stata commands (`sae sim h3` is `wbsae.sim_h3`),
census and simulation files use the `.wbsae` format shared with the R package `wbsae`, and results
are pandas data frames. On the same data, model estimates equal Stata's to every displayed digit;
simulated estimates differ by Monte Carlo error only.

## Installation

```bash
pip install wbsae              # dependencies: numpy, scipy, pandas
pip install "wbsae[parquet]"   # + pyarrow for .parquet files
```

From a source checkout: `pip install .` (add `.[test]` for the tests, `.[docs]` for the docs).

## Example

```python
import wbsae

pop = wbsae.make_population(n_obs=5000)       # synthetic census
svy = wbsae.make_survey(pop, frac=0.2)        # 20% sample in every area

cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID",
                        uniqid="hhid", dataout="census.wbsae")

m = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", weights="weights")
print(m.summary())

r = wbsae.sim_h3(svy, "Y", ["x1", "x2"], "HID", weights="weights", lny=True,
                 matin=cen, pwcensus="hhsize", uniqid="hhid", plinevar="pvar",
                 indicators=["fgt0", "fgt1"], aggids=[0, 2], mcrep=100, bsrep=100)
r.estimates.head()
```

## Documentation

Every function has a NumPy-style docstring (`help(wbsae.sim_h3)`). The HTML documentation, with
the API reference, a user guide and a Stata/R/Python syntax comparison, is built with
`sphinx-build -b html docs docs/_build/html`.

## Reference

Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the bootstraps.
*Journal of Statistical Computation and Simulation*, 91(16), 3304-3357.
https://doi.org/10.1080/00949655.2021.1926460

## License

GPL (>= 3).
