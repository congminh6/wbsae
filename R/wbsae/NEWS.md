# wbsae 1.0.0

* First CRAN release.
* R implementation of the World Bank 'sae' Stata package (version 2.2.4, Mata library
  `lsae_povmap` 0.6): ELL, CensusEB under Henderson III and ELL fits with heteroskedastic errors,
  survey weights and parametric bootstrap MSE, EB and CensusEB under one- and two-fold nested
  error models fitted by REML, zero-skewness Box-Cox and log-shift transformations,
  benchmarking, automatic model selection, and post-processing of saved simulations.
* Census and simulation files use the portable `.wbsae` format shared with the Python package
  `wbsae`.
* Model estimates are tested against reference results produced by Stata 19 with `sae` 2.2.4;
  simulations are tested against Stata in distribution.
