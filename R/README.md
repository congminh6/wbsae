# wbsae (R)

R port of the World Bank `sae` Stata package for unit-level small area estimation of poverty
(ELL, Henderson III CensusEB, REML EB one-/two-fold, bootstrap MSE, benchmarking, FGT/GE/Gini).

```r
# from this folder
install.packages(c("jsonlite", "testthat", "lme4", "haven"))   # jsonlite required; others for tests / .dta
system("R CMD INSTALL wbsae")          # or devtools::install("wbsae")
devtools::test("wbsae")                # 408 expectations (also run by R CMD check)
source("examples/example_do_file.R")
```

Functions accept either `y = "Y", x = c("x1", "x2")` or a formula `Y ~ x1 + x2`. Help pages: `?sae_sim_h3`,
`?sae_sim_reml`, `?fit_lmm`, … Package sources: `wbsae/R/`, tests: `wbsae/tests/testthat/`
(including `test-crosslang.R`, which checks the R results against numbers produced by the Python port).
See `../README.md` for the command map and the differences from Stata.
