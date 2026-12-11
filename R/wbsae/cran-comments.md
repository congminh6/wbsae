## Submission

This is a new submission.

## Test environments

* local Windows Server 2022, R 4.6.0 (`R CMD check --as-cran --no-manual`)
* TODO before submitting: win-builder (R devel) and the GitHub Actions matrix in
  `.github/workflows/r.yml` (Linux, Windows, macOS; R release, devel, oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

## Notes for the reviewer

* 'Stata' and 'sae' in the Description refer to the commercial statistical software and the
  World Bank's 'sae' package for it, of which this package is an R implementation.
* The tests compare the package with reference results produced by 'Stata'. Those reference
  files are stored under `tests/testthat/fixtures/` and read with 'haven' (Suggests); without
  'haven' the comparison tests are skipped. The tests run in about 15 seconds.
