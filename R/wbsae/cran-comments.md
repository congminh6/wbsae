## Submission

This is a new submission.

## Test environments

* local Windows Server 2022, R 4.6.0 (`R CMD check --as-cran`, including the PDF manual)
* win-builder: R-devel (2026-12-10 r91053 ucrt)
* GitHub Actions: Ubuntu (R release, devel, oldrel-1 and 4.1), Windows and macOS (R release)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

  Possibly misspelled words in DESCRIPTION: Elbers, Gini, Lanjouw, Marhuenda, Rao, Thorbecke,
  et al, heteroskedastic. These are author names (Elbers, Lanjouw and Lanjouw; Molina and Rao;
  Marhuenda et al.; Foster, Greer and Thorbecke), the Gini index and a standard statistical
  term; all are spelled correctly.

## Notes for the reviewer

* 'Stata' and 'sae' in the Description refer to the commercial statistical software and the
  World Bank's 'sae' package for it, of which this package is an R implementation.
* The tests compare the package with reference results produced by 'Stata'. Those reference
  files are stored under `tests/testthat/fixtures/` and read with 'haven' (Suggests); without
  'haven' the comparison tests are skipped. The tests run in about 15 seconds.
