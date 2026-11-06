# Cross-language regression tests: the deterministic outputs below were produced by the Python
# port (Python/tests/fixtures/make_fixtures.py) on the same data; the R port must agree.

fx <- function(f) testthat::test_path("fixtures", f)
exp <- jsonlite::fromJSON(fx("expected.json"))
svy <- utils::read.csv(fx("survey.csv"))
X <- c("x1", "x2")
mat <- function(v) matrix(v, nrow = sqrt(length(v)), byrow = TRUE)

test_that("H3 first stage with weights and alpha model matches Python", {
  m <- sae_model_h3(svy, "Y", X, "HID", weights = "w", zvar = "z1", yhat = "x1", yhat2 = "x2")
  e <- exp$h3
  expect_equal(unname(m$fit$b_gls), e$b_gls, tolerance = 1e-9)
  expect_equal(unname(m$fit$V_gls), mat(e$V_gls), tolerance = 1e-8)
  expect_equal(unname(m$fit$ols$b), e$b_ols, tolerance = 1e-10)
  expect_equal(unname(m$fit$ols$V), mat(e$V_ols), tolerance = 1e-9)
  expect_equal(unname(m$fit$alpha$b), e$b_alpha, tolerance = 1e-8)
  expect_equal(unname(m$fit$alpha$V), mat(e$V_alpha), tolerance = 1e-8)
  expect_equal(m$fit$sigma_eta2, e$s2u, tolerance = 1e-10)
  expect_equal(m$fit$sigma_eps2, e$s2e, tolerance = 1e-10)
  expect_equal(m$fit$maxA, e$maxA, tolerance = 1e-10)
  expect_equal(m$fit$varr, e$varr, tolerance = 1e-10)
  expect_equal(as.vector(t(m$fit$loc)), e$loc, tolerance = 1e-8)
  expect_equal(m$fit$ols$r2, e$r2, tolerance = 1e-10)
  expect_equal(m$fit$ols$F, e$F, tolerance = 1e-9)
  expect_equal(m$fit$sige2[1:10], e$sige2_head, tolerance = 1e-9)
})

test_that("ELL first stage matches Python", {
  m <- sae_model_ell(svy, "Y", X, "HID", weights = "w", zvar = "z1")
  expect_equal(unname(m$fit$b_gls), exp$ell$b_gls, tolerance = 1e-9)
  expect_equal(unname(m$fit$V_gls), mat(exp$ell$V_gls), tolerance = 1e-8)
  expect_equal(m$fit$sigma_eta2, exp$ell$s2u, tolerance = 1e-10)
  expect_equal(m$fit$var_sigma_eta2, exp$ell$var_s2u, tolerance = 1e-10)
  expect_equal(m$fit$sigma_eps2, exp$ell$s2e, tolerance = 1e-10)
  expect_equal(unname(m$fit$alpha$b), exp$ell$b_alpha, tolerance = 1e-8)
})

test_that("all OLS vce options match Python", {
  for (v in c("none", "robust", "cluster", "ell")) {
    m <- sae_model_h3(svy, "Y", X, "HID", weights = "w", vce = v)
    expect_equal(unname(m$fit$ols$V), mat(exp[[paste0("vce_", v)]]), tolerance = 1e-9, info = v)
  }
  m <- sae_model_h3(svy, "Y", X, "HID", ebest = FALSE)
  expect_equal(as.vector(t(m$fit$loc)), exp$h3_noebest_loc, tolerance = 1e-9)
})

test_that("REML one- and two-fold match Python", {
  r <- sae_model_reml(svy, "Y", X, "HID")
  expect_equal(unname(r$fit$beta), exp$reml$beta, tolerance = 1e-6)
  expect_equal(r$fit$sigma2_u, exp$reml$s2u, tolerance = 1e-5)
  expect_equal(r$fit$sigma2_e, exp$reml$s2e, tolerance = 1e-6)
  expect_equal(r$fit$loglik, exp$reml$ll, tolerance = 1e-9)
  r2 <- sae_model_reml2(svy, "Y", X, "HID", 2)
  expect_equal(unname(r2$fit$beta), exp$reml2$beta, tolerance = 1e-6)
  expect_equal(c(r2$fit$sigma2_u, r2$fit$sigma2_u2, r2$fit$sigma2_e), c(exp$reml2$s1, exp$reml2$s2, exp$reml2$se),
               tolerance = 1e-4)
  expect_equal(r2$fit$loglik, exp$reml2$ll, tolerance = 1e-9)
})

test_that("zero-skewness transforms match Python", {
  expect_equal(bcskew0(svy$E_Y)$lambda, exp$transforms$bc_lambda, tolerance = 1e-8)
  expect_equal(lnskew0(svy$E_Y)$gamma, exp$transforms$ln_gamma, tolerance = 1e-8)
  expect_equal(lnskew0(svy$E_Y, svy$w)$gamma, exp$transforms$lnw_gamma, tolerance = 1e-8)
})

test_that("R reads files written by Python and processes them identically", {
  f <- sae_file(fx("census.wbsae"))
  expect_equal(f$columns, c("HID", "hhid", "hhsize", "pvar", "x1", "x2", "z1"))
  expect_false(is.unsorted(sae_col(f, "HID")))
  p <- sae_proc_indicators(fx("ydump.wbsae"), aggids = c(0, 1, 4), indicators = "fgt0 fgt1 fgt2 ge0 ge1 ge2 gini",
                           plines = 9)
  expect_equal(names(p), names(exp$proc_ind))
  for (cc in names(p)) expect_equal(p[[cc]], as.numeric(exp$proc_ind[[cc]]), tolerance = 1e-10, info = cc)
  s <- sae_proc_stats(fx("ydump.wbsae"), aggids = c(0, 4), plinevar = "pl", catvar = "cat", contvar = "_WEIGHT")
  expect_equal(names(s), names(exp$proc_stats))
  for (cc in names(s)) {
    ev <- exp$proc_stats[[cc]]
    ev[is.na(ev)] <- NA
    expect_equal(s[[cc]], as.numeric(ev), tolerance = 1e-10, info = cc)
  }
})

test_that("Python can read files written by R (same format)", {
  tmp <- tempfile(fileext = ".wbsae")
  sae_data_import(svy, c("x1", "x2"), "HID", "hhid", tmp, verbose = FALSE)
  raw <- readBin(tmp, "raw", 8)
  expect_identical(rawToChar(raw), "WBSAE01\n")
  f <- sae_file(tmp)
  expect_equal(f$columns, c("HID", "hhid", "x1", "x2"))
})
