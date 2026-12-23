# Input handling: formulas, factor area identifiers and the session's random numbers.
pop_i <- make_population(n_obs = 2000)
svy_i <- make_survey(pop_i, frac = 0.2)
cen_i <- tempfile(fileext = ".wbsae")
sae_data_import(pop_i, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid", dataout = cen_i,
                verbose = FALSE)

test_that("a formula of variable names equals the character interface", {
  a <- sae_model_h3(svy_i, Y ~ x1 + x2, area = "HID")
  b <- sae_model_h3(svy_i, "Y", c("x1", "x2"), area = "HID")
  expect_equal(a$b_gls, b$b_gls)
})

test_that("formulas with transformations are refused instead of silently changed", {
  expect_error(sae_model_h3(svy_i, log(E_Y) ~ x1 + x2, area = "HID"), "variable name")
  expect_error(sae_model_h3(svy_i, Y ~ x1 + I(x2^2), area = "HID"), "variable names")
  expect_error(sae_model_h3(svy_i, Y ~ x1 * x2, area = "HID"), "variable names")
  expect_error(sae_model_h3(svy_i, Y ~ x1 + x2 - 1, area = "HID"), "constant")
  expect_error(sae_model_h3(svy_i, Y ~ ., area = "HID"), "not supported")
  expect_error(sae_model_reml(svy_i, log(E_Y) ~ x1 + x2, area = "HID"), "variable name")
})

test_that("a factor area gives the same results as the numeric one", {
  svf <- svy_i; svf$HID <- factor(svf$HID)
  expect_equal(sae_model_h3(svf, Y ~ x1 + x2, area = "HID")$fit$loc,
               sae_model_h3(svy_i, Y ~ x1 + x2, area = "HID")$fit$loc)
  expect_equal(sae_model_reml(svf, Y ~ x1 + x2, area = "HID")$eta,
               sae_model_reml(svy_i, Y ~ x1 + x2, area = "HID")$eta)
  run <- function(d) sae_sim_h3(d, Y ~ x1 + x2, area = "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize",
                                plinevar = "pvar", mcrep = 5, bsrep = 0, indicators = "fgt0", aggids = 0,
                                matin = cen_i)$estimates
  expect_equal(run(svf), run(svy_i))
  expect_equal(direct_indicators(svy_i$E_Y, svy_i$hhsize, factor(svy_i$HID), aggids = c(0, 2), plines = 16.5),
               direct_indicators(svy_i$E_Y, svy_i$hhsize, svy_i$HID, aggids = c(0, 2), plines = 16.5))
  svc <- svy_i; svc$HID <- paste0("A", svc$HID)
  expect_error(sae_model_h3(svc, Y ~ x1 + x2, area = "HID"), "must be numeric")
})

test_that("functions with a seed leave the session's random numbers alone", {
  set.seed(42); expected <- stats::runif(3)
  set.seed(42)
  r <- sae_sim_h3(svy_i, Y ~ x1 + x2, area = "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize",
                  plinevar = "pvar", mcrep = 5, bsrep = 2, indicators = "fgt0", aggids = 0, matin = cen_i)
  expect_identical(stats::runif(3), expected)
  set.seed(42); invisible(make_population(n_obs = 500)); expect_identical(stats::runif(3), expected)
  # results are still reproducible from the seed argument
  r2 <- sae_sim_h3(svy_i, Y ~ x1 + x2, area = "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize",
                   plinevar = "pvar", mcrep = 5, bsrep = 2, indicators = "fgt0", aggids = 0, matin = cen_i)
  expect_identical(r$estimates, r2$estimates)
})
