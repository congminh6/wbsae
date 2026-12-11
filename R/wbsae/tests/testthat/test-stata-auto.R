skip_if_no_fx()
# `sae model auto`: its selection steps against Stata (see Python/tests/test_stata_auto.py).
# sae 2.2.4 does not ship sae_model_auto.ado and the GitHub version stops with a Mata error, so the
# command as a whole has no Stata reference; make_test_fixtures.do records the VIFs of _f_vif_mata
# and the variables kept by `stepwise, pr(): regress [aw=]`.

AUTOX <- c("x1", "x2", "z1", "x9", "x1z", "x2z", "x12")
auto_data <- function() {
  d <- SSVY
  d$x1z <- d$x1 * d$z1; d$x2z <- d$x2 * d$z1; d$x12 <- d$x1 * d$x2
  d
}
exp_auto <- function() fx_read("expected_auto")

test_that("vif() matches Stata's _f_vif_mata", {
  d <- auto_data(); e <- exp_auto()
  st <- e$value[match(paste0("vif:", AUTOX), e$name)]
  expect_equal(vif(as.matrix(d[AUTOX]), d$w), st, tolerance = 1e-9)
})

test_that("stepwise selection matches Stata's stepwise, pr(): regress [aw=]", {
  d <- auto_data(); e <- exp_auto()
  for (pr in c("0.05", "0.3")) {
    kept <- wbsae:::.select_stepwise(d, "Y", AUTOX, d$w, as.numeric(pr))
    stata <- setdiff(strsplit(trimws(e$text[e$name == paste0("stepwise:", pr)]), " +")[[1]], "_cons")
    expect_setequal(kept, stata)
  }
})
