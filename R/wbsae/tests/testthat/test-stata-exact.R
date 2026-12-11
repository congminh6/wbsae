skip_if_no_fx()
# Exact comparisons with Stata. The reference numbers were produced by the Stata `sae` package
# itself (Stata/fixtures/make_test_fixtures.do) on the same data these tests read. Only
# deterministic quantities are compared here; simulations are in test-stata-stat.R.
# The cases and tolerances mirror Python/tests/test_stata_exact.py.

LMM_CASES <- list(
  h3_basic       = list(fun = "sae_model_h3", kw = list()),
  h3_w_alpha     = list(fun = "sae_model_h3", kw = list(weights = "w", zvar = "z1", yhat = "x1", yhat2 = "x2")),
  ell_basic      = list(fun = "sae_model_ell", kw = list()),
  ell_w_alpha    = list(fun = "sae_model_ell", kw = list(weights = "w", zvar = "z1")),
  h3_vce_none    = list(fun = "sae_model_h3", kw = list(weights = "w", vce = "none")),
  h3_vce_robust  = list(fun = "sae_model_h3", kw = list(weights = "w", vce = "robust")),
  h3_vce_cluster = list(fun = "sae_model_h3", kw = list(weights = "w", vce = "cluster")),
  h3_vce_ell     = list(fun = "sae_model_h3", kw = list(weights = "w", vce = "ell")),
  main_h3        = list(fun = "sae_model_h3", kw = list()),
  main_ell       = list(fun = "sae_model_ell", kw = list()),
  main_h3_alpha  = list(fun = "sae_model_h3", kw = list(zvar = "x1"))
)
REML_CASES <- c("reml", "reml2")

test_that("every Stata case is tested", {
  expect_setequal(fx_read("cases")$caseid, c(names(LMM_CASES), REML_CASES))
})

for (case in names(LMM_CASES)) {
  test_that(paste("first stage matches Stata:", case), {
    st <- stata_e(case)
    spec <- LMM_CASES[[case]]
    m <- do.call(spec$fun, c(list(fx_read(st$data), "Y", X2, "HID"), spec$kw))
    f <- m$fit
    expect_equal(bare(st_colnames(st, "b_gls")), c(X2, "_cons"), info = st$cmd)
    expect_equal(unname(f$b_gls), as.vector(st_matrix(st, "b_gls")), tolerance = TOL$lmm, info = st$cmd)
    expect_equal(unname(f$V_gls), st_matrix(st, "V_gls"), tolerance = TOL$lmm_V, info = st$cmd)
    expect_equal(unname(f$ols$b), as.vector(st_matrix(st, "b_beta")), tolerance = TOL$lmm, info = st$cmd)
    expect_equal(unname(f$ols$V), st_matrix(st, "V_beta"), tolerance = TOL$lmm_V, info = st$cmd)
    if ("b_alpha" %in% st_matrices(st)) {
      expect_false(is.null(f$alpha), info = st$cmd)
      expect_equal(unname(f$alpha$b), as.vector(st_matrix(st, "b_alpha")), tolerance = TOL$lmm, info = st$cmd)
      expect_equal(unname(f$alpha$V), st_matrix(st, "V_alpha"), tolerance = TOL$lmm_V, info = st$cmd)
    } else {
      expect_null(f$alpha)
    }
    ours <- lmm_scalars(m)
    stata <- st_scalars(st)
    common <- intersect(names(ours), names(stata))
    expect_true(all(c("eta_var", "eps_var", "r2_beta", "F_beta", "rmse_beta") %in% common), info = st$cmd)
    for (k in common) expect_equal(ours[[k]], stata[[k]], tolerance = TOL$lmm, info = paste(k, st$cmd))
  })
}

lns <- function(st, eq) exp(2 * st_coef(st, eq, "_cons"))

test_that("REML one-fold matches xtmixed", {
  st <- stata_e("reml")
  r <- sae_model_reml(fx_read("svy_small"), "Y", X2, "HID")
  expect_equal(unname(r$fit$beta), sapply(c(X2, "_cons"), function(v) st_coef(st, "Y", v), USE.NAMES = FALSE),
               tolerance = TOL$reml_beta)
  expect_equal(r$fit$sigma2_u, lns(st, "lns1_1_1"), tolerance = TOL$reml_var)
  expect_equal(r$fit$sigma2_e, lns(st, "lnsig_e"), tolerance = TOL$reml_var)
  expect_equal(r$fit$loglik, st_scalars(st)$ll, tolerance = TOL$reml_ll)
})

test_that("REML two-fold matches xtmixed", {
  st <- stata_e("reml2")
  r <- sae_model_reml2(fx_read("svy_small"), "Y", X2, "HID", 2)
  expect_equal(unname(r$fit$beta), sapply(c(X2, "_cons"), function(v) st_coef(st, "Y", v), USE.NAMES = FALSE),
               tolerance = TOL$reml_beta)
  # xtmixed: lns1_1_1 = outer level (AREA2 = int(HID/100)), lns2_1_1 = HID
  expect_equal(r$fit$sigma2_u, lns(st, "lns1_1_1"), tolerance = TOL$reml_var)
  expect_equal(r$fit$sigma2_u2, lns(st, "lns2_1_1"), tolerance = TOL$reml_var)
  expect_equal(r$fit$sigma2_e, lns(st, "lnsig_e"), tolerance = TOL$reml_var)
  expect_equal(r$fit$loglik, st_scalars(st)$ll, tolerance = TOL$reml_ll)
})

for (data in c("svy_small", "svy_main")) {
  test_that(paste("zero-skewness transforms against Stata:", data), {
    t <- fx_transforms()
    d <- fx_read(data)
    y <- d$E_Y; w <- d$w
    g <- function(n) t[[paste0(data, ":", n)]]
    # (a) exact: our transform + skewness at Stata's parameter = Stata's skewness
    expect_equal(wskew(boxcox(y, g("bcskew0_lambda"))), g("bcskew0_skewness"), tolerance = TOL$skew)
    expect_equal(wskew(log(y - g("lnskew0_k"))), g("lnskew0_skewness"), tolerance = TOL$skew)
    expect_equal(wskew(log(y - g("lnskew0w_k")), w), g("lnskew0w_skewness"), tolerance = TOL$skew)
    # (b) Stata stops inside |skewness| < 0.001; we solve the root exactly, close to Stata's
    for (s in c("bcskew0", "lnskew0", "lnskew0w")) expect_lt(abs(g(paste0(s, "_skewness"))), 1e-3)
    b <- bcskew0(y); l <- lnskew0(y); lw <- lnskew0(y, w)
    tp <- TOL$transform_param
    expect_lt(abs(b$lambda - g("bcskew0_lambda")), tp * max(1, abs(g("bcskew0_lambda"))))
    expect_lt(abs(l$gamma - g("lnskew0_k")), tp * max(1, abs(g("lnskew0_k"))))
    expect_lt(abs(lw$gamma - g("lnskew0w_k")), tp * max(1, abs(g("lnskew0w_k"))))
  })
}

PLINES <- c(16, 24)
stata_ydump <- function() write_wbsae_from_dta(fx_read("ydump_ell_small"), tempfile(fileext = ".wbsae"))

test_that("sae proc indicator on Stata's own simulated welfare", {
  ours <- sae_proc_indicators(stata_ydump(), aggids = c(0, 2), indicators = "fgt0 fgt1 fgt2 ge0 ge1 ge2 gini",
                              plines = PLINES)
  matched <- expect_indicator_tables_equal(fx_read("proc_ind_small"), ours)
  expect_true(all(c("Mean", "avg_gini", "avg_ge0") %in% matched))
})

test_that("Stata's sae sim ell table equals our indicator code on the same vectors", {
  ours <- sae_proc_indicators(stata_ydump(), aggids = c(0, 2), indicators = "fgt0 fgt1 fgt2", plines = PLINES)
  matched <- expect_indicator_tables_equal(fx_read("sim_ell_small"), ours)
  expect_gte(length(matched), 4)
})
