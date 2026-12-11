skip_if_no_fx()
# survey weights w come from Stata (svy_main.dta), as in the Python suite
sorted_svy <- SVY[order(SVY$HID, SVY$hhid), ]
arr <- function(d) {
  gc <- wbsae:::.group_codes(d$HID)
  list(y = d$Y, X = cbind(d$x1, d$x2, 1), w = d$w, codes = gc$codes, ids = gc$ids)
}

test_that("weighted OLS matches the literal Mata code for every vce", {
  a <- arr(sorted_svy)
  for (v in 0:3) {
    o <- wbsae:::.wols(a$y, a$X, a$w, a$codes, v)
    n <- naive_wols(a$y, a$X, a$w, panels(a$codes), v)
    expect_equal(o$b, n$b, tolerance = 1e-10)
    expect_equal(unname(o$V), unname(n$V), tolerance = 1e-8)
    expect_equal(o$mse, n$mse)
  }
})

test_that("Henderson III, GLS, EB and ELL sigma match the literal Mata code", {
  a <- arr(sorted_svy)
  o <- wbsae:::.wols(a$y, a$X, a$w, a$codes, 1)
  H <- wbsae:::.henderson3(a$y, a$X, a$w, a$codes, o$resid)
  N <- naive_henderson(a$y, a$X, a$w, o$resid, panels(a$codes))
  expect_equal(H$sigma2eps, N$s2e, tolerance = 1e-10)
  expect_equal(H$sigma2eta, N$s2u, tolerance = 1e-10)
  sige <- 0.03 + 0.06 * AUX$unif[seq_along(a$y)]      # Stata auxvec.dta, same vector as in Python
  g <- wbsae:::.gls_hh(a$y, a$X, a$w, sige, 0.02, a$codes)
  gn <- naive_gls(a$y, a$X, a$w, sige, 0.02, panels(a$codes))
  expect_equal(g$beta, gn$b, tolerance = 1e-9)
  expect_equal(unname(g$V), unname(gn$V), tolerance = 1e-7)
  res <- AUX$norm_a[seq_along(a$y)]
  e <- wbsae:::.eb_match(0.02, a$w, sige, a$codes, a$ids, res)
  expect_equal(unname(e$loc[, 2:3]), naive_ebmatch(0.02, a$w, sige, panels(a$codes), res), tolerance = 1e-10)
  s <- wbsae:::.ell_sigeta(o$resid, a$w, a$codes)
  expect_equal(c(s$s2, s$var), naive_ell_sigeta(o$resid, a$w, panels(a$codes)), tolerance = 1e-10)
})

test_that("first stage recovers the true parameters", {
  set.seed(21)
  D <- 400; n <- 60; area <- rep(seq_len(D), each = n)
  x1 <- as.numeric(runif(D * n) < 0.4); x2 <- rnorm(D * n)
  y <- 3 + 0.03 * x1 - 0.04 * x2 + rnorm(D, 0, 0.15)[area] + rnorm(D * n, 0, 0.25)
  pop <- data.frame(area = area, x1 = x1, x2 = x2, Y = y, w = runif(D * n, 0.5, 2))
  m <- sae_model_h3(pop, "Y", X2, "area", weights = "w")
  expect_equal(m$fit$sigma_eta2, 0.15^2, tolerance = 0.2)
  expect_equal(m$fit$sigma_eps2, 0.25^2, tolerance = 0.03)
  expect_equal(unname(m$b_gls["x2"]), -0.04, tolerance = 0.2)
  e <- sae_model_ell(pop, "Y", X2, "area", weights = "w")
  expect_equal(e$fit$sigma_eta2, 0.15^2, tolerance = 0.2)
  r <- sae_model_reml(pop, "Y", X2, "area")
  expect_equal(r$fit$sigma2_u, 0.15^2, tolerance = 0.2)
})

test_that("model variants, names and accessors", {
  m <- sae_model_h3(SVY, "Y", c("x2", "x1"), "HID", zvar = "x1", yhat = "x2", yhat2 = "x1", alfatest = "t")
  expect_equal(names(m$b_gls), c("x1", "x2", "_cons"))
  expect_equal(names(m$b_alpha), c("x1", "x2_yhat", "x1_yhat2", "_cons"))
  expect_equal(names(m$alfatest), c("t_alfa", "t_xb"))
  expect_equal(sum(!is.na(m$alfatest$t_alfa)), m$fit$ols$N)
  expect_true(all(c("rmse_alpha", "eta_var", "eps_var", "N_beta") %in% names(lmm_scalars(m))))
  e <- sae_model_ell(SVY, Y ~ x1 + x2, area = "HID")
  expect_true("var_eta_var" %in% names(lmm_scalars(e)))
  l <- sae_model_lmm(SVY, "Y", X2, "HID", varest = "ell")
  expect_equal(l$vce, "ell"); expect_equal(l$fit$ols$b, e$fit$ols$b)
  one <- sae_model_h3(SVY, "Y", X2, "HID", yhat = "_one")
  expect_equal(names(one$b_alpha), c("yhat", "_cons"))
  expect_equal(predict_xb(m, SVY[1:3, ]), as.vector(as.matrix(SVY[1:3, X2]) %*% m$b_gls[1:2] + m$b_gls[3]))
  expect_output(summary(m), "GLS model")
  expect_s3_class(coef_table(m, "alpha"), "data.frame")
})

test_that("model checks", {
  d <- SVY; d$hhid[1:2] <- d$hhid[1]; d$HID[1:2] <- d$HID[1]
  expect_error(sae_model_h3(d, "Y", X2, "HID", uniqid = "hhid"))
  expect_error(sae_model_lmm(SVY, "Y", "x1", "HID", varest = "foo"))
  expect_error(sae_model_h3(SVY, "Y", "x1", "HID", vce = "bogus"))
  expect_error(sae_model_h3(SVY, "Y", "x1", "HID", method = "qr"))
  d2 <- SVY; d2$x3 <- d2$x1 * 2
  d2 <- rbind(d2, transform(d2[1:2, ], HID = 99999))
  m <- sae_model_h3(d2, "Y", c("x1", "x3", "x2"), "HID")
  expect_equal(m$xvar, X2); expect_equal(m$prep$n_dropped_small, 2)
})

test_that("cluster bootstrap of the first stage", {
  m <- sae_model_h3(SVY, "Y", X2, "HID")
  set.seed(0)
  fits <- wbsae:::.bootstrap_fits(m$prep, "h3", 1L, TRUE, 4)
  expect_length(fits, 4)
  expect_false(isTRUE(all.equal(fits[[1]]$b_gls, fits[[2]]$b_gls)))
  d <- SVY; d$psu <- trunc(d$HID / 100)
  m2 <- sae_model_h3(d, "Y", X2, "HID", psu = "psu")
  expect_error(wbsae:::.bootstrap_fits(m2$prep, "h3", 1L, TRUE, 2), "higher level")
})

test_that("REML one-fold equals the dense likelihood and lme4", {
  m <- sae_model_reml(SVY, "Y", X2, "HID")
  expect_true(m$fit$converged)
  sub <- SVY[order(SVY$HID), ][1:400, ]
  Xs <- cbind(sub$x1, sub$x2, 1)
  gc <- wbsae:::.group_codes(sub$HID)
  f <- fit_nested(sub$Y, Xs, gc$codes)
  d <- dense_reml(sub$Y, Xs, sub$HID, NULL, f$sigma2_e, f$sigma2_u, 0)
  expect_equal(f$loglik, as.numeric(d$ll), tolerance = 1e-9)
  expect_equal(f$beta, d$b, tolerance = 1e-8)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(Y ~ x1 + x2 + (1 | HID), data = SVY, REML = TRUE)
  expect_equal(m$fit$sigma2_u, as.data.frame(lme4::VarCorr(l))$vcov[1], tolerance = 1e-4)
  expect_equal(m$fit$sigma2_e, stats::sigma(l)^2, tolerance = 1e-5)
  expect_gte(m$fit$loglik, as.numeric(stats::logLik(l)) - 1e-6)
  re <- lme4::ranef(l)$HID
  u <- unique(data.frame(HID = SVY$HID, eta = m$eta))
  expect_equal(u$eta, re[as.character(u$HID), 1], tolerance = 1e-5)
})

test_that("REML two-fold equals the dense likelihood, its optimum and BLUPs", {
  set.seed(9)
  area <- rep(1:8, each = 30); sub <- area * 100 + rep(rep(1:5, each = 6), 8)
  x <- rnorm(240)
  y <- 1 + 0.5 * x + rnorm(8, 0, 0.5)[area] + rnorm(40, 0, 0.3)[match(sub, unique(sub))] + rnorm(240, 0, 0.4)
  X <- cbind(x, 1)
  ac <- wbsae:::.group_codes(area)$codes; sc <- wbsae:::.group_codes(sub)$codes
  f <- fit_nested(y, X, ac, sc)
  d <- dense_reml(y, X, area, sub, f$sigma2_e, f$sigma2_u, f$sigma2_u2)
  expect_equal(f$loglik, as.numeric(d$ll), tolerance = 1e-9)
  expect_equal(f$beta, d$b, tolerance = 1e-8)
  par <- c(f$sigma2_e, f$sigma2_u, f$sigma2_u2)
  for (k in 1:3) { p2 <- par; p2[k] <- p2[k] * 1.05
    expect_lt(as.numeric(dense_reml(y, X, area, sub, p2[1], p2[2], p2[3])$ll), as.numeric(d$ll)) }
  Z1 <- outer(area, unique(area), "==") * 1; Z2 <- outer(sub, unique(sub), "==") * 1
  r <- solve(d$V, y - X %*% d$b)
  b <- wbsae:::.blups_twofold(y, X, f$beta, ac, sc, f$sigma2_u, f$sigma2_u2, f$sigma2_e)
  expect_equal(b$u1, as.vector(f$sigma2_u * t(Z1) %*% r), tolerance = 1e-8)
  expect_equal(b$u2, as.vector(f$sigma2_u2 * t(Z2) %*% r), tolerance = 1e-8)
})

test_that("sae_model_reml2", {
  m <- sae_model_reml2(SVY, "Y", X2, "HID", 2)
  expect_true(m$fit$twofold); expect_equal(m$n_areas, 40); expect_equal(m$n_subareas, 400)
  expect_false(anyNA(m$eta2))
  expect_error(sae_model_reml2(SVY, "Y", X2, "HID", 9))
  skip_if_not_installed("lme4")
  d <- SVY; d$A <- trunc(d$HID / 100)
  l <- lme4::lmer(Y ~ x1 + x2 + (1 | A) + (1 | A:HID), data = d, REML = TRUE)
  expect_gte(m$fit$loglik, as.numeric(stats::logLik(l)) - 1e-6)
  vc <- as.data.frame(lme4::VarCorr(l))
  expect_equal(m$fit$sigma2_u, vc$vcov[vc$grp == "A"], tolerance = 1e-3)
  expect_equal(m$fit$sigma2_u2, vc$vcov[vc$grp == "A:HID"], tolerance = 1e-3)
})

test_that("parameter draws and matbeta", {
  f <- tempfile(fileext = ".rds")
  m <- sae_model_ell(SVY, "Y", X2, "HID", ebest = FALSE, rep = 6, matbeta = f, seed = 1)
  p <- readRDS(f)
  expect_length(p, 6); expect_length(p[[1]]$b, 3)
  bs <- do.call(rbind, lapply(p, `[[`, "b"))
  expect_true(all(abs(colMeans(bs) - m$fit$b_gls) < 5 * max(sqrt(diag(m$fit$V_gls)))))
  h <- sae_model_h3(SVY, "Y", X2, "HID", zvar = "x1", rep = 3)
  expect_length(h$params, 3); expect_length(h$params[[1]]$a, 2)
  expect_error(sae_model_ell(SVY, "Y", X2, "HID", ebest = TRUE, rep = 2))
})
