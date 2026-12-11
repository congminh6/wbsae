skip_if_no_fx()
true_fgt0 <- function(pop, pl, level) tapply(pop$E_Y <= pl, trunc(pop$HID / 10^level), mean)
sfx <- function(pl) pline_name(pl)

test_that("ELL parametric simulation", {
  r <- sae_sim_ell(SVY, "Y", X2, "HID", matin = CEN, pwcensus = "hhsize", uniqid = "hhid", rep = 8, aggids = c(0, 4),
                   indicators = "fgt0 fgt1 ge0 gini", plines = PL, lny = TRUE, seed = 1)
  e <- r$estimates
  expect_equal(names(e)[1:5], c("nSim", "Unit", "nHHLDs", "nIndividuals", "Mean"))
  for (cc in c(paste0("avg_fgt0", sfx(PL)), paste0("avg_fgt1", sfx(PL)), "avg_ge0", "avg_gini", "StdErr",
               paste0("se_fgt0", sfx(PL)), "se_gini")) expect_true(cc %in% names(e))
  expect_true(all(e$nSim == 8)); expect_equal(nrow(e), 401)
  expect_equal(e$nIndividuals[e$Unit == 0], 20000)
  expect_true(all(e[[paste0("se_fgt0", sfx(PL))]] > 0))
})

test_that("ELL simulation options", {
  opts <- list(list(bootstrap = TRUE), list(bootstrap = TRUE, eta = "nonnormal", epsilon = "nonnormal"),
               list(bootstrap = FALSE, eta = "nonnormal", epsilon = "nonnormal"),
               list(bootstrap = TRUE, ebest = TRUE, new = TRUE),
               list(bootstrap = TRUE, zvar = "x1", yhat = "x2", yhat2 = "x1"), list(bootstrap = FALSE, zvar = "x1"))
  for (o in opts) {
    r <- suppressMessages(do.call(sae_sim_lmm, c(list(SSVY, "Y", X2, "HID", varest = "ell", matin = SCEN, pwcensus = "hhsize",
                                                      uniqid = "hhid", rep = 4, aggids = 0, plines = SPL, lny = TRUE, seed = 3), o)))
    expect_equal(nrow(r$estimates), 80)
    expect_true(all(is.finite(r$estimates[[paste0("avg_fgt0", sfx(SPL))]])))
  }
})

test_that("ELL simulation rules", {
  base <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", rep = 2, aggids = 0, plines = SPL, lny = TRUE)
  call <- function(...) suppressMessages(do.call(sae_sim_lmm, c(list(SSVY, "Y", X2, "HID"), list(...), base)))
  expect_true(call(varest = "h3")$settings$bootstrap)
  expect_error(call(varest = "ell", ebest = TRUE, new = TRUE))
  expect_error(call(varest = "ell", ebest = TRUE, bootstrap = TRUE))
  expect_error(call(varest = "ell", eta = "gamma"))
  expect_error(call(plinevar = "pvar"))
  expect_error(sae_sim_lmm(SSVY, "Y", X2, "HID", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", rep = 2))
  d <- SSVY; set.seed(0); d$x9 <- rnorm(nrow(d))
  expect_error(suppressMessages(do.call(sae_sim_lmm, c(list(d, "Y", c(X2, "x9"), "HID"), base))), "missing")
  r <- sae_sim_lmm(SSVY, "Y", X2, "HID", rep = 0, matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", aggids = 0, plines = SPL)
  expect_null(r$estimates)
})

test_that("ydump, proc indicators and proc stats", {
  yd <- tempfile(fileext = ".wbsae")
  r <- sae_sim_lmm(SSVY, "Y", X2, "HID", varest = "ell", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", rep = 5,
                   ydump = yd, addvars = "x1", aggids = c(0, 2), plinevar = "pvar", indicators = "fgt0 fgt2 ge1 ge2 gini",
                   lny = TRUE, seed = 7, ydumpdta = tempfile(fileext = ".csv"))
  f <- sae_file(yd)
  expect_equal(f$columns, c("_ByID", "_ID", "_WEIGHT", paste0("_YHAT", 1:5), "x1", "pvar"))
  expect_equal(f$meta$nsim, 5); expect_equal(f$nrow, 4000)
  p <- sae_proc_indicators(yd, aggids = c(0, 2), indicators = "fgt0 fgt2 ge1 ge2 gini", plinevar = "pvar")
  expect_equal(p, r$estimates, tolerance = 1e-12)
  d <- suppressMessages(sae_data_export(yd))
  st <- sae_proc_stats(yd, aggids = 4, plines = SPL, catvar = "x1", contvar = "x1")
  vals <- t(sapply(1:5, function(k) {
    pk <- d[[paste0("_YHAT", k)]] <= SPL
    c(mean(d$x1[!pk] == 0), mean(d$x1[pk] == 0), mean(d$x1[!pk]), mean(d$x1[pk]))
  }))
  expect_equal(unname(unlist(st[1, c("avg_poor_0_x1_1_r", "avg_poor_1_x1_1_r", "avg_poor_0_x1", "avg_poor_1_x1")])), colMeans(vals))
  expect_equal(st$se_poor_1_x1[1], sd(vals[, 4]))
  st2 <- sae_proc_stats(yd, aggids = 0, plinevar = "pvar", contvar = "x1")
  expect_true(all(st2$Povline == 1)); expect_equal(unname(attr(st2, "Povline_labels")), "pvar")
})

test_that("CensusEB H3 is accurate", {
  r <- sae_sim_h3(SVY, "Y", X2, "HID", matin = CEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 30, bsrep = 0,
                  aggids = c(0, 2, 5), indicators = "fgt0", plines = PL, lny = TRUE, seed = 5)
  e <- r$estimates
  col <- paste0("avg_fgt0", sfx(PL))
  expect_equal(names(e)[1:6], c("MC", "BS", "Unit", "nHHLDs", "nIndividuals", "Mean"))
  expect_equal(e[[col]][e$Unit == 0], unname(true_fgt0(POP, PL, 5)[1]), tolerance = 0.02 / 0.25)
  ar <- e[e$nHHLDs == 50, ]
  tr <- true_fgt0(POP, PL, 0)[as.character(ar$Unit)]
  expect_gt(cor(ar[[col]], tr), 0.6)
})

test_that("CensusEB MSE, seed reproducibility and ELL-EB", {
  kw <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 10, bsrep = 4, aggids = c(0, 4),
             indicators = "fgt0 fgt1 ge0 gini", plines = SPL, lny = TRUE, seed = 11)
  r1 <- do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID"), kw))
  r2 <- do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID"), kw))
  expect_identical(r1$estimates, r2$estimates)
  e <- r1$estimates
  for (cc in c("mse_Mean", paste0("mse_avg_fgt0", sfx(SPL)), paste0("mse_avg_fgt1", sfx(SPL)), "mse_avg_ge0", "mse_avg_gini")) {
    expect_true(cc %in% names(e)); expect_true(all(e[[cc]] >= 0)); expect_true(any(e[[cc]] > 0))
  }
  expect_equal(dim(r1$boot_beta), c(4, 3))
  r3 <- do.call(sae_sim_elleb, c(list(SSVY, "Y", X2, "HID", zvar = "x1", yhat = "x2"), kw))
  expect_equal(r3$model$varest, "ell"); expect_false(is.null(r3$model$fit$alpha))
})

test_that("CensusEB with transformations and weights", {
  opts <- list(list(bcox = TRUE, lny = FALSE, raw = TRUE), list(lnskew = TRUE, lny = TRUE),
               list(lnskew_w = TRUE, lny = FALSE, raw = TRUE, weights = "weights"), list(lny = TRUE, weights = "weights"))
  for (o in opts) {
    s <- SSVY
    if (isTRUE(o$raw)) s$Y <- s$E_Y
    o$raw <- NULL
    r <- do.call(sae_sim_h3, c(list(s, "Y", X2, "HID", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 5,
                                    bsrep = 1, aggids = 0, plines = SPL, seed = 2), o))
    expect_true(all(r$estimates[[paste0("avg_fgt0", sfx(SPL))]] >= 0 & r$estimates[[paste0("avg_fgt0", sfx(SPL))]] <= 1))
    expect_true(all(r$estimates$Mean > 5 & r$estimates$Mean < 60))
  }
})

test_that("CensusEB plinevar equals plines and option errors", {
  base <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 4, bsrep = 0, aggids = 0, lny = TRUE)
  r <- do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plinevar = "pvar"), base))
  r2 <- do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plines = SPL), base))
  expect_equal(r$estimates$avg_fgt0_pvar, r2$estimates[[paste0("avg_fgt0", sfx(SPL))]])
  expect_error(do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plinevar = "pvar", plines = 1), base)))
  expect_error(do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plines = SPL, bcox = TRUE, lnskew = TRUE), base)))
  expect_error(do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plines = SPL, benchmarklevel = 2), base)))
  expect_error(do.call(sae_sim_h3, c(list(SSVY, "Y", X2, "HID", plines = SPL, benchmarklevel = 2, bmindicator = "gini",
                                          wbm = "hhsize"), base)))
})

test_that("survey areas missing from the census need s2s_spec", {
  extra <- SSVY[1:6, ]; extra$HID <- 99999; extra$hhid <- extra$hhid + 1e6
  s <- rbind(SSVY, extra)
  base <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 3, bsrep = 1, aggids = 0, plines = SPL, lny = TRUE)
  expect_error(do.call(sae_sim_h3, c(list(s, "Y", X2, "HID"), base)), "census")
  r <- do.call(sae_sim_h3, c(list(s, "Y", X2, "HID", s2s_spec = TRUE), base))
  expect_equal(nrow(r$estimates), 80)
})

test_that("benchmarked estimates reproduce the direct estimates", {
  bml <- 2
  r <- sae_sim_h3(SSVY, "Y", X2, "HID", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 6, bsrep = 2,
                  aggids = 0, plines = SPL, lny = TRUE, seed = 4, benchmarklevel = bml, bmindicator = "fgt0 mean",
                  wbm = "hhsize")
  e <- r$estimates
  for (cc in c(paste0("bm_fgt0", sfx(SPL)), "bm_Mean", paste0("mse_bm_fgt0", sfx(SPL)), "mse_bm_Mean")) expect_true(cc %in% names(e))
  g <- trunc(e$Unit / 10^bml)
  agg <- tapply(e[[paste0("bm_fgt0", sfx(SPL))]] * e$nIndividuals, g, sum) / tapply(e$nIndividuals, g, sum)
  aggm <- tapply(e$bm_Mean * e$nIndividuals, g, sum) / tapply(e$nIndividuals, g, sum)
  sg <- trunc(SSVY$HID / 10^bml)
  direct <- tapply(SSVY$E_Y < SPL, sg, mean); directm <- tapply(SSVY$E_Y, sg, mean)
  expect_equal(unname(agg[names(direct)]), unname(direct), tolerance = 1e-10)
  expect_equal(unname(aggm[names(directm)]), unname(directm), tolerance = 1e-10)
})

test_that("REML EB: estimates, MSE, complex and errors", {
  kw <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 10, bsrep = 3, aggids = c(0, 4),
             indicators = "fgt0 fgt1", plines = SPL, lny = TRUE, seed = 8)
  r <- do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID"), kw))
  e <- r$estimates
  expect_equal(names(e)[1:6], c("MC", "BS", "Unit", "nIndividuals", "nHHLDs", "Mean"))
  expect_true(any(e[[paste0("mse_avg_fgt0", sfx(SPL))]] > 0))
  expect_equal(e[[paste0("avg_fgt0", sfx(SPL))]][e$Unit == 0], mean(SPOP$E_Y <= SPL), tolerance = 0.04 / 0.25)
  rc <- do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID", complex = TRUE, pwsurvey = "weights"), kw))
  expect_false(isTRUE(all.equal(rc$estimates[[paste0("avg_fgt0", sfx(SPL))]], e[[paste0("avg_fgt0", sfx(SPL))]])))
  expect_error(do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID", appendsvy = TRUE, complex = TRUE), kw)))
  kw2 <- kw; kw2$indicators <- "fgt0 gini"
  expect_error(do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID", appendsvy = TRUE), kw2)))
  kw3 <- kw; kw3$uniqid <- NULL
  expect_error(do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID", uniqid = NULL), kw3)))
})

test_that("appendsvy combines census simulations and survey by population size", {
  kw <- list(matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 6, bsrep = 0, aggids = c(0, 4),
             indicators = "fgt0", plines = SPL, lny = TRUE, seed = 9)
  base <- do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID"), kw))$estimates
  app <- do.call(sae_sim_reml, c(list(SSVY, "Y", X2, "HID", appendsvy = TRUE), kw))$estimates
  col <- paste0("avg_fgt0", sfx(SPL))
  s <- SSVY[order(SSVY$HID, SSVY$hhid), ]
  d <- direct_indicators(s$E_Y, rep(1, nrow(s)), s$HID, c(0, 4), "fgt0", plines = SPL)
  m <- merge(base, d, by = "Unit", suffixes = c("", "_s"))
  expect <- (m[[col]] * m$nIndividuals + m[[paste0(col, "_s")]] * m$nIndividuals_s) / (m$nIndividuals + m$nIndividuals_s)
  got <- app[[col]][match(m$Unit, app$Unit)]
  expect_equal(got, expect, tolerance = 1e-12)
  expect_equal(app$nIndividuals[match(m$Unit, app$Unit)], m$nIndividuals + m$nIndividuals_s)
})

test_that("REML two-fold EB", {
  r <- sae_sim_reml2(SSVY, "Y", X2, "HID", 2, matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 8, bsrep = 2,
                     aggids = c(0, 2), indicators = "fgt0 fgt1 ge1", plines = SPL, lny = TRUE, seed = 10)
  expect_equal(nrow(r$estimates), 88)
  expect_true(r$model$fit$twofold)
  expect_true(all(r$estimates$mse_avg_ge1 >= 0))
  ra <- sae_sim_reml2(SSVY, "Y", X2, "HID", 2, matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 4, bsrep = 1,
                      aggids = 0, indicators = "fgt0", plines = SPL, lny = TRUE, appendsvy = TRUE)
  expect_true(all(ra$estimates$nIndividuals > 50))
})

test_that("VIF screening and variable selection", {
  set.seed(0); n <- 500
  d <- data.frame(a = rnorm(n), b = rnorm(n), c = rnorm(n))
  d$ab <- d$a + d$b + rnorm(n, 0, 0.01)
  keep <- stepvif(d, c("a", "b", "c", "ab"), rep(1, n), 5)
  expect_true("c" %in% keep); expect_length(keep, 3)
  expect_true(all(vif(as.matrix(d[c("a", "b", "c")]), rep(1, n)) < 1.1))
  d$y <- 1 + 2 * d$a - d$c + rnorm(n, 0, 0.5)
  expect_setequal(wbsae:::.select_forward_aic(d, "y", c("a", "b", "c"), rep(1, n)), c("a", "c"))
  expect_setequal(wbsae:::.select_stepwise(d, "y", c("a", "b", "c"), rep(1, n), 0.05), c("a", "c"))
})

test_that("automatic model selection", {
  set.seed(1); s <- SVY; s$noise <- rnorm(nrow(s))
  for (meth in c("vselect", "stepwise")) {
    a <- sae_model_auto(s, "Y", c("x1", "x2", "noise"), "HID", method = meth, verbose = FALSE)
    expect_true("x2" %in% a$xvarlist)
    tab <- coef_table(a$model, "gls"); tab <- tab[rownames(tab) != "_cons", ]
    expect_true(all(tab$p_value <= 0.05))
  }
})

test_that("sim auto and dispatcher", {
  out <- suppressMessages(sae_sim_auto(SSVY, "Y", X2, "HID", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", rep = 2,
                                       aggids = 4, plines = SPL, zvar = "x1"))
  expect_true(all(c("varest", "ebest", "eta", "epsilon", "bootstrap", "hetero", "group", "eta_var") %in% names(out)))
  expect_gte(length(unique(out$group)), 10)
  m <- sae("model", "h3", SVY, "Y", X2, "HID")
  expect_equal(m$varest, "h3")
  expect_error(sae("model", "nope"))
})
