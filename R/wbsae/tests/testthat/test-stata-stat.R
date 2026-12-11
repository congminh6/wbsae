skip_if_no_fx()
# Statistical comparison of the simulations with Stata (see Python/tests/test_stata_stat.py).
# Stata ran each simulation with K seeds (make_test_fixtures.do); we run it with K seeds in R and
# test, for every area and statistic, z = (mean_R - mean_Stata) / sqrt(sd_R^2/K_R + sd_Stata^2/K_Stata).
# Slow (about a minute): runs only when WBSAE_SLOW_TESTS=true.

K_OURS <- 20
STATS <- c("Mean", "avg_fgt0_16", "avg_fgt0_24")

compare_runs <- function(stata, ours, stats) {
  # Stata may abbreviate or change the case of names: map them to the port's names
  sc <- vapply(stats, match_col, "", cols = names(stata))
  ok <- !is.na(sc) & stats %in% names(ours)
  if (!("Mean" %in% stats[ok] && any(startsWith(stats[ok], "avg_fgt0"))))
    stop("cannot match ", paste(stats, collapse = " "), " to Stata's columns: ", paste(names(stata), collapse = " "))
  names(stata)[match(sc[ok], names(stata))] <- stats[ok]
  stats <- stats[ok]
  summ <- function(d) list(m = aggregate(d[stats], d["Unit"], mean), s = aggregate(d[stats], d["Unit"], stats::sd),
                           k = as.vector(table(d$Unit)))
  S <- summ(stata); O <- summ(ours)
  expect_equal(O$m$Unit, S$m$Unit)
  out <- lapply(stats, function(cc) {
    se <- sqrt(O$s[[cc]]^2 / O$k + S$s[[cc]]^2 / S$k)
    z <- (O$m[[cc]] - S$m[[cc]]) / se; z <- z[is.finite(z)]
    ratio <- O$s[[cc]] / S$s[[cc]]; ratio <- ratio[is.finite(ratio)]
    data.frame(stat = cc, n = length(z), mean_z = mean(z), share_abs_z_gt4 = mean(abs(z) > 4),
               median_sd_ratio = stats::median(ratio))
  })
  rep <- do.call(rbind, out)
  print(rep)
  for (i in seq_len(nrow(rep))) {
    expect_lt(abs(rep$mean_z[i]), 4 / sqrt(rep$n[i]) + 0.25, label = rep$stat[i])
    expect_lte(rep$share_abs_z_gt4[i], 0.05, label = rep$stat[i])
    expect_gt(rep$median_sd_ratio[i], 0.6, label = rep$stat[i])
    expect_lt(rep$median_sd_ratio[i], 1.6, label = rep$stat[i])
  }
}

test_that("sae_sim_h3 has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  st <- fx_read("sim_h3_seeds")
  ours <- do.call(rbind, lapply(seq_len(K_OURS), function(s) {
    r <- sae_sim_h3(SSVY, "Y", X2, area = "HID", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid", mcrep = 50,
                    bsrep = 50, aggids = c(0, 2), indicators = "fgt0", plines = c(16, 24), lny = TRUE, seed = s)
    cbind(r$estimates, seed = s)
  }))
  compare_runs(st, ours, c(STATS, grep("^mse_", names(ours), value = TRUE)))
})

test_that("sae_sim_ell has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  st <- fx_read("sim_ell_seeds")
  ours <- do.call(rbind, lapply(seq_len(K_OURS), function(s) {
    r <- sae_sim_ell(SSVY, "Y", X2, "HID", weights = "w", matin = SCEN, pwcensus = "hhsize", uniqid = "hhid",
                     rep = 50, aggids = c(0, 2), indicators = "fgt0", plines = c(16, 24), lny = TRUE, seed = s)
    cbind(r$estimates, seed = s)
  }))
  compare_runs(st, ours, c(STATS, "StdErr", "se_fgt0_16"))
})

# ---- the other simulation commands (same design) --------------------------------------------
runs_of <- function(fun, ...) {
  do.call(rbind, lapply(seq_len(K_OURS), function(s) cbind(fun(..., seed = s)$estimates, seed = s)))
}
eb_args <- list(matin = if (exists("SCEN")) SCEN else NULL, pwcensus = "hhsize", uniqid = "hhid",
                mcrep = 50, bsrep = 50, aggids = c(0, 2), indicators = "fgt0", plines = c(16, 24), lny = TRUE)
lmm_args <- list(weights = "w", pwcensus = "hhsize", uniqid = "hhid", rep = 50, aggids = c(0, 2),
                 indicators = "fgt0", plines = c(16, 24), lny = TRUE)
mse_of <- function(d) grep("^mse_", names(d), value = TRUE)

test_that("sae_sim_reml has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  ours <- do.call(runs_of, c(list(sae_sim_reml, SSVY, "Y", X2, area = "HID"), eb_args))
  compare_runs(fx_read("sim_reml_seeds"), ours, c(STATS, mse_of(ours)))
})

test_that("sae_sim_reml2 has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  ours <- do.call(runs_of, c(list(sae_sim_reml2, SSVY, "Y", X2, subarea = "HID", area = 2), eb_args))
  compare_runs(fx_read("sim_reml2_seeds"), ours, c(STATS, mse_of(ours)))
})

test_that("sae_sim_elleb has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  ours <- do.call(runs_of, c(list(sae_sim_elleb, SSVY, "Y", X2, area = "HID"), eb_args))
  compare_runs(fx_read("sim_elleb_seeds"), ours, c(STATS, mse_of(ours)))
})

test_that("sae_sim_lmm (H3, EB, alpha model) has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  ours <- do.call(runs_of, c(list(sae_sim_lmm, SSVY, "Y", X2, area = "HID", matin = SCEN, varest = "h3",
                                  ebest = TRUE, zvar = "z1"), lmm_args))
  compare_runs(fx_read("sim_lmm_eb_seeds"), ours, c(STATS, "StdErr", "se_fgt0_16"))
})

test_that("sae_sim_lmm (ELL, non-normal, bootstrap) has Stata's Monte Carlo distribution", {
  skip_if_not(identical(Sys.getenv("WBSAE_SLOW_TESTS"), "true"), "set WBSAE_SLOW_TESTS=true")
  ours <- do.call(runs_of, c(list(sae_sim_lmm, SSVY, "Y", X2, area = "HID", matin = SCEN, varest = "ell",
                                  eta = "nonnormal", epsilon = "nonnormal", bootstrap = TRUE), lmm_args))
  compare_runs(fx_read("sim_lmm_np_seeds"), ours, c(STATS, "StdErr", "se_fgt0_16"))
})
