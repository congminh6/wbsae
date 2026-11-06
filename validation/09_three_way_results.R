# R half of the three-way validation (Stata / R / Python) on the Stata fixtures.
# Called by validation/09_three_way_tables.py; writes long-format CSVs:
#   Rscript validation/09_three_way_results.R <repo root> <out dir> <nseeds (0 = skip simulations)>
# Every quantity is computed from fixtures/stata/*.dta, the files written by
# Stata/fixtures/make_test_fixtures.do, so all three implementations use identical data.
suppressPackageStartupMessages({ library(wbsae); library(haven) })
a <- commandArgs(trailingOnly = TRUE)
root <- a[1]; out <- a[2]; nseeds <- as.integer(a[3])
fx <- file.path(root, "fixtures", "stata")
rd <- function(n) { d <- as.data.frame(read_dta(file.path(fx, paste0(n, ".dta")))); d[] <- lapply(d, function(v) { attributes(v) <- NULL; v }); d }

rows <- list()
add <- function(case, quantity, value, i = seq_along(value), j = 1L) {
  rows[[length(rows) + 1L]] <<- data.frame(case = case, quantity = quantity, i = i, j = j, value = as.double(value))
}
addm <- function(case, quantity, M) {
  M <- as.matrix(M); ij <- expand.grid(i = seq_len(nrow(M)), j = seq_len(ncol(M)))
  add(case, quantity, M[cbind(ij$i, ij$j)], ij$i, ij$j)
}

X <- c("x1", "x2")
cases <- rd("cases")
spec <- list(
  h3_basic = list("sae_model_h3", list()), h3_w_alpha = list("sae_model_h3", list(weights = "w", zvar = "z1", yhat = "x1", yhat2 = "x2")),
  ell_basic = list("sae_model_ell", list()), ell_w_alpha = list("sae_model_ell", list(weights = "w", zvar = "z1")),
  h3_vce_none = list("sae_model_h3", list(weights = "w", vce = "none")), h3_vce_robust = list("sae_model_h3", list(weights = "w", vce = "robust")),
  h3_vce_cluster = list("sae_model_h3", list(weights = "w", vce = "cluster")), h3_vce_ell = list("sae_model_h3", list(weights = "w", vce = "ell")),
  main_h3 = list("sae_model_h3", list()), main_ell = list("sae_model_ell", list()), main_h3_alpha = list("sae_model_h3", list(zvar = "x1")))
for (cs in names(spec)) {
  d <- rd(cases$data[cases$caseid == cs])
  m <- do.call(spec[[cs]][[1]], c(list(d, "Y", X, "HID"), spec[[cs]][[2]]))
  f <- m$fit
  addm(cs, "b_gls", t(f$b_gls)); addm(cs, "V_gls", f$V_gls)
  addm(cs, "b_beta", t(f$ols$b)); addm(cs, "V_beta", f$ols$V)
  if (!is.null(f$alpha)) { addm(cs, "b_alpha", t(f$alpha$b)); addm(cs, "V_alpha", f$alpha$V) }
  s <- lmm_scalars(m)
  for (k in names(s)) add(cs, paste0("scalar:", k), s[[k]])
}
svy <- rd("svy_small")
r1 <- sae_model_reml(svy, "Y", X, "HID")$fit
add("reml", "beta", r1$beta); add("reml", "sigma2_u", r1$sigma2_u); add("reml", "sigma2_e", r1$sigma2_e); add("reml", "loglik", r1$loglik)
r2 <- sae_model_reml2(svy, "Y", X, "HID", 2)$fit
add("reml2", "beta", r2$beta); add("reml2", "sigma2_u", r2$sigma2_u); add("reml2", "sigma2_u2", r2$sigma2_u2)
add("reml2", "sigma2_e", r2$sigma2_e); add("reml2", "loglik", r2$loglik)

tr <- rd("expected_transforms"); tv <- setNames(tr$value, tr$name)
for (dn in c("svy_small", "svy_main")) {
  d <- rd(dn); y <- d$E_Y; w <- d$w; g <- function(n) tv[[paste0(dn, ":", n)]]
  add(dn, "bcskew0_lambda", bcskew0(y)$lambda); add(dn, "lnskew0_k", lnskew0(y)$gamma); add(dn, "lnskew0w_k", lnskew0(y, w)$gamma)
  add(dn, "bcskew0_skewness", wskew(boxcox(y, g("bcskew0_lambda"))))
  add(dn, "lnskew0_skewness", wskew(log(y - g("lnskew0_k"))))
  add(dn, "lnskew0w_skewness", wskew(log(y - g("lnskew0w_k")), w))
}

yd <- rd("ydump_ell_small"); ydf <- tempfile(fileext = ".wbsae")
wr <- sae_writer(ydf, nrow(yd), names(yd), kind = "ydump", meta = list(nsim = sum(startsWith(toupper(names(yd)), "_YHAT"))))
for (cc in names(yd)) wr$write(yd[[cc]]); wr$close()
p <- sae_proc_indicators(ydf, aggids = c(0, 2), indicators = "fgt0 fgt1 fgt2 ge0 ge1 ge2 gini", plines = c(16, 24))
for (cc in setdiff(names(p), c("Unit", "nSim"))) add("proc_ind", cc, p[[cc]], i = p$Unit)
write.csv(do.call(rbind, rows), file.path(out, "09_r_exact.csv"), row.names = FALSE)

if (nseeds > 0) {
  pop <- rd("pop_small"); cen <- tempfile(fileext = ".wbsae")
  sae_data_import(pop, c("x1", "x2", "z1", "hhsize", "pvar"), "HID", "hhid", cen, verbose = FALSE)
  runs <- list()
  for (s in seq_len(nseeds)) {
    e <- sae_sim_h3(svy, "Y", X, area = "HID", matin = cen, pwcensus = "hhsize", uniqid = "hhid", mcrep = 50, bsrep = 50,
                    aggids = c(0, 2), indicators = "fgt0", plines = c(16, 24), lny = TRUE, seed = s)$estimates
    runs[[length(runs) + 1L]] <- cbind(sim = "h3", seed = s, e)
    e <- sae_sim_ell(svy, "Y", X, "HID", weights = "w", matin = cen, pwcensus = "hhsize", uniqid = "hhid", rep = 50,
                     aggids = c(0, 2), indicators = "fgt0", plines = c(16, 24), lny = TRUE, seed = s)$estimates
    runs[[length(runs) + 1L]] <- cbind(sim = "ell", seed = s, e)
  }
  for (sm in c("h3", "ell")) {   # h3 has MSE columns, ell has StdErr: one file per method
    rr <- Filter(function(d) d$sim[1] == sm, runs)
    cols <- Reduce(intersect, lapply(rr, names))
    write.csv(do.call(rbind, lapply(rr, `[`, cols)), file.path(out, paste0("09_r_sims_", sm, ".csv")), row.names = FALSE)
  }
}
cat("R results written to", out, "\n")
