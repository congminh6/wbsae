# R port of 3.model_fit_H3EB_example.do (H3 model fitting, inverters, H3 CensusEB)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("3_model_fit_H3EB_example")
X <- c("x1", "x2")

cat("\n*** sae model h3 Y x1 x2, area(HID)\n")
model_out(sae_model_h3(survey(), "Y", X, "HID"), "3a_model_h3")
cat("\n*** sae model h3 Y x1 x2, area(HID) zvar(x1) alfatest(alpha)\n")
d <- survey()
m <- sae_model_h3(d, "Y", X, "HID", zvar = "x1", alfatest = "alpha")
model_out(m, "3b_model_h3_alfatest")
save_csv(cbind(d[c("hhid", "HID")], m$alfatest), "3b_alfatest_vars")
cat("\n*** sae model h3 Y x1 x2, area(HID) yhat(x1)\n")
model_out(sae_model_h3(survey(), "Y", X, "HID", yhat = "x1"), "3c_model_h3_yhat")
cat("\n*** sae model h3 Y x1 x2, area(HID) yhat2(x1)\n")
model_out(sae_model_h3(survey(), "Y", X, "HID", yhat2 = "x1"), "3d_model_h3_yhat2")

cat("\n*** inverters: 100 x sae model h3 ... method(...)\n")
d <- survey()
tim <- do.call(rbind, lapply(seq_along(inv <- c("invsym", "cholinv", "cholinv_la", "luinv", "luinv_la")), function(k) {
  t0 <- Sys.time()
  for (i in 1:100) mm <- sae_model_h3(d, "Y", X, "HID", method = inv[k])
  data.frame(timer = k, method = inv[k], seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
             b_x1 = unname(mm$b_gls["x1"]), sigma_eta2 = mm$fit$sigma_eta2)
}))
print(tim); save_csv(tim, "3e_inverter_timer")

cat("\n*** sae sim h3 Y x1 x2, area(HID) lny plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) aggids(0)\n")
cen <- import_census()
r <- sae_sim_h3(survey(), "Y", X, "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
                mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0, matin = cen, seed = 3498743)
show(r$estimates); save_csv(r$estimates, "3f_sim_h3_lny")

cat("\n*** sae sim h3 E_Y x1 x2 [aw=hhweight], zvar(x2) lnskew_w ... mcrep(100) bsrep(100)\n")
r <- sae_sim_h3(survey(), "E_Y", X, "HID", weights = "hhweight", zvar = "x2", lnskew_w = TRUE, uniqid = "hhid",
                pwcensus = "hhsize", plinevar = "pvar", mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0,
                matin = cen, seed = 3498743)
cat(sprintf("lnskew0w gamma = %.6f\n", r$transform$lam))
model_out(r$model, "3g_sim_h3_lnskew_w_model"); show(r$estimates); save_csv(r$estimates, "3g_sim_h3_lnskew_w")

cat("\n*** sae sim h3 E_Y x1 x2 [aw=hhweight], zvar(x2) bcox ... mcrep(100) bsrep(100)\n")
r <- sae_sim_h3(survey(), "E_Y", X, "HID", weights = "hhweight", zvar = "x2", bcox = TRUE, uniqid = "hhid",
                pwcensus = "hhsize", plinevar = "pvar", mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0,
                matin = cen, seed = 3498743)
cat(sprintf("bcskew0 lambda = %.6f\n", r$transform$lam))
model_out(r$model, "3h_sim_h3_bcox_model"); show(r$estimates); save_csv(r$estimates, "3h_sim_h3_bcox")
end_log()
