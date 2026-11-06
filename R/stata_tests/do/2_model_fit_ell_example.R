# R port of 2.model_fit_ell_example.do (ELL model fitting and simulation)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("2_model_fit_ell_example")
X <- c("x1", "x2")

cat("\n*** sae model ell Y x1 x2, area(HID)\n")
model_out(sae_model_ell(survey(), "Y", X, "HID"), "2a_model_ell")

cat("\n*** sae model ell Y x1 x2, area(HID) zvar(x1) alfatest(het)\n")
d <- survey()
m <- sae_model_ell(d, "Y", X, "HID", zvar = "x1", alfatest = "het")
model_out(m, "2b_model_ell_alfatest")
d <- cbind(d, m$alfatest)
save_csv(d[c("hhid", "HID", "het_alfa", "het_xb")], "2b_alfatest_vars")
show(d[c("het_alfa", "het_xb")])

cat("\n*** sae model ell Y x1 x2, area(HID) yhat(x1)\n")
model_out(sae_model_ell(survey(), "Y", X, "HID", yhat = "x1"), "2c_model_ell_yhat")
cat("\n*** sae model ell Y x1 x2, area(HID) yhat2(x1)\n")
model_out(sae_model_ell(survey(), "Y", X, "HID", yhat2 = "x1"), "2d_model_ell_yhat2")

cat("\n*** sae data import ... ; sae sim ell Y x1 x2 [aw=hhweight], eta(normal) eps(normal) lny plinevar(pvar) rep(100) indicators(fgt0) aggids(0)\n")
cen <- import_census()
r <- sae_sim_ell(survey(), "Y", X, "HID", weights = "hhweight", eta = "normal", epsilon = "normal", lny = TRUE,
                 uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar", rep = 100, indicators = "fgt0", aggids = 0,
                 matin = cen, seed = 123456789)
model_out(r$model, "2e_sim_ell_model")
show(r$estimates); save_csv(r$estimates, "2e_sim_ell_normal")

cat("\n*** sae sim ell ... eta(nonnormal) eps(nonnormal) pline(p25 p75) aggids(0 5) allmata ydump()\n")
d <- survey()
pline25 <- stata_pctile(d$E_Y, 25); pline75 <- stata_pctile(d$E_Y, 75)
cat(sprintf("pline25 = %.6f  pline75 = %.6f\n", pline25, pline75))
yd <- file.path(TMP, "2f_thedump.wbsae")
r <- sae_sim_ell(d, "Y", X, "HID", weights = "hhweight", eta = "nonnormal", epsilon = "nonnormal", lny = TRUE,
                 uniqid = "hhid", pwcensus = "hhsize", plines = c(pline25, pline75), rep = 100, indicators = "fgt0",
                 aggids = c(0, 5), matin = cen, allmata = TRUE, ydump = yd, seed = 123456789)
show(r$estimates); save_csv(r$estimates, "2f_sim_ell_nonnormal")
cat("\n*** sae data export, matasource(thedump)\n")
ex <- suppressMessages(sae_data_export(yd))
print(ex[1:5, 1:8]); cat(sprintf("exported ydump: %d rows x %d columns\n", nrow(ex), ncol(ex)))
end_log()
