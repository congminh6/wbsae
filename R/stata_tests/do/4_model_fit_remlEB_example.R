# R port of 4.model_fit_remlEB_example.do (REML one-fold, EB and CensusEB)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("4_model_fit_remlEB_example")
X <- c("x1", "x2")
cat("\n*** sae model reml Y x1 x2, area(HID)\n")
model_out(sae_model_reml(survey(), "Y", X, "HID"), "4a_model_reml")
cen <- import_census()
d <- survey()
pline25 <- stata_pctile(d$E_Y, 25, d$hhweight); pline75 <- stata_pctile(d$E_Y, 75, d$hhweight)
cat(sprintf("pline25 = %.6f  pline75 = %.6f\n", pline25, pline75))

cat("\n*** sae sim reml Y x1 x2, area(HID) lny pline(p25 p75) mcrep(100) bsrep(100) indicators(fgt0) aggids(0) appendsvy\n")
r <- sae_sim_reml(d, "Y", X, "HID", lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plines = c(pline25, pline75),
                  mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0, matin = cen, appendsvy = TRUE, seed = 12345)
show(r$estimates); save_csv(r$estimates, "4b_sim_reml_appendsvy")

cat("\n*** sae sim reml E_Y x1 x2, area(HID) lnskew pline(p25 p75) mcrep(100) bsrep(100) aggids(0)\n")
r <- sae_sim_reml(d, "E_Y", X, "HID", lnskew = TRUE, uniqid = "hhid", pwcensus = "hhsize", plines = c(pline25, pline75),
                  mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = 0, matin = cen, seed = 12345)
cat(sprintf("lnskew0 gamma = %.6f\n", r$transform$lam))
model_out(r$model, "4c_sim_reml_lnskew_model"); show(r$estimates); save_csv(r$estimates, "4c_sim_reml_lnskew")
end_log()
