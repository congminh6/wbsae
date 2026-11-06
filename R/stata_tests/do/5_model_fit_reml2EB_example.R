# R port of 5.model_fit_reml2EB_example.do (REML two-fold CensusEB)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("5_model_fit_reml2EB_example")
X <- c("x1", "x2")
cat("\n*** sae model reml2 Y x1 x2, subarea(HID) area(2)\n")
model_out(sae_model_reml2(survey(), "Y", X, "HID", 2), "5a_model_reml2")
cen <- import_census()
d <- survey()
pline25 <- stata_pctile(d$E_Y, 25, d$hhweight); pline75 <- stata_pctile(d$E_Y, 75, d$hhweight)
cat(sprintf("pline25 = %.6f  pline75 = %.6f\n", pline25, pline75))

cat("\n*** sae sim reml2 Y x1 x2, subarea(HID) area(2) lny plinevar(pvar) mcrep(100) bsrep(100) aggids(0 2)\n")
r <- sae_sim_reml2(d, "Y", X, "HID", 2, lny = TRUE, uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
                   mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = c(0, 2), matin = cen, seed = 12345)
show(r$estimates); save_csv(r$estimates, "5b_sim_reml2_lny")

cat("\n*** sae sim reml2 E_Y x1 x2, subarea(HID) area(2) lnskew pline(p25 p75) mcrep(100) bsrep(100) aggids(0 2)\n")
r <- sae_sim_reml2(d, "E_Y", X, "HID", 2, lnskew = TRUE, uniqid = "hhid", pwcensus = "hhsize",
                   plines = c(pline25, pline75), mcrep = 100, bsrep = 100, indicators = "fgt0", aggids = c(0, 2),
                   matin = cen, seed = 12345)
cat(sprintf("lnskew0 gamma = %.6f\n", r$transform$lam))
model_out(r$model, "5c_sim_reml2_lnskew_model"); show(r$estimates); save_csv(r$estimates, "5c_sim_reml2_lnskew")
end_log()
