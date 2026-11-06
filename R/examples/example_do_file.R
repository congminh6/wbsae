# R version of "Sae example do file.do" from the Stata package.
# Builds the two-fold synthetic population, imports the census, fits H3 models and runs
# H3-CensusEB, REML EB (with appendsvy) and two-fold REML EB with bootstrap MSE.
# Install first:  R CMD INSTALL wbsae   (from the R folder)

library(wbsae)

# ---- simulated data set (set seed 734137; 20,000 obs; areas of 500, PSUs of 50) ----
pop <- make_population(n_obs = 20000, area_size = 500, psu_size = 50, sigma_eta = 0.15, sigma_psu = 0.07,
                       sigma_eps = 0.25, seed = 734137)
povline <- as.numeric(quantile(pop$E_Y, 0.25))
survey <- make_survey(pop, frac = 0.2, by = "HID", seed = 1)        # sample 20, by(HID)

# ---- sae data import ----
census <- file.path(tempdir(), "censo.wbsae")
sae_data_import(pop, c("x1", "x2", "uno", "hhsize", "pvar", "weights"), area = "HID", uniqid = "hhid",
                dataout = census)

# ---- sae model h3 Y x1 x2, area(dom) / area(HID) ----
B <- rbind(sae_model_h3(survey, Y ~ x1 + x2, area = "dom")$b_gls,
           sae_model_h3(survey, Y ~ x1 + x2, area = "HID")$b_gls)
print(B)

# ---- sae sim h3 ... yhat(uno) lny s2s_spec ----
h3 <- sae_sim_h3(survey, Y ~ x1 + x2, area = "HID", yhat = "uno", mcrep = 5, bsrep = 2, matin = census,
                 indicators = c("fgt0", "gini", "ge0", "ge1", "ge2"), aggids = c(9, 8, 7, 6, 5, 4, 3, 2, 1, 0),
                 pwcensus = "hhsize", uniqid = "hhid", plinevar = "pvar", lny = TRUE, s2s_spec = TRUE,
                 method = "luinv_la")
print(head(h3$estimates))

# ---- sae sim reml ... appendsvy ----
eb <- sae_sim_reml(survey, Y ~ x1 + x2, area = "HID", mcrep = 50, bsrep = 10, matin = census,
                   indicators = c("fgt0", "fgt1"), aggids = c(2, 0), pwcensus = "hhsize", uniqid = "hhid",
                   plines = povline, lny = TRUE, appendsvy = TRUE)
print(head(eb$estimates))

# ---- sae sim reml2 ... area(2) subarea(HID) ----
eb2 <- sae_sim_reml2(survey, Y ~ x1 + x2, subarea = "HID", area = 2, mcrep = 50, bsrep = 10, matin = census,
                     indicators = c("fgt0", "fgt1"), aggids = c(2, 0), pwcensus = "hhsize", uniqid = "hhid",
                     plinevar = "pvar", lny = TRUE)
print(head(eb2$estimates))
