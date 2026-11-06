# R port of 1.create_data.do (two-fold nested error population, survey = 20% by HID).
# Writes survey_r.dta and census_r.dta to the results folder (never over Stata's data).  R's random numbers differ from Stata's, so this
# is the same design, not the same draws; copy Stata's survey.dta and census.dta into SAEDATA to
# fit the models on identical data.
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("1_create_data")
set.seed(734137)
numobs <- 20000; areasize <- 500; psusize <- 50
sigmaeta <- 0.15; sigmapsu <- 0.07; sigmaeps <- 0.25
n <- seq_len(numobs)
dom <- (n - 1) %/% areasize + 1
psu <- (n - 1) %/% psusize + 1
u1 <- rnorm(max(dom), 0, sigmaeta)[dom]
u2 <- rnorm(max(psu), 0, sigmapsu)[psu]
e <- rnorm(numobs, 0, sigmaeps)
tdom <- psu %% 10; tdom[tdom == 0] <- 10
x1 <- as.integer(runif(numobs) < (0.2 + 0.4 * dom / 40 + 0.4 * tdom / 10))
x2 <- as.integer(runif(numobs) < 0.2)
Y <- 3 + 0.03 * x1 - 0.04 * x2 + u1 + u2 + e
df <- data.frame(dom, u1, u2, e, tdom, x1, x2, Y)
df$E_Y <- exp(df$Y)
povline <- stata_pctile(df$E_Y, 25)
df$HID <- 100 * (100 + df$dom) + df$tdom
df$hhid <- n; df$hhsize <- 1; df$pvar <- povline; df$uno <- 1
cat(sprintf("count = %d;  poverty line (p25 of E_Y) = %.6f\n", nrow(df), povline))
idx <- unlist(lapply(split(seq_len(nrow(df)), df$HID), function(r) sort(r[sample.int(length(r), round(0.2 * length(r)))])))
svy <- df[idx, ]; svy <- svy[order(svy$HID, svy$hhid), ]; svy$hhweight <- 1 / 4000
haven::write_dta(svy, file.path(OUT, "survey_r.dta"))
haven::write_dta(df, file.path(OUT, "census_r.dta"))
cat(sprintf("survey: %d obs in %d HIDs; census: %d obs\n", nrow(svy), length(unique(svy$HID)), nrow(df)))
end_log()
