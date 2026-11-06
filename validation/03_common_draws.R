# Stage 2 - R side of the common-random-number test (see 03_common_draws.py).
# Run 03_common_draws.py first (it writes work/common_z.bin).
#   Rscript 03_common_draws.R [steps]
suppressPackageStartupMessages({ library(wbsae); library(haven) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
root <- Sys.getenv("SAE_ROOT", normalizePath(file.path(here, "..")))
work <- file.path(here, "work"); saedata <- file.path(root, "Stata", "do", "sae")
Z <- readBin(file.path(work, "common_z.bin"), "double", n = 6e6)
U <- readBin(file.path(work, "common_u.bin"), "double", n = 1000)
st <- new.env(); st$i <- 0; st$j <- 0
common_rnorm <- function(n, mean = 0, sd = 1) {
  if (length(n) > 1) n <- length(n)
  if (st$i + n > length(Z)) stop("common stream exhausted")
  out <- Z[(st$i + 1):(st$i + n)]; st$i <- st$i + n
  mean + sd * out
}
common_rgamma <- function(n, shape, rate = 1, scale = 1 / rate) {
  u <- U[(st$j + 1):(st$j + n)]; st$j <- st$j + n
  stats::qgamma(u, shape, scale = scale)
}
ns <- asNamespace("stats")
unlockBinding("rnorm", ns); assign("rnorm", common_rnorm, envir = ns)
unlockBinding("rgamma", ns); assign("rgamma", common_rgamma, envir = ns)

s0 <- as.data.frame(zap_labels(read_dta(file.path(saedata, "survey.dta"))))
cen <- file.path(work, "census_r.wbsae")
invisible(capture.output(sae_data_import(file.path(saedata, "census.dta"), c("x1", "x2", "hhsize", "pvar"),
                                         "HID", "hhid", cen, verbose = FALSE)))
X <- c("x1", "x2")
w25 <- stata_pctile(s0$E_Y, 25, s0$hhweight); w75 <- stata_pctile(s0$E_Y, 75, s0$hhweight)
MC <- 20; BS <- 5
C <- list(pwcensus = "hhsize", uniqid = "hhid", indicators = "fgt0", matin = cen, seed = 1)
run <- function(f, ...) do.call(f, c(list(...), C))
cfg <- list(
  "2e" = function(s) run(sae_sim_ell, s, "Y", X, "HID", weights = "hhweight", eta = "normal", epsilon = "normal",
                         lny = TRUE, plinevar = "pvar", rep = 50, aggids = 0),
  "3f" = function(s) run(sae_sim_h3, s, "Y", X, "HID", lny = TRUE, plinevar = "pvar", mcrep = MC, bsrep = BS, aggids = 0),
  "3g" = function(s) run(sae_sim_h3, s, "E_Y", X, "HID", weights = "hhweight", zvar = "x2", lnskew_w = TRUE,
                         plinevar = "pvar", mcrep = MC, bsrep = BS, aggids = 0),
  "3h" = function(s) run(sae_sim_h3, s, "E_Y", X, "HID", weights = "hhweight", zvar = "x2", bcox = TRUE,
                         plinevar = "pvar", mcrep = MC, bsrep = BS, aggids = 0),
  "4b" = function(s) run(sae_sim_reml, s, "Y", X, "HID", lny = TRUE, plines = c(w25, w75), mcrep = MC, bsrep = BS,
                         aggids = 0, appendsvy = TRUE),
  "4c" = function(s) run(sae_sim_reml, s, "E_Y", X, "HID", lnskew = TRUE, plines = c(w25, w75), mcrep = MC,
                         bsrep = BS, aggids = 0),
  "5b" = function(s) run(sae_sim_reml2, s, "Y", X, "HID", 2, lny = TRUE, plinevar = "pvar", mcrep = MC, bsrep = BS,
                         aggids = c(0, 2)),
  "5c" = function(s) run(sae_sim_reml2, s, "E_Y", X, "HID", 2, lnskew = TRUE, plines = c(w25, w75), mcrep = MC,
                         bsrep = BS, aggids = c(0, 2))
)
a <- commandArgs(trailingOnly = TRUE)
steps <- if (length(a)) strsplit(a[1], ",")[[1]] else names(cfg)
for (k in steps) {
  st$i <- 0; st$j <- 0
  invisible(capture.output(r <- cfg[[k]](s0)))
  write.csv(r$estimates, file.path(work, sprintf("common_r_%s.csv", k)), row.names = FALSE)
  cat(k, "done; normals used:", st$i, "\n")
}
