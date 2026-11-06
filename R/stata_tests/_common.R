# Shared paths and output helpers for the R ports of the Stata test do-files.
#
# Input data (Stata's $saedata / $saebench), never written to:
#   SAEDATA  (default <sae_new>/Stata/do/sae) : survey.dta, census.dta from 1.create_data.do
#   SAEBENCH (default <sae_new>/Stata/bench)  : popX.dta from 1.dataprep.do
# With Stata's files present every script runs on the SAME data as Stata. Without them,
# do/1_create_data.R and bench/1_dataprep.R build the same designs with R's random numbers.
# Results: SAE_RESULTS (default <sae_new>/run_results/r), sub-folders do/ and bench/.
# Intermediate census / ydump files go to a temporary folder (like Stata's tempfile).
suppressPackageStartupMessages({ library(wbsae); library(haven) })

.this_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}
TESTS_DIR <- normalizePath(file.path(.this_dir(), ".."))
ROOT <- normalizePath(file.path(TESTS_DIR, "..", ".."))
SAEDATA <- Sys.getenv("SAEDATA", file.path(ROOT, "Stata", "do", "sae"))
SAEBENCH <- Sys.getenv("SAEBENCH", file.path(ROOT, "Stata", "bench"))
RESULTS <- Sys.getenv("SAE_RESULTS", file.path(ROOT, "run_results", "r"))
OUT <- file.path(RESULTS, "do")
BENCH_OUT <- file.path(RESULTS, "bench")
TMP <- file.path(tempdir(), "wbsae_r")
for (.d in c(OUT, BENCH_OUT, TMP)) dir.create(.d, recursive = TRUE, showWarnings = FALSE)
options(width = 160)

start_log <- function(name, folder = OUT) {
  con <- file(file.path(folder, paste0(name, ".log")), open = "wt")
  sink(con, split = TRUE)
  assign(".t0", Sys.time(), envir = .GlobalEnv)
  assign(".logcon", con, envir = .GlobalEnv)
  cat(sprintf("== %s  (wbsae %s, data folder: %s)\n", name, as.character(utils::packageVersion("wbsae")), SAEDATA))
}
end_log <- function() {
  cat(sprintf("== done in %.1fs\n", as.numeric(difftime(Sys.time(), .t0, units = "secs"))))
  sink(); close(.logcon)
}

data_files <- function() {
  s <- file.path(SAEDATA, "survey.dta"); c <- file.path(SAEDATA, "census.dta")
  if (file.exists(s) && file.exists(c)) return(list(s = s, c = c, src = "Stata-generated survey.dta / census.dta"))
  s <- file.path(OUT, "survey_r.dta"); c <- file.path(OUT, "census_r.dta")
  if (!(file.exists(s) && file.exists(c)))
    stop("No survey.dta / census.dta in ", SAEDATA, " and no generated data: run do/1_create_data.R first, ",
         "or point SAEDATA to Stata's data folder")
  list(s = s, c = c, src = "R-generated survey_r.dta / census_r.dta")
}
read_dta2 <- function(p) as.data.frame(haven::zap_labels(haven::read_dta(p)))
survey <- function() { f <- data_files(); cat("-- using", f$src, "\n"); read_dta2(f$s) }
import_census <- function(name = "census_mata") {
  out <- file.path(TMP, paste0(name, ".wbsae"))
  sae_data_import(data_files()$c, c("x1", "x2", "hhsize", "pvar"), "HID", "hhid", out, verbose = FALSE)
  out
}
save_csv <- function(df, name) {
  utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
  cat(sprintf("-- saved %s.csv (%d rows)\n", name, nrow(df)))
}
model_out <- function(m, name) {
  if (inherits(m, "sae_lmm")) {
    summary(m)
    parts <- c("ols", if (!is.null(m$fit$alpha)) "alpha", "gls")
    tab <- do.call(rbind, lapply(parts, function(p) { t <- coef_table(m, p); data.frame(model = p, term = rownames(t), t, row.names = NULL) }))
    sc <- as.data.frame(lmm_scalars(m))
  } else {
    print(m)
    f <- m$fit; se <- sqrt(diag(f$V_beta)); z <- f$beta / se
    tab <- data.frame(model = "reml", term = c(m$xvar, "_cons"), coef = f$beta, std_err = se, z = z,
                      p_value = 2 * pnorm(-abs(z)))
    sc <- if (f$twofold) data.frame(`var(area)` = f$sigma2_u, `var(subarea)` = f$sigma2_u2, `var(Residual)` = f$sigma2_e, check.names = FALSE)
          else data.frame(`var(area)` = f$sigma2_u, `var(Residual)` = f$sigma2_e, check.names = FALSE)
    sc$loglik <- f$loglik
  }
  save_csv(tab, paste0(name, "_coef")); save_csv(sc, paste0(name, "_scalars"))
}
show <- function(df, n = 10) {
  print(utils::head(df, n))
  num <- df[vapply(df, is.numeric, TRUE)]
  cat("\nsummary:\n")
  print(data.frame(count = colSums(!is.na(num)), mean = colMeans(num, na.rm = TRUE),
                   std = vapply(num, sd, 0, na.rm = TRUE), min = vapply(num, min, 0, na.rm = TRUE),
                   max = vapply(num, max, 0, na.rm = TRUE)))
}

popx_file <- function() {
  p <- file.path(SAEBENCH, "popX.dta")
  if (file.exists(p)) return(p)
  p <- file.path(BENCH_OUT, "popX_r.dta")
  if (!file.exists(p)) stop("No popX.dta in ", SAEBENCH, ": run bench/1_dataprep.R first")
  p
}
