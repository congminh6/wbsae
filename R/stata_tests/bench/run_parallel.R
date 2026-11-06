# Run the 1,000-population benchmark in parallel chunks, then merge the results.
# Usage: Rscript run_parallel.R [--workers W] [--nsim 1000] [--mcrep 50] [--bsrep 200] [--fixed-seed]
# Default seeds follow Stata's 2.run_benchmark_sim_v2.do (sae seed 3498743 + z - 1; files results_code_check_v2_*);
# --fixed-seed reproduces the first run (seed 3498743 in every population; files results_code_check_*).
# Splits populations 1..NSIM into W contiguous chunks and runs 2_run_benchmark_sim.R on each in its
# own process (one BLAS thread each). Each chunk writes results_code_check_A-B.csv and a log in
# <results>/bench. Populations are identical to a single sequential run with the same seed.
# Rerun the same command (same --workers) to resume: finished populations are skipped.
# When all chunks finish, merge_chunks.R writes results_code_check_all.csv. Works on Windows.
# Default workers = number of CPU cores minus 1.
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
HERE <- normalizePath(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".")
source(file.path(HERE, "..", "_common.R"))
a <- commandArgs(TRUE)
getopt <- function(k, d) { i <- match(paste0("--", k), a); if (is.na(i)) d else as.numeric(a[i + 1]) }
W <- getopt("workers", max(1, parallel::detectCores() - 1))
FIXED <- "--fixed-seed" %in% a; pre <- if (FIXED) "" else "v2_"
NSIM <- getopt("nsim", 1000); MCREP <- getopt("mcrep", 50); BSREP <- getopt("bsrep", 200)
px <- tryCatch(popx_file(), error = function(e) stop("popX.dta not found in ", SAEBENCH,
  ". Copy Stata's bench folder there, or set SAEBENCH to the folder that holds popX.dta", call. = FALSE))
cat("population file:", px, "\n")
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
step <- ceiling(NSIM / W); lo <- seq(1, NSIM, by = step); hi <- pmin(NSIM, lo + step - 1)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(HERE, "2_run_benchmark_sim.R")
cat(sprintf("running %d chunks: %s\n", length(lo), paste(lo, hi, sep = "-", collapse = ", ")))
cl <- parallel::makeCluster(length(lo))
rc <- parallel::clusterMap(cl, function(l, h, rscript, script, NSIM, MCREP, BSREP, outdir, pre, extra) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  log <- file.path(outdir, sprintf("worker_%s%d-%d.out", pre, l, h))
  system2(rscript, c(shQuote(script), NSIM, MCREP, BSREP, "--from", l, "--to", h, extra), stdout = log, stderr = log)
}, lo, hi, MoreArgs = list(rscript = rscript, script = script, NSIM = NSIM, MCREP = MCREP, BSREP = BSREP,
                           outdir = BENCH_OUT, pre = pre, extra = if (FIXED) "--fixed-seed" else character(0)))
parallel::stopCluster(cl)
bad <- which(vapply(rc, function(x) !identical(as.integer(x), 0L), TRUE))
for (k in bad[!duplicated(vapply(bad, function(k) { f <- file.path(BENCH_OUT, sprintf("worker_%s%d-%d.out", pre, lo[k], hi[k]))
  paste(tail(readLines(f, warn = FALSE), 3), collapse = "\n") }, ""))]) {
  f <- file.path(BENCH_OUT, sprintf("worker_%s%d-%d.out", pre, lo[k], hi[k]))
  cat(sprintf("\n---- end of worker_%d-%d.out ----\n", lo[k], hi[k])); cat(tail(readLines(f, warn = FALSE), 12), sep = "\n")
}
if (length(bad)) stop(sprintf("chunks failed: %s -- see worker_*.out in %s; rerun to resume",
                              paste(lo[bad], hi[bad], sep = "-", collapse = ", "), BENCH_OUT))
system2(rscript, c(shQuote(file.path(HERE, "merge_chunks.R")), "--nsim", NSIM))
