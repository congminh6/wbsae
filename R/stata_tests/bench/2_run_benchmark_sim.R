# R port of bench/2.run_benchmark_sim.do (design-based check of benchmarked H3 CensusEB).
# Usage: Rscript 2_run_benchmark_sim.R [NSIM] [MCREP] [BSREP] [--from A --to B] [--fixed-seed]   (defaults 1000 50 200)
# Seeds, as in Stata's 2.run_benchmark_sim_v2.do: population z's sae_sim_h3 call uses seed 3498743 + z - 1, so
# Monte Carlo and bootstrap draws differ across populations; results go to results_code_check_v2*.csv.
# --fixed-seed: seed 3498743 in every call (as v1 / sae's default); results go to results_code_check*.csv.
# Appends to <results>/bench/results_code_check.csv; populations already there are skipped (resumable).
# --from/--to run only populations A..B and write results_code_check_A-B.csv. All errors come from one
# seeded stream drawn in order 1..NSIM, so chunks give exactly the same populations as a single run;
# run_parallel.R launches the chunks and merge_chunks.R combines them.
# Uses Stata's popX.dta (SAEBENCH) when present: same X's, sample and poverty lines as the Stata run.
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
.a <- commandArgs(TRUE); opt <- list()
FIXED <- "--fixed-seed" %in% .a; .a <- .a[.a != "--fixed-seed"]
for (k in c("from", "to")) { i <- match(paste0("--", k), .a); if (!is.na(i)) { opt[[k]] <- as.numeric(.a[i + 1]); .a <- .a[-c(i, i + 1)] } }
args <- as.numeric(.a)
NSIM <- if (length(args) >= 1) args[1] else 1000
MCREP <- if (length(args) >= 2) args[2] else 50
BSREP <- if (length(args) >= 3) args[3] else 200
ZFROM <- if (is.null(opt$from)) 1 else opt$from; ZTO <- if (is.null(opt$to)) NSIM else opt$to
tag <- paste0(if (FIXED) "" else "_v2", if (length(opt)) sprintf("_%d-%d", ZFROM, ZTO) else "")
sig_psu <- 0.1; sig_area <- 0.15; sig_eps <- 0.5
start_log(paste0("bench_2_run_benchmark_sim", tag), BENCH_OUT)
set.seed(346478)
px <- popx_file(); cat("-- population file:", px, "\n")
pop0 <- read_dta2(px)
if ("plinee_5" %in% names(pop0)) {            # Stata's popX: sum plinee_`i' ; r(mean)
  thelines <- vapply(seq(5, 95, 5), function(i) mean(pop0[[paste0("plinee_", i)]]), 0)
  pop0 <- pop0[!startsWith(names(pop0), "pline")]
} else {
  pl <- utils::read.csv(file.path(BENCH_OUT, "plines.csv"))
  thelines <- pl$plinee[match(seq(5, 95, 5), pl$z)]
}
X <- c("x1", "x2", "x3", "x4", "x5", "x6", "x7", "lareg4", "lareg1")
resfile <- file.path(BENCH_OUT, paste0("results_code_check", tag, ".csv"))
done <- if (file.exists(resfile)) unique(utils::read.csv(resfile)$sim) else numeric(0)
census <- file.path(TMP, paste0("census_bench", tag, ".wbsae"))
a <- pop0$area; pidx <- (pop0$area - 1) * 15 + pop0$psu
pop0$HID <- as.numeric(paste0(pop0$region, ifelse(pop0$area < 10, "0", ""), pop0$area))
cat("sae seed:", if (FIXED) "3498743 in every population" else "3498743 + z - 1", "\n")
cat(sprintf("populations %d-%d of %d, mcrep(%d) bsrep(%d); lines: %s\n", ZFROM, ZTO, NSIM, MCREP, BSREP, paste(round(thelines, 4), collapse = " ")))
for (z in seq_len(ZTO)) {
  eta_a <- rnorm(max(a), 0, sig_area)[a]
  eta_p <- rnorm(max(pidx), 0, sig_psu)[pidx]
  eps <- rnorm(nrow(pop0), 0, sig_eps); eps_s <- rnorm(nrow(pop0), 0, sig_eps)
  pop_stream <- .Random.seed     # sae_sim_h3 re-seeds the global RNG (seed = 3498743, as Stata's sae sim
                                 # does); keep the population stream separate so populations stay independent
  if (z < ZFROM || z %in% done) next
  pop <- pop0
  pop$Y <- pop$XB + eta_a + eta_p + eps
  pop$Y_s <- ifelse(pop$selected == 1, pop$XB + eta_a + eta_p + eps_s, NA)
  true <- data.frame(Unit = sort(unique(pop$HID)))
  for (ll in thelines) true[[paste0("pov_", pline_name(ll))]] <- as.vector(tapply(pop$Y < log(ll), pop$HID, mean))
  true$true_Mean <- as.vector(tapply(exp(pop$Y), pop$HID, mean))
  if (!file.exists(census)) sae_data_import(pop, c(X, "hhsize"), "HID", "hhid", census, verbose = FALSE)
  svy <- pop[pop$selected == 1, ]
  r <- sae_sim_h3(svy, "Y_s", X, "HID", mcrep = MCREP, bsrep = BSREP, matin = census, indicators = "mean fgt0",
                  aggids = 0, pwcensus = "hhsize", uniqid = "hhid", plines = thelines, benchmarklevel = 4,
                  bmindicator = "mean fgt0", wbm = "hhsize", lny = TRUE,
                  seed = if (FIXED) 3498743 else 3498743 + z - 1)
  assign(".Random.seed", pop_stream, envir = globalenv())
  out <- r$estimates; out$sim <- z; out$saeseed <- if (FIXED) 3498743 else 3498743 + z - 1
  out <- merge(out, true, by = "Unit", all.x = TRUE)
  utils::write.table(out, resfile, sep = ",", row.names = FALSE, col.names = !file.exists(resfile), append = file.exists(resfile))
  m <- pline_name(thelines[10])
  cat(sprintf("done with sim %d  (avg fgt0 at median line = %.4f, true = %.4f)\n", z, mean(out[[paste0("avg_fgt0", m)]]),
              mean(out[[paste0("pov_", m)]])))
}
end_log()
