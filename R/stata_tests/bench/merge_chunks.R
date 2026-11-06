# Combine chunk files results_code_check[_v2]_A-B.csv into results_code_check[_v2]_all.csv.
# Usage: Rscript merge_chunks.R [--nsim 1000]
# Then: Rscript 3_export_bench_table.R <results>/bench/results_code_check_v2_all.csv <results>/bench
#       Rscript 4_figure_bench_mse.R   <results>/bench/results_code_check_v2_all.csv <results>/bench
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
a <- commandArgs(TRUE); i <- match("--nsim", a); NSIM <- if (is.na(i)) 1000 else as.numeric(a[i + 1])
for (prefix in c("results_code_check", "results_code_check_v2")) {
  files <- list.files(BENCH_OUT, pattern = paste0("^", prefix, "_[0-9]+-[0-9]+\\.csv$"), full.names = TRUE)
  if (!length(files)) next
  d <- do.call(rbind, lapply(files, utils::read.csv, check.names = FALSE))
  d <- d[!duplicated(d[c("sim", "Unit")]), ]; d <- d[order(d$sim, d$Unit), ]
  out <- file.path(BENCH_OUT, paste0(prefix, "_all.csv"))
  utils::write.csv(d, out, row.names = FALSE)
  cat(sprintf("merged %d chunk files -> %s  (%d populations)\n", length(files), out, length(unique(d$sim))))
  miss <- setdiff(seq_len(NSIM), d$sim)
  if (length(miss)) cat(sprintf("missing %d populations, e.g. %s -- rerun run_parallel.R to finish them\n",
                                length(miss), paste(head(miss, 10), collapse = " ")))
}
