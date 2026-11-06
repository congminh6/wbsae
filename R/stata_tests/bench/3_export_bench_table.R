# R port of bench/3.export_bench_table.do: writes table_bench_rows.tex
# Usage: Rscript 3_export_bench_table.R <results.csv> <texdir> [--allow-partial]
args <- commandArgs(TRUE); pos <- args[!startsWith(args, "--")]
if (length(pos) < 2) stop("usage: Rscript 3_export_bench_table.R <results.csv> <texdir> [--allow-partial]")
d <- utils::read.csv(pos[1], check.names = FALSE)
stopifnot(all(c("sim", "Unit", "Mean", "bm_Mean", "mse_Mean", "mse_bm_Mean", "true_Mean") %in% names(d)))
L <- length(unique(d$sim))
if (L != 1000 && !"--allow-partial" %in% args) stop(sprintf("expected 1,000 populations, found %d -- refusing to write", L))
lines <- sub("^avg_fgt0_", "", grep("^avg_fgt0_", names(d), value = TRUE))
if (length(lines) != 19) stop(sprintf("expected 19 poverty lines, found %d", length(lines)))
rows <- character(0)
for (k in 1:5) {
  t <- lines[c(2, 5, 10, 15, 18)[k]]; p <- c(10, 25, 50, 75, 90)[k]
  zline <- as.numeric(gsub("_", ".", t))
  e_eb <- d[[paste0("avg_fgt0_", t)]] - d[[paste0("pov__", t)]]
  e_bm <- d[[paste0("bm_fgt0_", t)]] - d[[paste0("pov__", t)]]
  g <- function(v) tapply(v, d$Unit, mean)
  q <- c(mean(abs(g(e_eb)) * 100), mean(sqrt(g(e_eb^2)) * 100), mean(sqrt(g(d[[paste0("mse_avg_fgt0_", t)]])) * 100),
         mean(abs(g(e_bm)) * 100), mean(sqrt(g(e_bm^2)) * 100), mean(sqrt(g(d[[paste0("mse_bm_fgt0_", t)]])) * 100))
  rows <- c(rows, sprintf("%dth (%4.1f) & %s \\\\", p, zline, paste(sprintf("%5.2f", q), collapse = " & ")))
}
writeLines(rows, file.path(pos[2], "table_bench_rows.tex"))
cat(rows, sep = "\n"); cat(sprintf("Wrote %s/table_bench_rows.tex  (%d populations)\n", pos[2], L))
