# R port of bench/4.figure_bench_mse.do: reported vs realized RMSE of FGT0 at 19 lines
# Usage: Rscript 4_figure_bench_mse.R <results.csv> <figdir> [--allow-partial]
args <- commandArgs(TRUE); pos <- args[!startsWith(args, "--")]
if (length(pos) < 2) stop("usage: Rscript 4_figure_bench_mse.R <results.csv> <figdir> [--allow-partial]")
d <- utils::read.csv(pos[1], check.names = FALSE)
L <- length(unique(d$sim))
if (L != 1000 && !"--allow-partial" %in% args) stop(sprintf("expected 1,000 populations, found %d -- refusing to draw", L))
lines <- sub("^avg_fgt0_", "", grep("^avg_fgt0_", names(d), value = TRUE))
if (length(lines) != 19) stop(sprintf("expected 19 poverty lines, found %d", length(lines)))
g <- function(v) mean(sqrt(tapply(v, d$Unit, mean)) * 100)
pdat <- do.call(rbind, lapply(seq_along(lines), function(k) { t <- lines[k]
  data.frame(ptile = 5 * k, real_eb = g((d[[paste0("avg_fgt0_", t)]] - d[[paste0("pov__", t)]])^2),
             rep_eb = g(d[[paste0("mse_avg_fgt0_", t)]]), real_bm = g((d[[paste0("bm_fgt0_", t)]] - d[[paste0("pov__", t)]])^2),
             rep_bm = g(d[[paste0("mse_bm_fgt0_", t)]])) }))
utils::write.csv(pdat, file.path(pos[2], "fig_bench_mse_data.csv"), row.names = FALSE)
draw <- function() {
  op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1)); on.exit(par(op))
  yl <- c(0, max(3, unlist(pdat[-1])))
  for (s in list(c("rep_eb", "real_eb", "Unbenchmarked"), c("rep_bm", "real_bm", "Benchmarked"))) {
    plot(pdat$ptile, pdat[[s[1]]], type = "b", lty = 2, pch = 15, ylim = yl, xaxt = "n",
         xlab = "Poverty line (percentile of welfare)", ylab = if (s[3] == "Unbenchmarked") "RMSE of FGT0 (x100)" else "", main = s[3])
    lines(pdat$ptile, pdat[[s[2]]], type = "b", lty = 1, pch = 16, col = "steelblue")
    axis(1, at = seq(10, 90, 20))
    if (s[3] == "Benchmarked") legend("topright", c("Realized (empirical)", "Reported (bootstrap MSE)"), lty = c(1, 2),
                                       pch = c(16, 15), col = c("steelblue", "black"), bty = "n", cex = 0.8)
  }
}
grDevices::postscript(file.path(pos[2], "fig_bench_mse.eps"), width = 9, height = 4, horizontal = FALSE); draw(); dev.off()
grDevices::pdf(file.path(pos[2], "fig_bench_mse.pdf"), width = 9, height = 4); draw(); dev.off()
print(round(pdat, 3), row.names = FALSE)
cat(sprintf("Wrote %s/fig_bench_mse.eps  (%d populations)\n", pos[2], L))
