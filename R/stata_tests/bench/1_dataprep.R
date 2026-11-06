# R port of bench/1.dataprep.do: builds the 120,000-household population popX.
# Writes popX_r.dta and plines.csv to the bench results folder (never over Stata's popX.dta;
# 2_run_benchmark_sim.R uses Stata's popX.dta whenever it exists). The 99+99 constant poverty-line
# columns (pline_*, plinee_*) go to plines.csv instead of being repeated on every row;
# groupfunction's PSU means / area variance of XB are not created because no later step uses them.
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else ".", "..", "_common.R"))
start_log("bench_1_dataprep", BENCH_OUT)
set.seed(734137)
numobs <- 120000; areasize <- 3000; psusize <- 200
sig_psu <- 0.1; sig_area <- 0.15; sig_eps <- 0.5
nareas <- numobs / areasize; npsu <- areasize / psusize
region <- integer(nareas); region[order(runif(nareas))] <- ceiling(seq_len(nareas) / 10)
a <- rep(seq_len(nareas), each = npsu * psusize)
p <- rep(rep(seq_len(npsu), each = psusize), nareas)
df <- data.frame(area = a, region = region[a], psu = p, hhid = seq_len(numobs))
df$x1 <- as.integer(runif(numobs) <= 0.3 + .5 * a / nareas + 0.2 * p / npsu)
df$x2 <- as.integer(runif(numobs) <= 0.2)
df$x3 <- as.integer(runif(numobs) <= 0.1 + .2 * a / nareas)
df$x4 <- as.integer(runif(numobs) <= 0.5 + 0.3 * a / nareas + 0.1 * p / npsu)
df$x5 <- round(pmax(1, rpois(numobs, 3) * (1 - .1 * a / nareas)))
df$x6 <- as.integer(runif(numobs) <= 0.4)
df$x7 <- rpois(numobs, 3) * (p / npsu - a / nareas + runif(numobs))
for (r in 1:4) df[[paste0("lareg", r)]] <- as.integer(df$region == r)
df$XB <- with(df, 3 + .09 * x1 - .04 * x2 - 0.09 * x3 + 0.4 * x4 - 0.25 * x5 + 0.1 * x6 + 0.33 * x7 + 0.25 * lareg4 - 0.1 * lareg1)
df$area_1st <- as.integer(!duplicated(df$area))
df$psu_1st <- as.integer(!duplicated(df[c("area", "psu")]))
df$hhsize <- 1
Y <- df$XB + rnorm(nareas, 0, sig_area)[a] + rnorm(nareas * npsu, 0, sig_psu)[(a - 1) * npsu + p] + rnorm(numobs, 0, sig_eps)
pl <- data.frame(z = 1:99, pline = sapply(1:99, function(z) stata_pctile(Y, z)),
                 plinee = sapply(1:99, function(z) stata_pctile(exp(Y), z)))
utils::write.csv(pl, file.path(BENCH_OUT, "plines.csv"), row.names = FALSE)
psus <- unique(df[c("region", "area", "psu")])
pick <- do.call(rbind, lapply(split(psus, psus$region), function(g) g[sample.int(nrow(g), 60), ]))
key <- paste(df$area, df$psu)
df$sample_psu <- as.integer(key %in% paste(pick$area, pick$psu))
df$uni <- runif(numobs)
o <- order(df$area, df$psu, df$uni)
rk <- integer(numobs); rk[o] <- ave(seq_along(o), key[o], FUN = seq_along)
df$selected <- as.integer(rk <= 15 & df$sample_psu == 1)
haven::write_dta(df, file.path(BENCH_OUT, "popX_r.dta"))
cat(sprintf("popX: %d households, %d areas, %d sampled households in %d PSUs\n", nrow(df), length(unique(df$area)),
            sum(df$selected), nrow(unique(df[df$selected == 1, c("area", "psu")]))))
print(pl[pl$z %in% c(5, 25, 50, 75, 95), ], row.names = FALSE)
end_log()
