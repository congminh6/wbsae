test_that("weighted skewness", {
  x <- c(1, 2, 3, 10); m <- mean(x)
  expect_equal(wskew(x), mean((x - m)^3) / mean((x - m)^2)^1.5)
  expect_equal(wskew(x, c(1, 1, 1, 2)), wskew(c(1, 2, 3, 10, 10)))
})

test_that("bcskew0 gives zero skewness and inverts", {
  set.seed(0); x <- rlnorm(2000, 1, 0.6)
  r <- bcskew0(x)
  expect_lt(abs(wskew(r$values)), 1e-8)
  expect_lt(abs(r$lambda), 0.2)
  expect_equal(inv_boxcox(boxcox(x, r$lambda), r$lambda), x, tolerance = 1e-10)
  expect_error(bcskew0(c(-1, 2, 3)))
})

test_that("lnskew0 positive / negative skew and weights", {
  set.seed(1); x <- rlnorm(3000, 0, 0.8) + 5
  r <- lnskew0(x)
  expect_equal(r$sign, 1); expect_lt(r$gamma, min(x)); expect_lt(abs(wskew(r$values)), 1e-8)
  expect_equal(inv_lnskew(r$values, r$gamma, r$sign), x, tolerance = 1e-10)
  rn <- lnskew0(-x)
  expect_equal(rn$sign, -1); expect_lt(abs(wskew(rn$values)), 1e-8)
  expect_equal(inv_lnskew(rn$values, rn$gamma, rn$sign), -x, tolerance = 1e-10)
  w <- runif(3000, 0.5, 3)
  rw <- lnskew0(x, w)
  expect_lt(abs(wskew(rw$values, w)), 1e-8)
})

test_that("transform round trips", {
  set.seed(3); welfare <- rlnorm(500, 2, 0.5)
  for (o in list(list(lny = TRUE), list(), list(bcox = TRUE), list(lnskew = TRUE), list(lnskew = TRUE, lny = TRUE))) {
    lhs <- if (isTRUE(o$lny)) log(welfare) else welfare
    ft <- do.call(wbsae:::.fit_transform, c(list(lhs), o))
    expect_equal(wbsae:::.to_welfare(ft$tr, ft$values), welfare, tolerance = 1e-8)
    expect_equal(wbsae:::.to_model(ft$tr, welfare), ft$values, tolerance = 1e-8)
  }
  expect_error(sae_transform(bcox = TRUE, lnskew = TRUE))
})

test_that("names and collinearity", {
  expect_equal(pline_name(16.2), "_16_2"); expect_equal(pline_name(100), "_100"); expect_equal(pline_name("pvar"), "_pvar")
  set.seed(0); a <- rnorm(50); b <- rnorm(50)
  expect_equal(wbsae:::.rmcoll(cbind(a, b, a + 2 * b, rep(3, 50)), c("a", "b", "c", "k")), c("a", "b"))
})

test_that("indicator block matches a naive group computation", {
  set.seed(5)
  area <- sort(sample(c(10101, 10102, 10201, 20101, 20102), 400, TRUE))
  y <- rlnorm(400, 2, 0.7); w <- runif(400, 1, 5); pl <- 7
  out <- direct_indicators(y, w, area, c(0, 2), "fgt0 fgt1 fgt2 ge0 ge1 ge2 gini", plines = pl)
  sfx <- pline_name(pl)
  k <- 1
  for (a in c(0, 2)) {
    u <- trunc(area / 10^a)
    for (g in sort(unique(u))) {
      i <- u == g; yy <- y[i]; ww <- w[i]; mu <- sum(ww * yy) / sum(ww); poor <- yy <= pl
      expect_equal(out$Unit[k], g); expect_equal(out$nHHLDs[k], sum(i)); expect_equal(out$Mean[k], mu)
      expect_equal(out[[paste0("avg_fgt0", sfx)]][k], sum(ww * poor) / sum(ww))
      expect_equal(out[[paste0("avg_fgt1", sfx)]][k], sum(ww * poor * (1 - yy / pl)) / sum(ww))
      expect_equal(out[[paste0("avg_fgt2", sfx)]][k], sum(ww * poor * (1 - yy / pl)^2) / sum(ww))
      expect_equal(out$avg_ge0[k], log(mu) - sum(ww * log(yy)) / sum(ww))
      expect_equal(out$avg_ge1[k], sum(ww * yy * log(yy)) / sum(ww * yy) - log(mu))
      expect_equal(out$avg_ge2[k], 0.5 * (sum(ww * yy^2) / sum(ww) / mu^2 - 1))
      expect_equal(out$avg_gini[k], naive_gini(yy, ww))
      k <- k + 1
    }
  }
  nat <- direct_indicators(y, w, area, c(0, 5), "fgt0", plines = pl)
  expect_equal(tail(nat$Unit, 1), 0); expect_equal(tail(nat$nHHLDs, 1), 400)
})

test_that("scalar helpers", {
  y <- c(1, 2, 3, 4); m <- mean(y)
  expect_equal(gini(y), 0.25)
  expect_equal(fgt(y, 3), 0.5)
  expect_equal(fgt(y, 3, alpha = 1), (2 / 3 + 1 / 3) / 4)
  expect_equal(ge(y, alpha = 0), -mean(log(y / m)))
  expect_equal(ge(y, alpha = 1), mean(log(y / m) * y / m))
  expect_equal(ge(y, alpha = 2), 0.5 * mean((y / m)^2 - 1))
  expect_equal(gini(rep(1, 10)), 0, tolerance = 1e-12)
})

test_that("poverty-line vectors, missing welfare, parse_indicators, accumulator", {
  plan <- wbsae:::.agg_plan(c(1, 1, 2, 2), 0)
  b <- wbsae:::.compute_block(c(1, NA, 3, 5), rep(1, 4), plan, "fgt0", list("pv"), list(pv = c(2, 2, 4, 4)))
  expect_equal(b$nind, c(1, 2)); expect_equal(b$vals[, 2], c(1, 0.5))
  expect_equal(indicator_names("fgt0", list("pv", 3.5), "ge1", TRUE), c("Mean", "avg_fgt0_pv", "avg_fgt0_3_5", "avg_ge1", "avg_gini"))
  expect_equal(parse_indicators("FGT0 gini GE2"), list(fgt = "fgt0", ge = "ge2", gini = TRUE))
  expect_equal(parse_indicators(NULL)$fgt, "fgt0")
  expect_error(parse_indicators("theil"))
  acc <- wbsae:::.accumulator(plan, "Mean")
  d <- list(matrix(c(1, 2)), matrix(c(3, 6)), matrix(c(5, 7)))
  for (m in d) acc$add(c(2, 2), m)
  fr <- acc$frame()
  st <- sapply(d, as.vector)
  expect_equal(fr$Mean, rowMeans(st)); expect_equal(fr$StdErr, apply(st, 1, sd)); expect_true(all(fr$nSim == 3))
})

test_that("Stata percentiles and the 'mean' indicator", {
  expect_equal(stata_pctile(1:20000, 25), 5000.5)
  expect_equal(stata_pctile(c(3, 1, 2), 50), 2)
  expect_equal(stata_pctile(1:4, 50, c(1, 1, 1, 5)), 4)
  expect_equal(stata_pctile(5, 10), 5)
  expect_equal(parse_indicators("mean fgt0")$fgt, "fgt0")
})
