# Literal, loop-based translations of the Mata routines used to check the vectorised code,
# plus shared test data.

panels <- function(codes) {
  st <- which(c(TRUE, codes[-1] != codes[-length(codes)]))
  en <- c(st[-1] - 1, length(codes))
  Map(c, st, en)
}
wmean <- function(x, w) if (is.matrix(x)) colSums(x * w) / sum(w) else sum(x * w) / sum(w)

naive_wols <- function(y, x, wt, info, vce) {
  n <- nrow(x); k <- ncol(x)
  xwx <- solve(t(x) %*% diag(wt) %*% x)
  b <- xwx %*% (t(x) %*% (wt * y))
  res <- as.vector(y - x %*% b)
  mse <- sum(res * wt * res) / mean(wt) / (n - k)
  if (vce == 0) V <- sum(res * wt * res) * xwx / (n - k)
  if (vce == 1) { s <- (wt * res) * x; V <- (n / (n - k)) * xwx %*% (t(s) %*% s) %*% xwx }
  if (vce == 2) {
    M <- matrix(0, k, k)
    for (p in info) { i <- p[1]:p[2]; we <- outer(wt[i] * res[i], wt[i] * res[i]); M <- M + t(x[i, , drop = FALSE]) %*% we %*% x[i, , drop = FALSE] }
    N <- length(info)
    V <- ((n - 1) / (n - k)) * (N / (N - 1)) * xwx %*% M %*% xwx
  }
  if (vce == 3) V <- xwx %*% (t(x) %*% diag(wt^2) %*% x) %*% xwx * mse
  list(b = as.vector(b), V = V, mse = mse)
}

naive_henderson <- function(y, x, wt, ehat, info) {
  R <- length(info); k <- ncol(x)
  xdm <- x * 0; ydm <- y * 0
  sumw <- sumw2 <- ebar <- numeric(R); xbar <- matrix(0, R, k); sw2 <- 0
  for (i in seq_len(R)) {
    j <- info[[i]][1]:info[[i]][2]
    sw2 <- sw2 + sum(wt[j]^2) / sum(wt[j])
    ydm[j] <- y[j] - wmean(y[j], wt[j])
    xbar[i, ] <- wmean(x[j, , drop = FALSE], wt[j])
    xdm[j, ] <- sweep(x[j, , drop = FALSE], 2, xbar[i, ])
    sumw[i] <- sum(wt[j]); sumw2[i] <- sum(wt[j]^2); ebar[i] <- wmean(ehat[j], wt[j])
  }
  keep <- !apply(abs(xdm) < 1e-12, 2, all)
  xdm <- xdm[, keep, drop = FALSE]
  sxdmw <- solve(t(xdm) %*% diag(wt) %*% xdm); sxdmw2 <- t(xdm) %*% diag(wt^2) %*% xdm
  yxdmw <- colSums((wt * ydm) * xdm)
  sxw <- solve(t(x) %*% diag(wt) %*% x); sxw2 <- t(x) %*% diag(wt^2) %*% x
  sse <- sum(wt * ydm^2) - as.numeric(yxdmw %*% sxdmw %*% yxdmw)
  t2 <- sum(diag(sxdmw %*% sxdmw2)); t3 <- sum(diag(sxw %*% sxw2))
  t4 <- sum(diag(sxw %*% (t(xbar) %*% diag(sumw^2) %*% xbar)))
  s2e <- sse / (sum(wt) - sw2 - t2)
  xwy <- t(x) %*% (wt * y)
  s2u <- (sum(wt * y^2) - as.numeric(t(xwy) %*% sxw %*% xwy) - (sum(wt) - t3) * s2e) / (sum(wt) - t4)
  list(s2e = s2e, s2u = s2u)
}

naive_gls <- function(y, x, wt, sig_e, sig_n, info) {
  k <- ncol(x); A <- B <- matrix(0, k, k); cvec <- numeric(k)
  for (p in info) {
    j <- p[1]:p[2]; m <- length(j)
    v <- diag(sig_e[j], m) + matrix(sig_n, m, m)
    cv <- solve(diag(sig_e[j] / wt[j], m) + (sum(wt[j]) / sum(wt[j]^2)) * matrix(sig_n, m, m))
    xt <- t(x[j, , drop = FALSE]) %*% cv
    A <- A + xt %*% x[j, , drop = FALSE]; cvec <- cvec + xt %*% y[j]; B <- B + xt %*% v %*% cv %*% x[j, , drop = FALSE]
  }
  inv <- solve(A)
  list(b = as.vector(inv %*% cvec), V = inv %*% B %*% inv)
}

naive_ebmatch <- function(sigeta, wt, sigeps, info, res) {
  t(vapply(info, function(p) {
    j <- p[1]:p[2]
    alf <- (wt[j] / sigeps[j]) / sum(wt[j] / sigeps[j])
    g <- sigeta / (sigeta + (sum(wt[j]^2) / (sum(wt[j]) * sum(wt[j] / sigeps[j]))))
    c(g * sum(res[j] * alf), sigeta - g^2 * (sigeta + sum(sigeps[j] * alf^2)))
  }, c(0, 0)))
}

naive_ell_sigeta <- function(uch, wt, info) {
  N <- length(info); wc <- ucdot <- nc <- tau2c <- numeric(N)
  for (a in seq_len(N)) {
    j <- info[[a]][1]:info[[a]][2]
    wc[a] <- sum(wt[j]) / sum(wt); ucdot[a] <- wmean(uch[j], wt[j]); nc[a] <- length(j)
    ech <- uch[j] - ucdot[a]
    tau2c[a] <- sum((ech - mean(ech))^2) / (nc[a] * (nc[a] - 1))
  }
  num1 <- sum(wc * (ucdot - wmean(ucdot, wc))^2); num2 <- sum(wc * tau2c * (1 - wc)); den <- sum(wc * (1 - wc))
  s2 <- max((num1 - num2) / den, 0)
  v <- sum(2 * (((wc / den)^2) * (s2^2 + tau2c^2 + 2 * s2 * tau2c) + (((wc * (1 - wc)) / den)^2) * (tau2c^2 / (nc - 1))))
  c(s2, v)
}

naive_gini <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]
  xw <- x * w; rxw <- cumsum(xw) - xw / 2
  1 - 2 * ((sum(rxw * w) / sum(x * w)) / sum(w))
}

dense_reml <- function(y, X, area, sub, se, s1, s2) {
  n <- length(y); p <- ncol(X)
  Z1 <- outer(area, unique(area), "==") * 1
  V <- se * diag(n) + s1 * Z1 %*% t(Z1)
  if (!is.null(sub)) { Z2 <- outer(sub, unique(sub), "==") * 1; V <- V + s2 * Z2 %*% t(Z2) }
  Vi <- solve(V); XVX <- t(X) %*% Vi %*% X
  b <- solve(XVX, t(X) %*% Vi %*% y); r <- y - X %*% b
  list(ll = -0.5 * (determinant(V)$modulus + determinant(XVX)$modulus + as.numeric(t(r) %*% Vi %*% r) + (n - p) * log(2 * pi)),
       b = as.vector(b), V = V)
}

# Shared test data (POP, SVY, CEN, SPOP, SSVY, SCEN, ...) are loaded from the Stata fixtures
# in helper-stata.R, so the R and Python suites use the same households.
