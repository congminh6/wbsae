# Weighted OLS of the first stage (Mata _f_wols).
.VCE_CODES <- c(none = 0L, robust = 1L, cluster = 2L, ell = 3L)

# vce: 0 none, 1 robust, 2 cluster (by codes), 3 PovMap/ELL.  X includes the constant (last column).
.wols <- function(y, X, w, codes = NULL, vce = 1L, bs = FALSE) {
  n <- nrow(X); k <- ncol(X)
  xwx <- .invsym(crossprod(X, w * X))
  b <- as.vector(xwx %*% crossprod(X, w * y))
  res <- as.vector(y - X %*% b)
  swrr <- sum(w * res^2)
  mse <- swrr / mean(w) / (n - k)
  out <- list(b = b, V = NULL, resid = res, mse = mse, r2 = NA_real_, F = NA_real_, r2_a = NA_real_,
              N = n, df_m = k - 1)
  if (bs) return(out)
  G <- if (is.null(codes)) 1 else length(unique(codes))
  if (vce == 0) {
    V <- swrr * xwx / (n - k)
  } else if (vce == 1 || (vce == 2 && G < 2)) {
    s <- (w * res) * X
    V <- (n / (n - k)) * xwx %*% crossprod(s) %*% xwx
  } else if (vce == 2) {
    S <- rowsum((w * res) * X, codes)
    V <- ((n - 1) / (n - k)) * (G / (G - 1)) * xwx %*% crossprod(S) %*% xwx
  } else if (vce == 3) {
    V <- xwx %*% crossprod(X, w^2 * X) %*% xwx * mse
  } else stop("vce must be 0 (none), 1 (robust), 2 (cluster) or 3 (ell)")
  ybar <- sum(w * y) / sum(w)
  r2 <- 1 - swrr / sum(w * (y - ybar)^2)
  df <- k - 1
  out$V <- V
  out$r2 <- r2
  out$F <- if (df > 0) (r2 / (1 - r2)) * ((n - k) / df) else NA_real_
  out$r2_a <- 1 - ((n - 1) / (n - k)) * (1 - r2)
  out
}
