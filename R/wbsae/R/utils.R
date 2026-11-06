# Small numerical helpers shared across the package.

.INV_METHODS <- c("invsym", "luinv", "luinv_la", "cholinv", "cholinv_la")

# Validate the matrix-inversion option (kept for Stata compatibility). The per-area GLS
# matrices are inverted in closed form, so every method gives identical results.
.check_method <- function(method) {
  m <- tolower(if (is.null(method)) "invsym" else method)
  if (!m %in% .INV_METHODS)
    stop("You've specified matrix inversion method which is not allowed: ", method,
         "; use one of ", paste(.INV_METHODS, collapse = ", "))
  m
}

.as_list <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.character(x) && length(x) == 1) return(strsplit(trimws(x), "\\s+")[[1]][nzchar(strsplit(trimws(x), "\\s+")[[1]])])
  x
}

# Stata strofreal() (%9.0g)
.strofreal <- function(x) {
  x <- as.numeric(x)
  if (x == round(x) && abs(x) < 1e9) return(format(x, scientific = FALSE))
  s <- formatC(x, digits = 7, format = "g")
  s <- trimws(s)
  if (grepl("e", s)) {
    parts <- strsplit(s, "e")[[1]]
    ex <- parts[2]
    sgn <- substr(ex, 1, 1)
    dig <- sub("^0+", "", substr(ex, 2, nchar(ex)))
    if (nchar(dig) < 2) dig <- formatC(dig, width = 2, flag = "0")
    s <- paste0(parts[1], "e", sgn, dig)
  }
  s
}

# Stata strtoname()
.strtoname <- function(s) {
  out <- gsub("[^A-Za-z0-9_]", "_", s)
  if (!nzchar(out) || !grepl("^[A-Za-z_]", out)) out <- paste0("_", out)
  substr(out, 1, 32)
}

#' Suffix of output columns for a poverty line
#'
#' @description Reproduces Stata's \code{strtoname(strofreal(z))}: the line value printed with
#'   up to seven significant digits, with invalid characters replaced by \code{_}.
#' @param pl Numeric line, or the name of a poverty-line variable.
#' @return A string, e.g. \code{"_16_57419"} for 16.574192 or \code{"_pvar"} for \code{"pvar"}.
#' @examples
#' pline_name(16.574192)
#' pline_name("pvar")
#' @export
pline_name <- function(pl) {
  if (is.character(pl)) return(paste0("_", pl))
  .strtoname(.strofreal(pl))
}

# Inverse of a symmetric matrix; generalized inverse (zeroing dependent columns) if singular.
.invsym <- function(a) {
  a <- 0.5 * (a + t(a))
  inv <- tryCatch(solve(a), error = function(e) NULL)
  if (!is.null(inv) && all(is.finite(inv)) && kappa(a, exact = FALSE) < 1e14) return(inv)
  k <- nrow(a)
  keep <- integer(0)
  for (j in seq_len(k)) {
    cand <- c(keep, j)
    sub <- a[cand, cand, drop = FALSE]
    if (qr(sub, tol = 1e-10)$rank == length(cand)) keep <- cand
  }
  out <- matrix(0, k, k)
  if (length(keep)) out[keep, keep] <- solve(a[keep, keep, drop = FALSE])
  out
}

# Drop collinear regressors (Stata _rmcoll, forcedrop); the constant is always in the model.
.rmcoll <- function(X, names, tol = 1e-9) {
  X <- as.matrix(X)
  n <- nrow(X)
  basis <- list(rep(1 / sqrt(n), n))
  keep <- integer(0)
  for (j in seq_len(ncol(X))) {
    v <- X[, j]
    nv <- sqrt(sum(v^2))
    if (nv == 0) next
    r <- v
    for (pass in 1:2) for (b in basis) r <- r - sum(b * r) * b
    if (sqrt(sum(r^2)) > tol * nv) {
      basis[[length(basis) + 1]] <- r / sqrt(sum(r^2))
      keep <- c(keep, j)
    }
  }
  names[keep]
}

# Codes (1..G) of contiguous runs of a sorted id vector; ids and start positions
.group_codes <- function(ids) {
  n <- length(ids)
  if (n == 0) return(list(codes = integer(0), ids = ids, starts = integer(0)))
  change <- c(TRUE, ids[-1] != ids[-n])
  codes <- cumsum(change)
  list(codes = codes, ids = ids[change], starts = which(change))
}

.trunc_id <- function(ids, digits) trunc(as.numeric(ids) / 10^digits)

# group sums of a vector or matrix by integer codes 1..G (rows ordered by code)
.gsum <- function(x, codes, G) {
  if (is.matrix(x)) {
    out <- matrix(0, G, ncol(x))
    rs <- rowsum(x, codes, reorder = TRUE)
    out[as.integer(rownames(rs)), ] <- rs
    return(out)
  }
  out <- numeric(G)
  rs <- rowsum(x, codes, reorder = TRUE)
  out[as.integer(rownames(rs))] <- rs[, 1]
  out
}

# n draws (rows) of N(mean, V) via Cholesky
.chol_draw <- function(n, mean, V) {
  V <- 0.5 * (V + t(V))
  L <- tryCatch(t(chol(V)), error = function(e) {
    ev <- eigen(V, symmetric = TRUE)
    ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values))
  })
  z <- matrix(stats::rnorm(n * length(mean)), n, length(mean))
  sweep(z %*% t(L), 2, mean, "+")
}

.cols <- function(df, names) {
  if (!length(names)) return(NULL)
  m <- as.matrix(as.data.frame(lapply(df[names], as.numeric)))
  colnames(m) <- names
  m
}

.set_seed <- function(seed) if (!is.null(seed)) set.seed(seed)

.dot <- function(z, verbose) {
  if (verbose) {
    cat(".")
    if (z %% 50 == 0) cat(sprintf(" %d\n", z))
  }
}

# allow y to be a formula y ~ x1 + x2
.parse_yx <- function(y, x) {
  if (inherits(y, "formula")) {
    tt <- stats::terms(y)
    return(list(y = all.vars(y)[1], x = attr(tt, "term.labels")))
  }
  list(y = y, x = .as_list(x))
}
