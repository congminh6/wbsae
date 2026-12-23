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

# Set the seed for the calling function only: the session's random-number state is restored
# when that function returns, so a call does not reset the user's own random numbers.
.set_seed <- function(seed, envir = parent.frame()) {
  if (is.null(seed)) return(invisible(NULL))
  genv <- globalenv()
  old <- if (exists(".Random.seed", envir = genv, inherits = FALSE)) get(".Random.seed", envir = genv, inherits = FALSE)
  restore <- function() {
    if (!is.null(old)) assign(".Random.seed", old, envir = genv)
    else if (exists(".Random.seed", envir = genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
  }
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = envir)
  set.seed(seed)
  invisible(NULL)
}

# Area identifiers are matched with the numeric identifiers of the census, so a factor (or
# character) column is converted from its labels; as.numeric() alone would return the factor
# codes.
.num_id <- function(v, name) {
  if (is.null(v)) stop(sprintf("Variable '%s' not found in the data", name))
  if (is.numeric(v)) return(v)
  out <- suppressWarnings(as.numeric(as.character(v)))
  if (any(is.na(out) & !is.na(v)))
    stop(sprintf("The identifier '%s' must be numeric (it is matched with the census identifiers)", name))
  out
}

.dot <- function(z, verbose) {
  if (verbose) {
    cat(".")
    if (z %% 50 == 0) cat(sprintf(" %d\n", z))
  }
}

# allow y to be a formula y ~ x1 + x2 of variable names. Terms are not evaluated (the same names
# are read from the census file), so a transformation such as log(y) or I(x^2) is refused rather
# than silently replaced by the variable it contains.
.parse_yx <- function(y, x) {
  if (inherits(y, "formula")) {
    if (length(y) != 3L) stop("The formula must have a dependent variable: y ~ x1 + x2")
    if (!is.name(y[[2L]]))
      stop(sprintf("The dependent variable in the formula must be a variable name, not %s. Create it as a variable first.",
                   deparse1(y[[2L]])))
    if ("." %in% all.vars(y[[3L]])) stop("'.' is not supported in the formula: please list the covariates")
    tt <- stats::terms(y)
    labs <- attr(tt, "term.labels")
    calls <- lapply(labs, str2lang)
    bad <- labs[!vapply(calls, is.name, logical(1))]
    if (length(bad))
      stop("Covariates in the formula must be variable names, not ", paste(bad, collapse = ", "),
           ". Create them as variables in the survey and the census first.")
    if (attr(tt, "intercept") == 0) stop("A constant is always included: please remove '- 1' or '+ 0' from the formula")
    return(list(y = as.character(y[[2L]]), x = vapply(calls, as.character, "")))
  }
  list(y = y, x = .as_list(x))
}
