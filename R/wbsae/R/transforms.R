# Zero-skewness transformations of the dependent variable (Stata bcskew0 / lnskew0 / lnskew0w).
# Roots are found to machine precision (Stata stops at |skewness| < 0.001), so lambda / k can
# differ from Stata in the 3rd-4th decimal.

#' Skewness as computed by Stata
#'
#' @param x Numeric vector.
#' @param w Optional weights (analytic weights).
#' @return The skewness \eqn{m_3 / m_2^{3/2}} with weighted central moments, as reported by
#'   \code{summarize, detail}.
#' @seealso \code{\link{bcskew0}}, \code{\link{lnskew0}}
#' @examples
#' wskew(exp(rnorm(1000)))
#' @export
wskew <- function(x, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  m <- sum(w * x) / sum(w)
  d <- x - m
  (sum(w * d^3) / sum(w)) / (sum(w * d^2) / sum(w))^1.5
}

#' Box-Cox transformation and its inverse
#'
#' @param x Positive values.
#' @param y Transformed values.
#' @param lam Parameter \eqn{\lambda}; \eqn{|\lambda| < 10^{-12}} gives the log.
#' @return \code{boxcox}: \eqn{(x^\lambda - 1)/\lambda}. \code{inv_boxcox}:
#'   \eqn{(\lambda y + 1)^{1/\lambda}} (\code{NaN} where \eqn{\lambda y + 1 < 0}).
#' @seealso \code{\link{bcskew0}}
#' @examples
#' x <- c(1, 5, 20)
#' inv_boxcox(boxcox(x, -0.04), -0.04)
#' @export
boxcox <- function(x, lam) if (abs(lam) < 1e-12) log(x) else (x^lam - 1) / lam

#' @rdname boxcox
#' @export
inv_boxcox <- function(y, lam) if (abs(lam) < 1e-12) exp(y) else suppressWarnings((y * lam + 1)^(1 / lam))

#' Zero-skewness Box-Cox transformation (Stata bcskew0)
#'
#' @description Finds \eqn{\lambda} such that \eqn{(x^\lambda - 1)/\lambda} has zero skewness,
#'   and returns the transformed variable. The \code{bcox} option of the simulation functions
#'   uses it.
#' @param x Strictly positive numeric vector (missing values are kept as \code{NA}).
#' @param weights Optional weights for the skewness.
#' @details The root is found to machine precision with \code{\link{uniroot}}. Stata's
#'   \code{bcskew0} stops iterating when the absolute skewness falls below 0.001, so its
#'   \eqn{\lambda} may differ from this one in the third or fourth significant digit.
#' @return A list with \code{values} (transformed vector), \code{lambda} and \code{skewness}
#'   (the skewness at the solution, about 0).
#' @seealso \code{\link{lnskew0}}, \code{\link{boxcox}}, \code{\link{wskew}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' b <- bcskew0(pop$E_Y)
#' b$lambda
#' wskew(b$values)
#' @export
bcskew0 <- function(x, weights = NULL) {
  ok <- is.finite(x)
  xo <- x[ok]
  w <- if (is.null(weights)) NULL else weights[ok]
  if (any(xo <= 0)) stop("bcskew0: the variable must be strictly positive. I cannot transform the dependent variable. Please revise.")
  f <- function(L) wskew(boxcox(xo, L), w)
  lo <- -2; hi <- 2; it <- 0
  while (f(lo) * f(hi) > 0 && it < 30) { lo <- lo * 1.6; hi <- hi * 1.6; it <- it + 1 }
  if (!is.finite(f(lo) * f(hi)) || f(lo) * f(hi) > 0) stop("I cannot transform the dependent variable. Please revise.")
  lam <- stats::uniroot(f, c(lo, hi), tol = 1e-13)$root
  out <- rep(NA_real_, length(x))
  out[ok] <- boxcox(xo, lam)
  list(values = out, lambda = lam, skewness = f(lam))
}

#' Zero-skewness log-shift transformation (Stata lnskew0 / lnskew0w)
#'
#' @description Finds \eqn{k} such that \eqn{\ln(\pm x - k)} has zero skewness and returns the
#'   transformed variable. The sign is negative for a negatively skewed \code{x}. With
#'   \code{weights} the skewness is weighted, as in the \code{lnskew0w} command shipped with
#'   \code{sae}. The \code{lnskew} and \code{lnskew_w} options of the simulation functions use it.
#' @param x Numeric vector (missing values are kept as \code{NA}).
#' @param weights Optional weights (\code{lnskew0w}).
#' @details The root is found to machine precision. Stata stops iterating when the absolute
#'   skewness falls below 0.001, so its \eqn{k} may differ from this one in the fourth or fifth
#'   significant digit.
#' @return A list with \code{values}, \code{gamma} (\eqn{k}, Stata's \code{r(gamma)}),
#'   \code{sign} (+1 or -1) and \code{skewness}.
#' @seealso \code{\link{bcskew0}}, \code{\link{inv_lnskew}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' l <- lnskew0(pop$E_Y)
#' l$gamma
#' all.equal(inv_lnskew(l$values, l$gamma, l$sign), pop$E_Y)
#' @export
lnskew0 <- function(x, weights = NULL) {
  ok <- is.finite(x)
  xo <- x[ok]
  if (length(xo) < 3) stop("lnskew0: insufficient observations")
  w <- if (is.null(weights)) rep(1, length(xo)) else weights[ok]
  mn <- min(xo); mx <- max(xo)
  if (mn == mx) stop("lnskew0: no variance")
  rng <- mx - mn
  z <- (xo - mn) / rng
  sgn <- 1
  if (wskew(xo, w) < 0) { z <- -z; sgn <- -1 }
  zmin <- min(z)
  f <- function(t) wskew(log(z - (zmin - exp(t))), w)
  if (!(f(-25) < 0 && f(25) > 0) && !(f(25) < 0 && f(-25) > 0))
    stop("I cannot transform the dependent variable. Please revise.")
  t <- stats::uniroot(f, c(-25, 25), tol = 1e-13)$root
  g_std <- zmin - exp(t)
  gamma <- sgn * mn + g_std * rng
  out <- rep(NA_real_, length(x))
  out[ok] <- log(sgn * xo - gamma)
  list(values = out, gamma = gamma, sign = sgn, skewness = f(t))
}

#' Inverse of the log-shift transformation
#'
#' @param y Transformed values \eqn{\ln(\pm x - k)}.
#' @param gamma The shift \eqn{k}.
#' @param sign +1 or -1, as returned by \code{\link{lnskew0}}.
#' @return \eqn{\pm(e^y + k)}.
#' @seealso \code{\link{lnskew0}}
#' @examples
#' inv_lnskew(log(c(10, 20) - 0.5), 0.5)
#' @export
inv_lnskew <- function(y, gamma, sign = 1) sign * (exp(y) + gamma)

#' Transformation of the dependent variable used by the simulation functions
#'
#' @description Creates the object that the simulation functions use to back-transform
#'   simulated values to welfare. It is returned in \code{$transform} by
#'   \code{\link{sae_sim_h3}}, \code{\link{sae_sim_reml}} and \code{\link{sae_sim_reml2}}.
#' @param lny Model \eqn{\ln(welfare)}.
#' @param bcox Model the Box-Cox transform of welfare (of \eqn{\ln(welfare)} when \code{lny}).
#' @param lnskew Model \eqn{\ln(welfare - k)}.
#' @param lam \eqn{\lambda} (Box-Cox) or \eqn{k} (log-shift).
#' @param sign Sign of the log-shift.
#' @return An object of class \code{sae_transform}: a list with the arguments.
#' @examples
#' sae_transform(bcox = TRUE, lam = -0.037)
#' @export
sae_transform <- function(lny = FALSE, bcox = FALSE, lnskew = FALSE, lam = NULL, sign = 1) {
  if (bcox && lnskew) stop("lnskew option can't be used with bcox option")
  structure(list(lny = lny, bcox = bcox, lnskew = lnskew, lam = lam, sign = sign), class = "sae_transform")
}

# fit the transformation on the survey lhs: returns list(tr, values)
.fit_transform <- function(lhs, lny = FALSE, bcox = FALSE, lnskew = FALSE, weights = NULL) {
  tr <- sae_transform(lny, bcox, lnskew)
  if (bcox) {
    r <- bcskew0(lhs)
    tr$lam <- r$lambda
    return(list(tr = tr, values = r$values))
  }
  if (lnskew) {
    base <- if (lny) exp(lhs) else lhs
    r <- lnskew0(base, weights)
    tr$lam <- r$gamma
    tr$sign <- r$sign
    return(list(tr = tr, values = r$values))
  }
  list(tr = tr, values = lhs)
}

.to_welfare <- function(tr, y) {
  suppressWarnings({
    if (tr$lnskew) return(inv_lnskew(y, tr$lam, tr$sign))
    if (tr$bcox) {
      v <- inv_boxcox(y, tr$lam)
      return(if (tr$lny) exp(v) else v)
    }
    if (tr$lny) exp(y) else y
  })
}

.to_model <- function(tr, welfare) {
  suppressWarnings({
    if (tr$lnskew) return(log(tr$sign * welfare - tr$lam))
    if (tr$bcox) {
      base <- if (tr$lny) log(welfare) else welfare
      return(boxcox(base, tr$lam))
    }
    if (tr$lny) log(welfare) else welfare
  })
}
