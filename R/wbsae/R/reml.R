# REML estimation of nested-error (random intercept) linear mixed models, replacing Stata's
# xtmixed y x || area:, reml  (one-fold) and  xtmixed y x || area: || subarea:, reml (two-fold).
# The block-diagonal covariance is inverted in closed form (nested Sherman-Morrison).

.suff <- function(y, X, acodes, scodes) {
  J <- max(scodes)
  nj <- tabulate(scodes, J)
  area_of_j <- integer(J); area_of_j[scodes] <- acodes
  list(XtX = crossprod(X), Xty = as.vector(crossprod(X, y)), yty = sum(y^2), nj = nj,
       Sxj = rowsum(X, scodes, reorder = TRUE), Syj = as.vector(rowsum(y, scodes, reorder = TRUE)),
       area_of_j = area_of_j, D = max(acodes), n = length(y), p = ncol(X))
}

.quad <- function(s, se, s1, s2) {
  g <- if (s2 > 0) s2 * s$nj / (se + s2 * s$nj) else rep(0, length(s$nj))
  cc <- g / s$nj
  XBX <- (s$XtX - crossprod(s$Sxj * cc, s$Sxj)) / se
  XBy <- (s$Xty - as.vector(crossprod(s$Sxj * cc, s$Syj))) / se
  yBy <- (s$yty - sum(cc * s$Syj^2)) / se
  logdet <- s$n * log(se) + (if (s2 > 0) sum(log1p(s2 * s$nj / se)) else 0)
  if (s1 > 0) {
    oneg <- (1 - g) / se
    t <- as.vector(rowsum(s$nj * oneg, s$area_of_j, reorder = TRUE))
    qx <- rowsum(s$Sxj * oneg, s$area_of_j, reorder = TRUE)
    qy <- as.vector(rowsum(s$Syj * oneg, s$area_of_j, reorder = TRUE))
    k <- s1 / (1 + s1 * t)
    XBX <- XBX - crossprod(qx * k, qx)
    XBy <- XBy - as.vector(crossprod(qx * k, qy))
    yBy <- yBy - sum(k * qy^2)
    logdet <- logdet + sum(log1p(s1 * t))
  }
  list(XVX = XBX, XVy = XBy, yVy = yBy, logdet = logdet)
}

.neg_reml <- function(theta, ss, twofold) {
  s <- ss
  se <- exp(theta[1]); s1 <- exp(theta[2]); s2 <- if (twofold) exp(theta[3]) else 0
  q <- .quad(s, se, s1, s2)
  L <- tryCatch(chol(q$XVX), error = function(e) NULL)
  if (is.null(L)) return(1e300)
  b <- backsolve(L, forwardsolve(t(L), q$XVy))
  rVr <- q$yVy - sum(q$XVy * b)
  0.5 * (q$logdet + 2 * sum(log(diag(L))) + rVr + (s$n - s$p) * log(2 * pi))
}

# Newton steps on the REML criterion from the nlminb solution. nlminb can stop where the criterion
# is flat to ~1e-11, i.e. variance components ~1e-7 (relative) short of the optimum. A few Newton
# steps with central-difference gradient and Hessian reach it; a step is kept only if it does not
# worsen the criterion. Same procedure as the Python port.
.newton_polish <- function(th, s, twofold, steps = 8) {
  if (!all(is.finite(th))) return(th)
  f <- function(t) .neg_reml(t, s, twofold)
  k <- length(th); E <- diag(k); best <- f(th)
  for (it in seq_len(steps)) {
    g <- vapply(seq_len(k), function(i) (f(th + 1e-5 * E[, i]) - f(th - 1e-5 * E[, i])) / 2e-5, 0)
    H <- matrix(0, k, k); h <- 1e-4
    for (i in seq_len(k)) for (j in i:k) {
      a <- E[, i] * h; b <- E[, j] * h
      H[i, j] <- H[j, i] <- (f(th + a + b) - f(th + a - b) - f(th - a + b) + f(th - a - b)) / (4 * h * h)
    }
    if (any(eigen(H, symmetric = TRUE, only.values = TRUE)$values <= 0)) break
    new <- tryCatch(th - solve(H, g), error = function(e) NULL)
    if (is.null(new)) break
    fn <- f(new)
    if (!is.finite(fn) || fn > best + 1e-12) break
    done <- max(abs(new - th)) < 1e-12
    th <- new; best <- fn
    if (done) break
  }
  th
}

#' REML estimation of one-fold and two-fold nested error models (low level)
#'
#' @param y Response vector.
#' @param X Design matrix, including the constant.
#' @param acodes Integer area codes \code{1..D}, with the data sorted by area.
#' @param scodes Integer subarea codes for the two-fold model, or \code{NULL}.
#' @return A list with \code{beta}, \code{V_beta}, \code{sigma2_e}, \code{sigma2_u},
#'   \code{sigma2_u2} (two-fold), \code{loglik} (restricted log-likelihood), \code{converged}
#'   and \code{twofold}.
#' @seealso \code{\link{sae_model_reml}}, \code{\link{sae_model_reml2}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' svy <- svy[order(svy$HID), ]
#' f <- fit_nested(svy$Y, cbind(svy$x1, svy$x2, 1), as.integer(factor(svy$HID)))
#' c(f$sigma2_u, f$sigma2_e)
#' @export
fit_nested <- function(y, X, acodes, scodes = NULL) {
  twofold <- !is.null(scodes)
  if (is.null(scodes)) scodes <- acodes
  s_raw <- .suff(y, X, acodes, scodes)
  ic <- apply(X, 2, function(v) all(v == v[1]))
  Xc <- sweep(X, 2, ifelse(ic, 0, colMeans(X)))
  s <- .suff(y - mean(y), Xc, acodes, scodes)
  b0 <- qr.coef(qr(X), y); b0[is.na(b0)] <- 0
  v <- max(stats::var(as.vector(y - X %*% b0)), 1e-8)
  st0 <- c(log(0.7 * v), log(0.2 * v), if (twofold) log(0.1 * v))
  best <- NULL
  for (st in list(st0, st0 + c(0, -2, if (twofold) -2))) {
    r <- stats::nlminb(st, .neg_reml, ss = s, twofold = twofold,
                       control = list(eval.max = 2000, iter.max = 1000, rel.tol = 1e-14, x.tol = 1e-12))
    if (is.null(best) || r$objective < best$objective) best <- r
  }
  th <- .newton_polish(best$par, s, twofold)
  h <- 1e-4
  grad <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h)
    (.neg_reml(th + e, s, twofold) - .neg_reml(th - e, s, twofold)) / (2 * h)
  }, 0)
  se <- exp(th[1]); s1 <- exp(th[2]); s2 <- if (twofold) exp(th[3]) else 0
  q <- .quad(s_raw, se, s1, s2)
  beta <- as.vector(solve(q$XVX, q$XVy))
  conv <- is.finite(best$objective) && max(abs(grad)) < 1e-3 && s1 > 1e-8 * v && (!twofold || s2 > 1e-8 * v)
  list(beta = beta, sigma2_e = se, sigma2_u = s1, sigma2_u2 = s2, loglik = -best$objective,
       converged = conv, V_beta = solve(q$XVX), twofold = twofold)
}

.blups_onefold <- function(y, X, beta, acodes, s2u, s2e) {
  r <- as.vector(y - X %*% beta)
  n <- tabulate(acodes)
  rbar <- as.vector(rowsum(r, acodes, reorder = TRUE)) / n
  gam <- s2u / (s2u + s2e / n)
  list(u = gam * rbar, gamma = gam, n = n)
}

.blups_twofold <- function(y, X, beta, acodes, scodes, s1, s2, se) {
  r <- as.vector(y - X %*% beta)
  J <- max(scodes); D <- max(acodes)
  nj <- tabulate(scodes, J)
  rbar <- as.vector(rowsum(r, scodes, reorder = TRUE)) / nj
  area_of_j <- integer(J); area_of_j[scodes] <- acodes
  gam <- s2 / (s2 + se / nj)
  gsum <- as.vector(rowsum(nj * (1 - gam), area_of_j, reorder = TRUE))
  psi <- s1 / (se + s1 * gsum)
  u1 <- psi * as.vector(rowsum(nj * (1 - gam) * rbar, area_of_j, reorder = TRUE))
  u2 <- gam * (rbar - u1[area_of_j])
  list(u1 = u1, u2 = u2, gamma = gam, gsum = gsum, psi = psi, rbar = rbar, area_of_j = area_of_j)
}

.reml_result <- function(f, xvar, y, n, nareas, nsub = NULL, eta = NULL, eta2 = NULL) {
  structure(list(fit = f, xvar = xvar, yvar = y, n = n, n_areas = nareas, n_subareas = nsub,
                 beta = stats::setNames(f$beta, c(xvar, "_cons")), eta = eta, eta2 = eta2), class = "sae_reml")
}


#' Fit a one-fold nested error model by REML (sae model reml)
#'
#' @description
#' Fits \eqn{y_{dh} = x_{dh}'\beta + u_d + e_{dh}}, with \eqn{u_d \sim N(0, \sigma^2_u)} and
#' \eqn{e_{dh} \sim N(0, \sigma^2_e)}, by restricted maximum likelihood. This replaces Stata's
#' \code{xtmixed ..., reml} and is the model of the EB method of Molina and Rao (2010)
#' (\code{\link{sae_sim_reml}}).
#'
#' @param data Survey data frame.
#' @param y Dependent variable name, or a formula \code{y ~ x1 + x2} of variable names (create a
#'   transformed variable, such as \code{log(y)}, before the call).
#' @param x Covariate names.
#' @param area Area variable, with numeric identifiers (a factor is converted from its labels,
#'   which must be numbers).
#' @param verbose Print the results.
#' @details Survey weights and heteroskedasticity are not part of this model. Collinear
#'   covariates are dropped. The restricted likelihood is maximised with respect to the
#'   log-variances, and the variance matrix of \eqn{\hat\beta} is the GLS one at the estimates.
#' @return An object of class \code{sae_reml}: a list with \code{beta} (named coefficients),
#'   \code{fit} (list with \code{beta}, \code{V_beta}, \code{sigma2_u}, \code{sigma2_e},
#'   \code{loglik}, \code{converged}), \code{eta} (BLUP of \eqn{u_d} for every observation),
#'   \code{xvar}, \code{yvar}, \code{n} and \code{n_areas}.
#' @references Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty
#'   indicators. \emph{Canadian Journal of Statistics}, 38(3), 369--385.
#' @seealso \code{\link{sae_sim_reml}}, \code{\link{sae_model_reml2}}, \code{\link{fit_nested}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' r <- sae_model_reml(svy, Y ~ x1 + x2, area = "HID")
#' r
#' r$beta
#' @export
sae_model_reml <- function(data, y, x = NULL, area, verbose = FALSE) {
  yx <- .parse_yx(y, x)
  df <- as.data.frame(data); df$.row <- seq_len(nrow(df))
  df[[area]] <- .num_id(df[[area]], area)
  df <- df[stats::complete.cases(df[c(yx$y, yx$x, area)]), , drop = FALSE]
  kept <- .ssort(.rmcoll(.cols(df, yx$x), yx$x))
  df <- df[order(df[[area]]), , drop = FALSE]
  X <- cbind(.cols(df, kept), 1)
  yy <- as.numeric(df[[yx$y]])
  gc <- .group_codes(as.numeric(df[[area]]))
  f <- fit_nested(yy, X, gc$codes)
  u <- .blups_onefold(yy, X, f$beta, gc$codes, f$sigma2_u, f$sigma2_e)$u
  eta <- rep(NA_real_, nrow(data)); eta[df$.row] <- u[gc$codes]
  res <- .reml_result(f, kept, yx$y, nrow(df), length(gc$ids), eta = eta)
  if (verbose) print(res)
  res
}

#' @rdname print_methods
#' @export
print.sae_reml <- function(x, ...) {
  f <- x$fit
  cat(sprintf("Mixed-effects REML regression   Number of obs = %d\nGroups: %d areas%s\n", x$n, x$n_areas,
              if (!is.null(x$n_subareas)) sprintf(", %d subareas", x$n_subareas) else ""))
  cat(sprintf("Restricted log likelihood = %.6f   converged = %s\n", f$loglik, f$converged))
  se <- sqrt(diag(f$V_beta)); z <- f$beta / se
  print(data.frame(coef = f$beta, std_err = se, z = z, p_value = 2 * stats::pnorm(-abs(z)),
                   row.names = c(x$xvar, "_cons")))
  vc <- if (f$twofold) c(`var(area)` = f$sigma2_u, `var(subarea)` = f$sigma2_u2, `var(Residual)` = f$sigma2_e)
        else c(`var(area)` = f$sigma2_u, `var(Residual)` = f$sigma2_e)
  print(vc)
  invisible(x)
}

#' Fit a two-fold nested error model by REML (sae model reml2)
#'
#' @description
#' Fits \eqn{y_{djh} = x_{djh}'\beta + u_{1d} + u_{2dj} + e_{djh}} with independent normal area
#' effects \eqn{u_{1d}}, subarea effects \eqn{u_{2dj}} and household errors, by restricted
#' maximum likelihood (Marhuenda et al. 2017). It is the model of \code{\link{sae_sim_reml2}}.
#'
#' @inheritParams sae_model_reml
#' @param subarea Subarea variable, a numeric hierarchical identifier.
#' @param area Number of digits to drop from \code{subarea} to obtain the area:
#'   area = \code{trunc(subarea / 10^area)}.
#' @return An object of class \code{sae_reml}, as \code{\link{sae_model_reml}}, with
#'   \code{fit$sigma2_u} (area), \code{fit$sigma2_u2} (subarea), \code{eta} and \code{eta2}
#'   (BLUPs of the area and subarea effects) and \code{n_subareas}.
#' @references Marhuenda, Y., Molina, I., Morales, D. and Rao, J. N. K. (2017). Poverty mapping
#'   in small areas under a twofold nested error regression model. \emph{Journal of the Royal
#'   Statistical Society A}, 180(4), 1111--1136.
#' @seealso \code{\link{sae_sim_reml2}}, \code{\link{sae_model_reml}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' # subarea HID = 10101, ...; area = trunc(HID / 100)
#' sae_model_reml2(svy, Y ~ x1 + x2, subarea = "HID", area = 2)
#' @export
sae_model_reml2 <- function(data, y, x = NULL, subarea, area, verbose = FALSE) {
  yx <- .parse_yx(y, x)
  df <- as.data.frame(data); df$.row <- seq_len(nrow(df))
  df[[subarea]] <- .num_id(df[[subarea]], subarea)
  df <- df[stats::complete.cases(df[c(yx$y, yx$x, subarea)]), , drop = FALSE]
  if (nchar(format(trunc(df[[subarea]][1]), scientific = FALSE)) < area)
    stop("The digit value for subarea should be less than the number of digits in area()")
  kept <- .ssort(.rmcoll(.cols(df, yx$x), yx$x))
  df$.A <- trunc(as.numeric(df[[subarea]]) / 10^area)
  df <- df[order(df$.A, df[[subarea]]), , drop = FALSE]
  X <- cbind(.cols(df, kept), 1)
  yy <- as.numeric(df[[yx$y]])
  ga <- .group_codes(df$.A); gs <- .group_codes(as.numeric(df[[subarea]]))
  f <- fit_nested(yy, X, ga$codes, gs$codes)
  if (!f$converged) stop("xtmixed of your specified model failed to converge")
  b <- .blups_twofold(yy, X, f$beta, ga$codes, gs$codes, f$sigma2_u, f$sigma2_u2, f$sigma2_e)
  eta <- eta2 <- rep(NA_real_, nrow(data))
  eta[df$.row] <- b$u1[ga$codes]; eta2[df$.row] <- b$u2[gs$codes]
  res <- .reml_result(f, kept, yx$y, nrow(df), length(ga$ids), length(gs$ids), eta, eta2)
  if (verbose) print(res)
  res
}
