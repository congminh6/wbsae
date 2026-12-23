# First stage of the ELL / Henderson III (CensusEB) methodology.
# Port of povmap.ado (first stage) and Mata _s2cs_base0, _f_s2sc_estall_eb, _f_henderson_p1,
# _ell_sigeta, _f_hh_gls2, _f_ebmatch and _f_hhech.

.rs <- function(x, codes) {
  r <- rowsum(x, codes, reorder = TRUE)
  if (is.matrix(x) && ncol(x) > 1) r else as.vector(r)
}

# Henderson method III with survey weights (EB = 1 variant)
.henderson3 <- function(y, X, w, codes, ehat) {
  G <- max(codes)
  sumw <- .rs(w, codes); sumw2 <- .rs(w^2, codes)
  sw2 <- sum(sumw2 / sumw)
  ybar <- .rs(w * y, codes) / sumw
  ydm <- y - ybar[codes]
  xbar <- rowsum(w * X, codes, reorder = TRUE) / sumw
  xdm <- X - xbar[codes, , drop = FALSE]
  scale <- pmax(apply(abs(X), 2, max), 1)
  nonzero <- !apply(abs(xdm) <= matrix(1e-12 * scale, nrow(xdm), ncol(xdm), byrow = TRUE), 2, all)
  xdm <- xdm[, nonzero, drop = FALSE]
  sxdmw <- .invsym(crossprod(xdm, w * xdm))
  sxdmw2 <- crossprod(xdm, w^2 * xdm)
  yxdmw <- as.vector(crossprod(xdm, w * ydm))
  sxw <- .invsym(crossprod(X, w * X))
  sxw2 <- crossprod(X, w^2 * X)
  sse <- sum(w * ydm^2) - as.numeric(t(yxdmw) %*% sxdmw %*% yxdmw)
  t2 <- sum(diag(sxdmw %*% sxdmw2))
  t3 <- sum(diag(sxw %*% sxw2))
  t4 <- sum(diag(sxw %*% crossprod(xbar, sumw^2 * xbar)))
  W <- sum(w)
  s2e <- sse / (W - sw2 - t2)
  xwy <- as.vector(crossprod(X, w * y))
  s2u <- (sum(w * y^2) - as.numeric(t(xwy) %*% sxw %*% xwy) - (W - t3) * s2e) / (W - t4)
  gamma <- s2u / (s2u + s2e * (sumw2 / sumw^2))
  ebar <- .rs(w * ehat, codes) / sumw
  ge <- gamma * ebar
  utilde <- ge - mean(ge)
  epst <- ehat - utilde[codes]
  epst <- epst - mean(epst)
  epshat <- suppressWarnings(epst * (sqrt(s2e) / stats::sd(epst)))
  list(sigma2eps = s2e, sigma2eta = s2u, epshat = epshat)
}

.ell_sigeta <- function(res, w, codes) {
  nc <- tabulate(codes)
  sumw <- .rs(w, codes)
  wc <- sumw / sum(w)
  ucdot <- .rs(w * res, codes) / sumw
  ech <- res - ucdot[codes]
  mech <- .rs(ech, codes) / nc
  tau2c <- .rs((ech - mech[codes])^2, codes) / (nc * (nc - 1))
  mu <- sum(wc * ucdot) / sum(wc)
  num1 <- sum(wc * (ucdot - mu)^2)
  num2 <- sum(wc * tau2c * (1 - wc))
  den <- sum(wc * (1 - wc))
  s2 <- max((num1 - num2) / den, 0)
  v <- sum(2 * (((wc / den)^2) * (s2^2 + tau2c^2 + 2 * s2 * tau2c) +
                  (((wc * (1 - wc)) / den)^2) * ((tau2c^2) / (nc - 1))))
  list(s2 = s2, var = v)
}

.alpha_sigma <- function(B, maxA, var_r) maxA * (B / (1 + B)) + 0.5 * var_r * ((maxA * (B * (1 - B))) / ((1 + B)^3))

# Feasible GLS with survey weights; per-area Omega inverted by Sherman-Morrison.
.gls_hh <- function(y, X, w, sige2, s2u, codes, bs = FALSE) {
  u <- w / sige2
  sumw <- .rs(w, codes); sumw2 <- .rs(w^2, codes)
  cc <- s2u * sumw / sumw2
  su <- .rs(u, codes)
  g <- cc / (1 + cc * su)
  SX <- rowsum(u * X, codes, reorder = TRUE)
  Sy <- .rs(u * y, codes)
  CX <- u * X - (g[codes] * u) * SX[codes, , drop = FALSE]
  Cy <- u * y - g[codes] * u * Sy[codes]
  xtwex <- crossprod(X, CX)
  xtwey <- as.vector(crossprod(X, Cy))
  inv <- .invsym(xtwex)
  beta <- as.vector(inv %*% xtwey)
  if (bs) return(list(beta = beta, V = NULL, resid = as.vector(y - X %*% beta)))
  SCX <- rowsum(CX, codes, reorder = TRUE)
  xtwewx <- crossprod(CX, sige2 * CX) + s2u * crossprod(SCX)
  list(beta = beta, V = inv %*% xtwewx %*% inv, resid = as.vector(y - X %*% beta))
}

.eb_match <- function(s2u, w, sige2, codes, area_ids, res) {
  p <- w / sige2
  P <- .rs(p, codes)
  alf <- p / P[codes]
  sumw <- .rs(w, codes); sumw2 <- .rs(w^2, codes)
  gam <- s2u / (s2u + sumw2 / (sumw * P))
  eta <- gam * .rs(res * alf, codes)
  v <- s2u - gam^2 * (s2u + .rs(sige2 * alf^2, codes))
  list(loc = cbind(area = area_ids, eta = eta, var = v), eps = res - eta[codes])
}

.hh_ech <- function(res, w, codes, area_ids) {
  eta <- .rs(w * res, codes) / .rs(w, codes)
  list(loc = cbind(area = area_ids, eta = eta), eps = res - eta[codes])
}

.build_zn <- function(yhs, z, yh, yh2) {
  parts <- list()
  if (!is.null(z) && ncol(z) > 0) parts[[length(parts) + 1]] <- z
  if (!is.null(yh) && ncol(yh) > 0) parts[[length(parts) + 1]] <- yhs * yh
  if (!is.null(yh2) && ncol(yh2) > 0) parts[[length(parts) + 1]] <- yhs^2 * yh2
  if (!length(parts)) return(NULL)
  zn <- do.call(cbind, parts)
  cbind(zn, 1)
}

# One full first-stage fit on data sorted by area (Mata _f_s2sc_estall_eb)
.estimate_all <- function(y, X, w, codes, area_ids, z = NULL, yh = NULL, yh2 = NULL,
                          varest = "h3", vce = 1L, EB = TRUE, bs = FALSE) {
  o <- .wols(y, X, w, codes, vce, bs)
  yhs <- as.vector(X %*% o$b)
  zn <- .build_zn(yhs, z, yh, yh2)
  alpha <- NULL; maxA <- NA_real_; varr <- NA_real_; lhslog <- NULL; var_s2u <- NA_real_
  n <- length(y)
  if (varest == "h3") {
    H <- .henderson3(y, X, w, codes, o$resid)
    s2u <- H$sigma2eta; s2e <- H$sigma2eps
    if (!is.null(zn)) {
      ech <- H$epshat
      maxA <- 1.05 * max(ech^2)
      lhslog <- suppressWarnings(log((ech^2) / (maxA - ech^2)))
      alpha <- .wols(lhslog, zn, w, codes, vce, bs)
      varr <- alpha$mse
      sige2 <- .alpha_sigma(exp(as.vector(zn %*% alpha$b)), maxA, varr)
      sige2 <- s2e * (sige2 / mean(sige2))
    } else sige2 <- rep(o$mse - s2u, n)
  } else if (varest == "ell") {
    E <- .ell_sigeta(o$resid, w, codes)
    s2u <- E$s2; var_s2u <- E$var
    s2e <- o$mse - s2u
    if (!is.null(zn)) {
      m <- .rs(o$resid, codes) / tabulate(codes)
      ech <- o$resid - m[codes]
      ech <- ech * (sqrt(s2e) / stats::sd(ech))
      maxA <- 1.05 * max(ech^2)
      lhslog <- suppressWarnings(log((ech^2) / (maxA - ech^2)))
      alpha <- .wols(lhslog, zn, w, codes, vce, bs)
      varr <- alpha$mse
      sige2 <- .alpha_sigma(exp(as.vector(zn %*% alpha$b)), maxA, varr)
    } else sige2 <- rep(s2e, n)
  } else stop("Either H3 or ELL method must be specified (varest = 'h3' or 'ell')")
  g <- .gls_hh(y, X, w, sige2, s2u, codes, bs)
  le <- if (EB) .eb_match(s2u, w, sige2, codes, area_ids, g$resid) else .hh_ech(g$resid, w, codes, area_ids)
  list(ols = o, alpha = alpha, sigma_eta2 = s2u, sigma_eps2 = s2e, eta_ratio = s2u / o$mse,
       var_sigma_eta2 = var_s2u, maxA = maxA, varr = varr, sige2 = sige2, b_gls = g$beta, V_gls = g$V,
       loc = le$loc, eps = le$eps, alfa_dep = lhslog, yhat_ols = yhs)
}

# povmap housekeeping: missing values, collinearity, small areas, sorting
.prepare <- function(data, y, x, area, weights = NULL, zvar = NULL, yhat = NULL, yhat2 = NULL,
                     uniqid = NULL, psu = NULL, min_obs = 3, verbose = FALSE) {
  x <- .as_list(x)
  zvar <- .ssort(.as_list(zvar)); yhat <- .as_list(yhat); yhat2 <- .as_list(yhat2)
  one_yhat <- identical(yhat, "_one"); one_yhat2 <- identical(yhat2, "_one")
  yhat <- if (one_yhat) character(0) else .ssort(yhat)
  yhat2 <- if (one_yhat2) character(0) else .ssort(yhat2)
  df <- as.data.frame(data)
  df[[area]] <- .num_id(df[[area]], area)
  df$.row <- seq_len(nrow(df))
  if (is.character(weights)) wcol <- weights
  else { df$.w <- if (is.null(weights)) 1 else as.numeric(weights); wcol <- ".w" }
  cnt <- stats::ave(rep(1, nrow(df)), df[[area]], FUN = length)
  small <- cnt < min_obs | is.na(df[[area]])
  if (verbose) message(sprintf("WARNING: %d observations removed due to less than %d observations in the cluster.",
                               sum(small), min_obs))
  df <- df[!small, , drop = FALSE]
  needed <- unique(c(y, x, zvar, yhat, yhat2, area, wcol, if (!is.null(psu)) psu))
  ok <- stats::complete.cases(df[needed])
  df <- df[ok, , drop = FALSE]
  if (is.null(uniqid)) { df$.uid <- seq_len(nrow(df)); uid <- ".uid" } else {
    uid <- uniqid
    if (anyDuplicated(df[c(area, uid)])) stop("Identifier not unique at cluster level, please provide unique identifier")
  }
  df <- df[order(df[[area]], df[[uid]]), , drop = FALSE]
  if (!length(x)) stop("At least one explanatory variable is required")
  kept <- .ssort(.rmcoll(.cols(df, x), x))
  X <- cbind(.cols(df, kept), 1)
  colnames(X) <- c(kept, "_cons")
  areas <- as.numeric(df[[area]])
  gc <- .group_codes(areas)
  nn <- nrow(df)
  list(y = as.numeric(df[[y]]), X = X, w = as.numeric(df[[wcol]]), z = .cols(df, zvar),
       yh = if (one_yhat) matrix(1, nn, 1) else .cols(df, yhat),
       yh2 = if (one_yhat2) matrix(1, nn, 1) else .cols(df, yhat2),
       area = areas, codes = gc$codes, area_ids = gc$ids, index = df$.row, xvars = kept, zvars = zvar,
       yhatvars = if (one_yhat) "_one" else yhat, yhat2vars = if (one_yhat2) "_one" else yhat2,
       psu = if (!is.null(psu)) as.numeric(df[[psu]]) else NULL, n_dropped_small = sum(small))
}

.anames <- function(m) {
  nm <- m$zvar
  nm <- c(nm, if (identical(m$yhat, "_one")) "yhat" else if (length(m$yhat)) paste0(m$yhat, "_yhat"))
  nm <- c(nm, if (identical(m$yhat2, "_one")) "yhat2" else if (length(m$yhat2)) paste0(m$yhat2, "_yhat2"))
  c(nm, "_cons")
}

.lmm_result <- function(varest, prep, fit, vce, ebest) {
  r <- list(varest = varest, xvar = prep$xvars, zvar = prep$zvars, yhat = prep$yhatvars, yhat2 = prep$yhat2vars,
            fit = fit, prep = prep, vce = vce, ebest = ebest, alfatest = NULL)
  bn <- c(r$xvar, "_cons")
  r$b_gls <- stats::setNames(fit$b_gls, bn)
  r$V_gls <- fit$V_gls; if (!is.null(r$V_gls)) dimnames(r$V_gls) <- list(bn, bn)
  r$b_beta <- stats::setNames(fit$ols$b, bn)
  r$V_beta <- fit$ols$V; if (!is.null(r$V_beta)) dimnames(r$V_beta) <- list(bn, bn)
  if (!is.null(fit$alpha)) {
    an <- .anames(r)
    r$b_alpha <- stats::setNames(fit$alpha$b, an)
    r$V_alpha <- fit$alpha$V; dimnames(r$V_alpha) <- list(an, an)
  }
  structure(r, class = "sae_lmm")
}

#' Diagnostics and variance components of a first-stage fit
#'
#' @description The equivalent of the scalars that \code{sae model h3/ell} stores in
#'   \code{e()} and displays below the coefficient tables.
#' @param m A \code{sae_lmm} object (\code{\link{fit_lmm}}).
#' @return A named list: \code{rmse_beta}, \code{r2_beta}, \code{F_beta}, \code{r2a_beta},
#'   \code{N_beta}, \code{dfm_beta} (OLS model); \code{eta_var} (\eqn{\sigma^2_\eta}),
#'   \code{eps_var} (\eqn{\sigma^2_\varepsilon}), \code{eta_ratio} (\eqn{\sigma^2_\eta / MSE});
#'   \code{var_eta_var} (ELL only: sampling variance of \eqn{\sigma^2_\eta}); and, with an alpha
#'   model, \code{rmse_alpha}, \code{r2_alpha}, \code{F_alpha}, \code{r2a_alpha}, \code{N_alpha},
#'   \code{dfm_alpha}.
#' @seealso \code{\link{fit_lmm}}, \code{\link{coef_table}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' str(lmm_scalars(sae_model_ell(svy, Y ~ x1 + x2, area = "HID")))
#' @export
lmm_scalars <- function(m) {
  f <- m$fit
  out <- list(rmse_beta = sqrt(f$ols$mse), r2_beta = f$ols$r2, F_beta = f$ols$F, r2a_beta = f$ols$r2_a,
              N_beta = f$ols$N, dfm_beta = f$ols$df_m, eta_ratio = f$eta_ratio, eta_var = f$sigma_eta2,
              eps_var = f$sigma_eps2)
  if (m$varest == "ell") out$var_eta_var <- f$var_sigma_eta2
  if (!is.null(f$alpha)) {
    a <- f$alpha
    out <- c(out, list(rmse_alpha = sqrt(a$mse), r2_alpha = a$r2, F_alpha = a$F, r2a_alpha = a$r2_a,
                       N_alpha = a$N, dfm_alpha = a$df_m))
  }
  out
}

#' Coefficient table of a first-stage fit
#'
#' @param m A \code{sae_lmm} object (\code{\link{fit_lmm}}).
#' @param which \code{"gls"} (final model), \code{"ols"} (beta model) or \code{"alpha"}
#'   (heteroskedasticity model).
#' @return A data frame with columns \code{coef}, \code{std_err}, \code{z} and \code{p_value}
#'   (normal approximation, as in Stata), one row per coefficient, \code{_cons} last.
#' @seealso \code{\link{fit_lmm}}, \code{\link{lmm_scalars}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' m <- sae_model_h3(svy, Y ~ x1 + x2, area = "HID", zvar = "x1")
#' coef_table(m, "ols")
#' coef_table(m, "alpha")
#' coef_table(m, "gls")
#' @export
coef_table <- function(m, which = "gls") {
  if (which == "gls") { b <- m$fit$b_gls; V <- m$fit$V_gls; nm <- c(m$xvar, "_cons") }
  else if (which == "ols") { b <- m$fit$ols$b; V <- m$fit$ols$V; nm <- c(m$xvar, "_cons") }
  else {
    if (is.null(m$fit$alpha)) stop("No alpha model was estimated")
    b <- m$fit$alpha$b; V <- m$fit$alpha$V; nm <- .anames(m)
  }
  se <- sqrt(diag(V)); z <- b / se
  data.frame(coef = b, std_err = se, z = z, p_value = 2 * stats::pnorm(-abs(z)), row.names = nm)
}

#' Linear prediction from the GLS coefficients
#'
#' @param m A \code{sae_lmm} object.
#' @param data Data frame containing the covariates of the model.
#' @return Numeric vector \eqn{x'\hat\beta_{GLS}}, one value per row of \code{data}.
#' @seealso \code{\link{fit_lmm}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' m <- sae_model_h3(make_survey(pop), Y ~ x1 + x2, area = "HID")
#' summary(predict_xb(m, pop))
#' @export
predict_xb <- function(m, data) as.vector(cbind(.cols(data, m$xvar), 1) %*% m$fit$b_gls)

#' Display a first-stage fit
#'
#' @description Prints the OLS, alpha and GLS coefficient tables, the model settings, the
#'   diagnostics and the variance components, as Stata's \code{sae model} does.
#' @param object,x A \code{sae_lmm} object (\code{\link{fit_lmm}}).
#' @param ... Ignored.
#' @return The object, invisibly.
#' @seealso \code{\link{coef_table}}, \code{\link{lmm_scalars}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' summary(sae_model_h3(svy, Y ~ x1 + x2, area = "HID", zvar = "x1"))
#' @export
summary.sae_lmm <- function(object, ...) {
  s <- lmm_scalars(object)
  cat("OLS model:\n"); print(coef_table(object, "ols"))
  if (!is.null(object$fit$alpha)) { cat("\nAlpha model:\n"); print(coef_table(object, "alpha")) }
  cat("\nGLS model:\n"); print(coef_table(object, "gls"))
  cat(sprintf("\nError decomposition: %s\n", toupper(object$varest)))
  cat(sprintf("Number of observations = %d\nAdjusted R-squared = %.6g\nR-squared = %.6g\nRoot MSE = %.6g\nF-stat = %.6g\n",
              s$N_beta, s$r2a_beta, s$r2_beta, s$rmse_beta, s$F_beta))
  cat(sprintf("Sigma ETA sq. = %.6g\nRatio of sigma eta sq over MSE = %.6g\nVariance of epsilon = %.6g\n",
              s$eta_var, s$eta_ratio, s$eps_var))
  if (object$varest == "ell") cat(sprintf("Sampling variance of Sigma eta sq. = %.6g\n", s$var_eta_var))
  invisible(object)
}

#' @rdname summary.sae_lmm
#' @export
print.sae_lmm <- function(x, ...) summary.sae_lmm(x)

#' Fit the first stage of ELL or Henderson III (sae model lmm / h3 / ell)
#'
#' @description
#' Fits the nested-error model \eqn{y_{ch} = x_{ch}'\beta + \eta_c + \varepsilon_{ch}} to survey
#' data, where \eqn{c} indexes the area (cluster) and \eqn{h} the household. The function first
#' runs OLS, then decomposes the residuals into location effects and household errors (Henderson
#' method III or ELL), optionally models heteroskedastic household errors (alpha model), and finally
#' re-estimates \eqn{\beta} by feasible GLS. These are the first-stage estimates that the
#' simulation functions use. \code{sae_model_h3} and \code{sae_model_ell} are \code{sae model h3}
#' and \code{sae model ell}; \code{sae_model_lmm} is \code{sae model lmm}.
#'
#' @param data Survey data frame.
#' @param y Dependent variable name, or a formula \code{y ~ x1 + x2} (then \code{x} is
#'   ignored). A formula takes variable names only: create a transformed variable, such as
#'   \code{log(y)}, before the call.
#' @param x Covariate names (a constant is always added).
#' @param area Area (cluster) variable for the location effect, with numeric identifiers (a
#'   factor is converted from its labels, which must be numbers).
#' @param weights Survey weights, as a variable name or a vector (Stata analytic weights,
#'   \code{[aw=]}).
#' @param varest Variance decomposition: \code{"h3"} (Henderson III, Van der Weide 2014) or
#'   \code{"ell"} (Elbers, Lanjouw and Lanjouw 2003).
#' @param zvar Variables entering the alpha model directly.
#' @param yhat Variables entering the alpha model interacted with the OLS linear prediction;
#'   \code{"_one"} adds the prediction itself.
#' @param yhat2 As \code{yhat}, interacted with the squared linear prediction.
#' @param vce Variance estimator of the OLS and alpha models: \code{"robust"},
#'   \code{"cluster"}, \code{"ell"} or \code{"none"}. Defaults to \code{"robust"} when
#'   \code{new = TRUE} and \code{"ell"} otherwise.
#' @param new Use the defaults of the current Stata commands (\code{new} option).
#' @param ebest Compute empirical-best (EB) location effects and their variances (needed by the
#'   CensusEB simulations); otherwise location effects are area means of the GLS residuals.
#' @param uniqid Household identifier (used to order the data reproducibly).
#' @param psu Primary sampling unit for bootstrap draws (must be nested in \code{area}).
#' @param alfatest Prefix of two variables returned in \code{$alfatest}: the dependent variable of
#'   the alpha model (\code{<prefix>_alfa}) and the OLS linear prediction (\code{<prefix>_xb}), one
#'   row per row of \code{data}. Useful to select alpha-model variables. Requires an alpha
#'   model (\code{zvar}, \code{yhat} or \code{yhat2}).
#' @param method Matrix inversion method of Stata (\code{"invsym"}, \code{"cholinv"},
#'   \code{"cholinv_la"}, \code{"luinv"}, \code{"luinv_la"}). It is checked but has no effect: the
#'   per-area GLS matrices are inverted in closed form, which gives the same results.
#' @param rep If positive, also draw \code{rep} sets of second-stage parameters (see
#'   \code{\link{draw_parameters}}), returned in \code{$params}.
#' @param bootstrap Draw those parameters by cluster bootstrap (forced for H3).
#' @param matbeta Optional \code{.rds} path where the drawn parameters are saved (Stata
#'   \code{matbeta()}).
#' @param seed Random seed for the parameter draws. The session's random-number state is restored on exit.
#' @param verbose Print the estimation results.
#' @param ... Arguments passed to \code{fit_lmm}.
#'
#' @details
#' \strong{Variance components.} With \code{varest = "h3"}, \eqn{\sigma^2_\eta} and
#' \eqn{\sigma^2_\varepsilon} are estimated by Henderson method III adapted to survey weights. With
#' \code{"ell"}, \eqn{\sigma^2_\eta} is the ELL moment estimator (with its sampling variance) and
#' \eqn{\sigma^2_\varepsilon = MSE - \sigma^2_\eta}. A negative \eqn{\sigma^2_\eta} stops the
#' function: revise the model or the area level.
#'
#' \strong{Alpha model.} With \code{zvar}, \code{yhat} or \code{yhat2}, the household error
#' variance follows the logistic model of ELL: \eqn{\ln(e^2/(A - e^2))} is regressed on the alpha
#' variables, with \eqn{A = 1.05 \max(e^2)}, and \eqn{\sigma^2_{\varepsilon,ch}} is computed with
#' the delta-method correction. With H3 the variances are rescaled to average
#' \eqn{\sigma^2_\varepsilon}.
#'
#' \strong{GLS and EB.} \eqn{\beta} is re-estimated by feasible GLS with survey weights. With
#' \code{ebest = TRUE} the EB location effects and their conditional variances are stored for
#' the sampled areas.
#'
#' Rows with a missing value in any model variable are dropped.
#'
#' @return An object of class \code{sae_lmm}, a list with
#' \item{b_gls, V_gls}{GLS coefficients and variance matrix.}
#' \item{b_beta, V_beta}{OLS coefficients and variance matrix.}
#' \item{b_alpha, V_alpha}{Alpha-model coefficients and variance matrix (if any).}
#' \item{fit}{Internal estimates: \code{sigma_eta2}, \code{sigma_eps2}, \code{eta_ratio},
#'   \code{var_sigma_eta2} (ELL), household variances \code{sige2}, location effects \code{loc}
#'   and residuals \code{eps}.}
#' \item{varest, xvar, zvar, yhat, yhat2, vce, ebest}{Settings.}
#' \item{alfatest}{Data frame with the \code{alfatest} variables, or \code{NULL}.}
#' \item{params}{Drawn parameter sets when \code{rep > 0}.}
#' Use \code{\link{coef_table}}, \code{\link{lmm_scalars}} and \code{summary()} to display them.
#'
#' @references
#' Elbers, C., Lanjouw, J. O. and Lanjouw, P. (2003). Micro-level estimation of poverty and
#' inequality. \emph{Econometrica}, 71(1), 355--364.
#'
#' Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
#' models with heteroskedasticity and sampling weights. \emph{World Bank Policy Research Working
#' Paper} 7028.
#'
#' Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
#' bootstraps. \emph{Journal of Statistical Computation and Simulation}, 91(16), 3304--3357.
#'
#' @seealso \code{\link{coef_table}}, \code{\link{lmm_scalars}}, \code{\link{predict_xb}},
#'   \code{\link{sae_sim_h3}}, \code{\link{sae_sim_ell}}, \code{\link{sae_model_auto}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#'
#' # sae model h3 Y x1 x2, area(HID)
#' m <- sae_model_h3(svy, Y ~ x1 + x2, area = "HID")
#' summary(m)
#' coef_table(m, "gls")
#' lmm_scalars(m)$eta_var
#'
#' # ELL with an alpha model and the alfatest variables
#' m2 <- sae_model_ell(svy, "Y", c("x1", "x2"), area = "HID", zvar = "x1", alfatest = "het")
#' coef_table(m2, "alpha")
#' head(m2$alfatest)
#' @export
fit_lmm <- function(data, y, x = NULL, area, weights = NULL, varest = "h3", zvar = NULL, yhat = NULL,
                    yhat2 = NULL, vce = NULL, new = TRUE, ebest = TRUE, uniqid = NULL, psu = NULL,
                    alfatest = NULL, method = NULL, rep = 0, bootstrap = FALSE, matbeta = NULL,
                    seed = 123456789, verbose = FALSE) {
  yx <- .parse_yx(y, x)
  varest <- tolower(varest)
  if (!varest %in% c("h3", "ell")) stop("Either H3 or ELL method must be specified")
  .check_method(method)
  vce <- tolower(if (is.null(vce)) (if (new) "robust" else "ell") else vce)
  if (!vce %in% names(.VCE_CODES)) stop("Either vce(robust), vce(cluster), vce(ell) or vce(none) can be specified")
  prep <- .prepare(data, yx$y, yx$x, area, weights, zvar, yhat, yhat2, uniqid, psu, verbose = verbose)
  fit <- .estimate_all(prep$y, prep$X, prep$w, prep$codes, prep$area_ids, prep$z, prep$yh, prep$yh2,
                       varest, .VCE_CODES[[vce]], ebest, FALSE)
  if (fit$sigma_eta2 < 0) stop("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
  if (fit$sigma_eps2 < 0) stop("Your variance of epsilon value is negative, please revise the model")
  res <- .lmm_result(varest, prep, fit, vce, ebest)
  if (!is.null(alfatest) && !is.null(fit$alfa_dep)) {
    a <- rep(NA_real_, nrow(data)); b <- a
    a[prep$index] <- fit$alfa_dep; b[prep$index] <- fit$yhat_ols
    res$alfatest <- stats::setNames(data.frame(a, b), paste0(alfatest, c("_alfa", "_xb")))
  }
  if (rep > 0) {
    res$params <- draw_parameters(res, rep, bootstrap = bootstrap, seed = seed)
    if (!is.null(matbeta)) saveRDS(res$params, matbeta)
  }
  if (verbose) summary(res)
  res
}

#' @rdname fit_lmm
#' @export
sae_model_lmm <- function(data, y, x = NULL, area, varest, ...) {
  a <- list(...); if (is.null(a$new)) a$new <- FALSE
  do.call(fit_lmm, c(list(data = data, y = y, x = x, area = area, varest = varest), a))
}

#' @rdname fit_lmm
#' @export
sae_model_h3 <- function(data, y, x = NULL, area, ...) fit_lmm(data, y, x, area, varest = "h3", ...)

#' @rdname fit_lmm
#' @export
sae_model_ell <- function(data, y, x = NULL, area, ...) fit_lmm(data, y, x, area, varest = "ell", ...)

# Cluster bootstrap of the first stage (povmap boots==1). Clusters: PSU x area, or area.
.bootstrap_fits <- function(prep, varest, vce, EB, reps, max_retry = 100) {
  if (!is.null(prep$psu)) {
    o <- order(prep$area, prep$psu)
    ps <- prep$psu[o]
    runs <- 1 + sum(ps[-1] != ps[-length(ps)])
    if (runs < length(prep$area_ids)) stop("Your specified PSU variable is at a higher level than your cluster variable")
    cl <- as.integer(factor(paste(prep$psu, prep$area)))
  } else cl <- prep$codes
  members <- split(seq_along(cl), cl)
  G <- length(members)
  fits <- list(); tries <- 0
  while (length(fits) < reps) {
    pick <- sample.int(G, G, replace = TRUE)
    rows <- unlist(members[pick], use.names = FALSE)
    rows <- rows[order(prep$area[rows])]
    gc <- .group_codes(prep$area[rows])
    sub <- function(M) if (is.null(M)) NULL else M[rows, , drop = FALSE]
    f <- .estimate_all(prep$y[rows], prep$X[rows, , drop = FALSE], prep$w[rows], gc$codes, gc$ids,
                       sub(prep$z), sub(prep$yh), sub(prep$yh2), varest, vce, EB, TRUE)
    if (f$sigma_eta2 < 0) {
      tries <- tries + 1
      if (tries > max_retry) stop("Please try a different PSU or select a different seed number.")
      next
    }
    fits[[length(fits) + 1]] <- f
  }
  fits
}
