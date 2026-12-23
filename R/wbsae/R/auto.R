# Automatic model selection (sae_model_auto.ado) and batch simulation (sae_sim_auto.ado).

# aweighted OLS as Stata regress [aw=w] (weights normalised to sum to n)
.wls_aw <- function(y, X, w) {
  n <- length(y)
  wn <- w * n / sum(w)
  Xc <- if (length(X)) cbind(X, 1) else matrix(1, n, 1)
  XtWX <- crossprod(Xc, wn * Xc)
  b <- as.vector(solve(XtWX, crossprod(Xc, wn * y)))
  r <- as.vector(y - Xc %*% b)
  rss <- sum(wn * r^2); k <- ncol(Xc)
  V <- (rss / (n - k)) * solve(XtWX)
  p <- 2 * stats::pt(-abs(b / sqrt(diag(V))), n - k)
  list(b = b, p = p, ll = -0.5 * n * (log(2 * pi) + log(rss / n) + 1), k = k, fitted = as.vector(Xc %*% b))
}

#' Variance inflation factors
#'
#' @param X Matrix of covariates, without the constant.
#' @param w Weights.
#' @return Numeric vector of variance inflation factors \eqn{1/(1 - \bar R^2_j)}, using the
#'   adjusted \eqn{R^2} of the weighted regression of each column on the others (Mata
#'   \code{_f_vif_mata}).
#' @seealso \code{\link{stepvif}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' vif(cbind(svy$x1, svy$x2, svy$x1 + rnorm(nrow(svy), sd = 0.1)), rep(1, nrow(svy)))
#' @export
vif <- function(X, w) {
  X <- as.matrix(X); n <- nrow(X); k <- ncol(X)
  vapply(seq_len(k), function(i) {
    Xo <- cbind(X[, -i, drop = FALSE], 1)
    b <- MASS_ginv(crossprod(Xo, w * Xo)) %*% crossprod(Xo, w * X[, i])
    r <- X[, i] - Xo %*% b
    yb <- sum(w * X[, i]) / sum(w)
    r2 <- 1 - sum(w * r^2) / sum(w * (X[, i] - yb)^2)
    ar2 <- 1 - ((n - 1) / (n - (k + 1))) * (1 - r2)
    1 / (1 - ar2)
  }, 0)
}

MASS_ginv <- function(A) {
  s <- svd(A)
  tol <- max(dim(A)) * max(s$d) * .Machine$double.eps
  pos <- s$d > tol
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

#' Remove covariates with a high variance inflation factor
#'
#' @description Drops, one at a time, the covariate with the largest VIF while that VIF exceeds
#'   \code{threshold}.
#' @param df Data frame.
#' @param xvars Covariate names.
#' @param w Weights.
#' @param threshold VIF threshold.
#' @return The names of the covariates kept.
#' @details The Mata original always drops the covariate with the largest VIF at least once, even
#'   when every VIF is below the threshold; this function keeps the intended behaviour.
#' @seealso \code{\link{vif}}, \code{\link{sae_model_auto}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' svy$x1b <- svy$x1 + rnorm(nrow(svy), sd = 0.05)
#' stepvif(svy, c("x1", "x2", "x1b"), rep(1, nrow(svy)), threshold = 5)
#' @export
stepvif <- function(df, xvars, w, threshold) {
  keep <- xvars
  while (length(keep) > 1) {
    v <- vif(.cols(df, keep), w)
    if (max(v) <= threshold) break
    keep <- keep[-which.max(v)]
  }
  keep
}

.select_stepwise <- function(df, y, xvars, w, pr) {
  keep <- xvars
  while (length(keep)) {
    p <- .wls_aw(df[[y]], .cols(df, keep), w)$p
    p <- p[-length(p)]
    j <- which.max(p)
    if (p[j] <= pr) break
    keep <- keep[-j]
  }
  keep
}

.select_forward_aic <- function(df, y, xvars, w) {
  yy <- df[[y]]
  chosen <- character(0)
  best <- -2 * .wls_aw(yy, matrix(0, length(yy), 0), w)$ll + 2
  remaining <- xvars
  while (length(remaining)) {
    sc <- vapply(remaining, function(v) { r <- .wls_aw(yy, .cols(df, c(chosen, v)), w); -2 * r$ll + 2 * r$k }, 0)
    j <- which.min(sc)
    if (sc[j] >= best) break
    best <- sc[j]
    chosen <- c(chosen, remaining[j]); remaining <- remaining[-j]
  }
  chosen
}

.select <- function(method, df, y, xvars, w, pr) {
  xvars <- .rmcoll(.cols(df, xvars), xvars)
  switch(tolower(method),
         stepwise = .select_stepwise(df, y, xvars, w, pr),
         vselect = .select_forward_aic(df, y, xvars, w),
         stop("method must be 'vselect' (forward AIC) or 'stepwise' (backward, p-value)"))
}

#' Automatic model selection (sae model auto)
#'
#' @description
#' Selects the covariates of the beta model and of the alpha (heteroskedasticity) model. It
#' removes collinear variables and variables with a high variance inflation factor
#' (\code{\link{stepvif}}), then selects the beta model by forward AIC or stepwise p-values. Next
#' it selects the alpha model among the selected covariates and their interactions with the linear
#' prediction and its square. Finally it removes, one at a time, GLS coefficients with p-values
#' above \code{pr}.
#'
#' @inheritParams fit_lmm
#' @param lny Unused; kept for compatibility with Stata.
#' @param pr Significance level in percent for keeping a variable.
#' @param stepvif_threshold Maximum variance inflation factor.
#' @param seed Seed of the auxiliary random variable used to obtain the alpha-model dependent
#'   variable. The session's random-number state is restored on exit.
#' @param method \code{"vselect"} (forward selection by AIC) or \code{"stepwise"}.
#' @return An object of class \code{sae_auto}: a list with \code{model} (final
#'   \code{sae_lmm} fit), \code{xvarlist}, \code{zvarlist}, \code{yhatlist},
#'   \code{yhat2list}, \code{nrun} and \code{log}.
#' @details Unlike the Stata version, the constant is never removed, and \code{stepvif} drops
#'   variables only while the largest VIF exceeds the threshold.
#' @seealso \code{\link{fit_lmm}}, \code{\link{vif}}, \code{\link{stepvif}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' svy$noise <- rnorm(nrow(svy))
#' a <- sae_model_auto(svy, Y ~ x1 + x2 + noise, area = "HID", verbose = FALSE)
#' a$xvarlist
#' @export
sae_model_auto <- function(data, y, x = NULL, area, weights = NULL, varest = "h3", uniqid = NULL, lny = FALSE,
                           pr = 5, stepvif_threshold = 5, seed = 123456789, method = "vselect", verbose = TRUE) {
  yx <- .parse_yx(y, x)
  .set_seed(seed)
  pr1 <- pr / 100
  df <- as.data.frame(data)
  ok <- stats::complete.cases(df[c(yx$y, yx$x, area)])
  df$.w <- if (is.null(weights)) 1 else if (is.character(weights)) as.numeric(df[[weights]]) else as.numeric(weights)
  df <- df[ok, , drop = FALSE]
  w <- df$.w
  okvar <- .ssort(.rmcoll(.cols(df, yx$x), yx$x))
  n <- 1; log <- character(0)
  repeat {
    okvar <- .ssort(.rmcoll(.cols(df, okvar), okvar))
    postvif <- stepvif(df, okvar, w, stepvif_threshold)
    selected <- .select(method, df, yx$y, postvif, w, pr1)
    if (!length(selected)) stop("No variables were selected for the beta model")
    fitted <- .wls_aw(df[[yx$y]], .cols(df, selected), w)$fitted
    vary <- paste0(selected, "_y_"); vary2 <- paste0(selected, "_y2_")
    for (v in selected) { df[[paste0(v, "_y_")]] <- df[[v]] * fitted; df[[paste0(v, "_y2_")]] <- df[[v]] * fitted^2 }
    df$.fake <- stats::runif(nrow(df))
    m0 <- fit_lmm(df, yx$y, selected, area, ".w", varest, zvar = ".fake", new = FALSE, uniqid = uniqid, alfatest = "_res")
    df$`_res_alfa` <- m0$alfatest[["_res_alfa"]]
    dfa <- df[is.finite(df$`_res_alfa`), , drop = FALSE]
    alist <- .select(method, dfa, "_res_alfa", c(selected, vary, vary2), dfa$.w, pr1)
    zv <- alist[!grepl("_y2?_$", alist)]
    yh <- sub("_y_$", "", alist[grepl("_y_$", alist)])
    yh2 <- sub("_y2_$", "", alist[grepl("_y2_$", alist)])
    mod <- fit_lmm(df, yx$y, selected, area, ".w", varest, zvar = if (length(zv)) zv, yhat = if (length(yh)) yh,
                   yhat2 = if (length(yh2)) yh2, new = FALSE, uniqid = uniqid)
    tab <- coef_table(mod, "gls")
    tab <- tab[rownames(tab) != "_cons", , drop = FALSE]
    bad <- tab[tab$p_value > pr1, , drop = FALSE]
    if (nrow(bad)) {
      rm <- rownames(bad)[which.max(bad$p_value)]
      msg <- sprintf("p = %.4f >= %g  removing %s", max(bad$p_value), pr1, rm)
      log <- c(log, msg); if (verbose) message(msg)
      okvar <- setdiff(okvar, rm); n <- n + 1
      next
    }
    if (verbose) { message("Final model:"); summary(mod) }
    return(structure(list(model = mod, xvarlist = selected, zvarlist = zv, yhatlist = yh, yhat2list = yh2,
                          nrun = n, log = log), class = "sae_auto"))
  }
}

#' Print methods for wbsae results
#'
#' @description Display the results returned by the model and simulation functions:
#'   \code{sae_auto} (\code{\link{sae_model_auto}}), \code{sae_eb} (\code{\link{sae_sim_h3}},
#'   \code{\link{sae_sim_reml}}, \code{\link{sae_sim_reml2}}), \code{sae_reml}
#'   (\code{\link{sae_model_reml}}, \code{\link{sae_model_reml2}}) and \code{sae_sim}
#'   (\code{\link{sae_sim_lmm}}, \code{\link{sae_sim_ell}}). For first-stage fits see
#'   \code{\link{summary.sae_lmm}}.
#' @param x An object of class \code{sae_auto}, \code{sae_eb}, \code{sae_reml} or
#'   \code{sae_sim}.
#' @param ... Ignored.
#' @return \code{x}, invisibly.
#' @name print_methods
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' print(sae_model_reml(svy, Y ~ x1 + x2, area = "HID"))
#' @export
print.sae_auto <- function(x, ...) {
  cat("Selected x:", x$xvarlist, "\nzvar:", x$zvarlist, "\nyhat:", x$yhatlist, "\nyhat2:", x$yhat2list,
      "\nruns:", x$nrun, "\n")
  summary(x$model)
  invisible(x)
}

#' Run every ELL simulation option and stack the results (sae sim auto)
#'
#' @description
#' Runs \code{\link{sae_sim_lmm}} for every combination of variance decomposition (ELL, H3),
#' EB or not, normal or non-normal location effects and household errors, bootstrap or
#' parametric drawing, and with or without the alpha model, and stacks the estimates. The result
#' shows how sensitive the estimates are to these choices.
#'
#' @inheritParams sae_sim_lmm
#' @param verbose Print a line for each option.
#' @details Options that fail (for example, a negative \eqn{\sigma^2_\eta} in a bootstrap sample)
#'   are skipped with a warning.
#' @return A data frame: the estimates of each option, with columns identifying the option
#'   (\code{varest}, \code{ebest}, \code{epsilon}, \code{eta}, \code{bootstrap}, \code{hetero},
#'   \code{indeps}, \code{group}) and the first-stage scalars (\code{\link{lmm_scalars}}).
#' @seealso \code{\link{sae_sim_lmm}}, \code{\link{sae_model_auto}}
#' @examples
#' \donttest{
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#' a <- sae_sim_auto(svy, Y ~ x1 + x2, area = "HID", matin = cen, pwcensus = "hhsize",
#'                   uniqid = "hhid", rep = 5, aggids = 2, plinevar = "pvar",
#'                   indicators = "fgt0")
#' table(a$group)
#' }
#' @export
sae_sim_auto <- function(data, y, x = NULL, area, matin, pwcensus, uniqid, rep, aggids, weights = NULL, psu = NULL,
                         zvar = NULL, yhat = NULL, yhat2 = NULL, lny = TRUE, plines = NULL, plinevar = NULL,
                         seed = 123456789, vce = NULL, indicators = c("fgt0", "fgt1", "fgt2"), verbose = FALSE) {
  has_het <- length(c(.as_list(zvar), .as_list(yhat), .as_list(yhat2))) > 0
  outs <- list(); counter <- 1
  for (vest in c("ell", "h3")) for (best in c(TRUE, FALSE)) {
    combos <- if (best) list(c("normal", "normal", "TRUE")) else {
      boots <- if (vest == "h3") "TRUE" else c("TRUE", "FALSE")
      g <- expand.grid(b = boots, t = c("normal", "nonnormal"), e = c("normal", "nonnormal"), stringsAsFactors = FALSE)
      lapply(seq_len(nrow(g)), function(i) c(g$e[i], g$t[i], g$b[i]))
    }
    for (cb in combos) for (het in c(TRUE, FALSE)) {
      eps <- cb[1]; et <- cb[2]; boot <- as.logical(cb[3])
      label <- sprintf("varest(%s), epsilon(%s), eta(%s), %s, %s, %s", vest, eps, et, if (boot) "bootstrap" else "",
                       if (best) "ebest" else "", if (het) "hetero" else "")
      if (verbose) message(sprintf("Running simulation option (%d): %s", counter, label))
      r <- tryCatch(sae_sim_lmm(data, y, x, area, matin = matin, pwcensus = pwcensus, uniqid = uniqid, rep = rep,
                                varest = vest, weights = weights, eta = et, epsilon = eps, psu = psu, lny = lny,
                                plines = plines, plinevar = plinevar, bootstrap = boot, ebest = best, new = best,
                                seed = seed, indicators = indicators, aggids = aggids, vce = vce,
                                zvar = if (het) zvar, yhat = if (het) yhat, yhat2 = if (het) yhat2),
                    error = function(e) { warning(sprintf("option (%d) %s failed: %s", counter, label, conditionMessage(e))); NULL })
      if (!is.null(r)) {
        est <- r$estimates
        est$ebest <- if (best) "ebest" else ""; est$varest <- vest; est$epsilon <- eps; est$eta <- et
        est$bootstrap <- if (boot) "bootstrap" else ""; est$hetero <- if (het && has_het) "hetero" else ""
        est$indeps <- paste(.parse_yx(y, x)$x, collapse = " "); est$group <- counter
        sc <- lmm_scalars(r$model)
        for (k in names(sc)) est[[k]] <- sc[[k]]
        outs[[length(outs) + 1]] <- est
      }
      counter <- counter + 1
    }
  }
  if (!length(outs)) return(data.frame())
  allc <- unique(unlist(lapply(outs, names)))
  do.call(rbind, lapply(outs, function(d) { for (m in setdiff(allc, names(d))) d[[m]] <- NA; d[allc] }))
}
