# CensusEB under Henderson III / ELL fitted models with parametric bootstrap MSE
# (sae sim h3 / sae sim elleb).  Port of sae_mc_bs.ado and Mata _s2sc_sim_molina.

.mc_censuseb <- function(cen, model, fit, tr, rep, plan, pi, plines, plv, nm, doone = FALSE, writer = NULL) {
  hheff <- !is.null(fit$alpha)
  G <- length(cen$area_ids)
  xb <- as.vector(cen$Xc %*% fit$b_gls)
  sig <- if (hheff) sqrt(.hetero_sigma(cen, model, xb, fit$alpha$b, fit$maxA, fit$varr)) else sqrt(fit$sigma_eps2)
  acc <- .accumulator(plan, nm)
  if (!doone) {
    me <- .match_area_effects(cen$area_ids, fit$loc[, 1], fit$loc[, 2], fit$loc[, 3], fit$sigma_eta2)
    sdv <- sqrt(me$var)
  }
  etas <- NULL
  for (s in seq_len(rep)) {
    etas <- if (doone) stats::rnorm(G, 0, sqrt(fit$sigma_eta2)) else stats::rnorm(G, me$mean, sdv)
    ysim <- xb + stats::rnorm(cen$n) * sig + etas[cen$codes]
    welfare <- .to_welfare(tr, ysim)
    if (!is.null(writer)) writer$add(welfare)
    b <- .compute_block(welfare, cen$wc, plan, pi$fgt, plines, plv, pi$ge, pi$gini)
    acc$add(b$nind, b$vals)
  }
  list(est = acc$frame(FALSE), etas = etas)
}

.bm_tocollapse <- function(bmind, plines, plinevar) {
  out <- character(0)
  if ("FGT0" %in% bmind) {
    if (!is.null(plinevar)) out <- c(out, paste0("fgt0_", plinevar))
    for (pl in plines) if (!is.character(pl)) out <- c(out, paste0("fgt0", pline_name(pl)))
  }
  if ("MEAN" %in% bmind) out <- c(out, "theMean")
  out
}

# direct survey estimates at the benchmark level (strict '<' as in Stata)
.direct_bm <- function(welfare, area, wbm, bml, tocollapse, plines, plv_svy) {
  ok <- is.finite(welfare) & is.finite(wbm)
  g <- .trunc_id(area[ok], bml)
  w <- wbm[ok]
  out <- data.frame(Unit2 = sort(unique(g)))
  for (name in tocollapse) {
    if (name == "theMean") v <- welfare[ok]
    else {
      suffix <- substring(name, 5)
      z <- NULL
      for (pl in plines) {
        if (is.character(pl) && suffix == paste0("_", pl)) z <- plv_svy[ok]
        else if (!is.character(pl) && suffix == pline_name(pl)) z <- pl
      }
      v <- as.numeric(welfare[ok] < z)
    }
    s <- tapply(v * w, g, sum) / tapply(w, g, sum)
    out[[name]] <- as.vector(s[as.character(out$Unit2)])
  }
  out
}

.bm_col <- function(name) if (name == "theMean") "bm_Mean" else paste0("bm_", name)
.sae_col <- function(name) if (name == "theMean") "Mean" else paste0("avg_", name)

# ratio benchmarking using the finest level <= bml; applied to rows with level <= bml
.apply_bm <- function(est, plan, bml, direct, tocollapse) {
  lv <- plan$aggids[est$.level]
  okl <- plan$aggids[plan$aggids <= bml]
  if (!length(okl)) stop("benchmarklevel() must be at least as large as the smallest value in aggids()")
  base <- min(okl)
  unit2 <- ifelse(lv <= bml, trunc(est$Unit / 10^(bml - lv)), NA)
  fine <- lv == base
  for (name in tocollapse) {
    col <- .sae_col(name)
    u2 <- unit2[fine]
    agg <- tapply(est[[col]][fine] * est$nIndividuals[fine], u2, sum) / tapply(est$nIndividuals[fine], u2, sum)
    d <- direct[[name]][match(as.numeric(names(agg)), direct$Unit2)]
    ratio <- stats::setNames(d / as.vector(agg), names(agg))
    est[[.bm_col(name)]] <- est[[col]] * ratio[as.character(unit2)]
  }
  est
}

#' CensusEB estimates with parametric bootstrap MSE (sae sim h3 / sae sim elleb)
#'
#' @description
#' Computes empirical best (CensusEB) estimates of welfare indicators for every unit of every
#' aggregation level, and their MSE by parametric bootstrap, following Corral, Molina and Nguyen
#' (2021). The first stage is fitted by Henderson III (\code{sae_sim_h3}) or ELL
#' (\code{sae_sim_elleb}) with survey weights and, optionally, heteroskedastic errors.
#' \code{sae_sim_censuseb} is the common function, with \code{varest} selecting the fit.
#'
#' @inheritParams sae_sim_lmm
#' @param mcrep Number of Monte Carlo simulations for the point estimates.
#' @param bsrep Number of bootstrap replications for the MSE (0 for no MSE).
#' @param varest \code{"h3"} or \code{"ell"}.
#' @param seed Random seed (default 3498743, as in Stata). The session's random-number state is restored on exit.
#' @param bcox Box-Cox transformation of the dependent variable with zero skewness
#'   (\code{\link{bcskew0}}).
#' @param lnskew Log-shift transformation \eqn{\ln(y - k)} with zero skewness
#'   (\code{\link{lnskew0}}).
#' @param lnskew_w As \code{lnskew}, with the skewness weighted by the survey weights.
#' @param s2s_spec Allow survey areas that are absent from the census (their location effects are
#'   drawn from \eqn{N(0, \sigma^2_\eta)} in the bootstrap).
#' @param ydump Path of a \code{.wbsae} file for the \code{mcrep} simulated welfare vectors of the
#'   point estimates.
#' @param addvars Census variables added to the ydump.
#' @param method Accepted for compatibility (see \code{\link{fit_lmm}}).
#' @param benchmarklevel Number of digits to truncate from the area identifier to obtain the
#'   benchmark level, at which the estimates are made to match direct survey estimates.
#' @param bmindicator Indicators to benchmark: \code{"FGT0"} and/or \code{"MEAN"}.
#' @param wbm Survey weight variable for the direct estimates used in benchmarking.
#' @param ... For \code{sae_sim_h3} and \code{sae_sim_elleb}, arguments passed to
#'   \code{sae_sim_censuseb}.
#'
#' @details
#' \strong{Point estimates.} For each of \code{mcrep} simulations, the location effect of each
#' census area is drawn from its EB conditional distribution given the survey (sampled areas) or
#' from \eqn{N(0, \sigma^2_\eta)} (other areas), and household errors from
#' \eqn{N(0, \sigma^2_{\varepsilon,ch})}. Welfare is back-transformed (\code{lny}, \code{bcox},
#' \code{lnskew}) and the indicators are averaged over simulations.
#'
#' \strong{MSE.} Each bootstrap replication generates a census population from the fitted model
#' and computes its true indicators. It also generates a survey sample with the same location effects,
#' refits the model on it, and repeats the Monte Carlo step. The MSE is the average squared difference
#' between the two (Gonzalez-Manteiga et al. 2008). Replications with a negative \eqn{\sigma^2_\eta} are
#' re-run, at most 20 times.
#'
#' \strong{Benchmarking.} With \code{benchmarklevel}, the estimates of FGT0 and/or the mean are
#' multiplied by the ratio of the direct survey estimate to the aggregated small area estimate at the
#' benchmark level, both in the point estimates and in each bootstrap replication.
#'
#' \strong{Differences from Stata.} The transformation parameters are solved exactly (Stata stops
#' iterating at |skewness| < 0.001), so with \code{bcox}/\code{lnskew} the first stage differs
#' slightly from Stata's. Simulated estimates and MSEs differ from Stata's by Monte Carlo error.
#' With \code{mcrep = bsrep = 100}, an area's point estimate typically varies by about 1\% and its
#' MSE by about 15\% from run to run.
#'
#' @return An object of class \code{sae_eb}, a list with
#' \item{estimates}{Data frame with one row per unit of every aggregation level: \code{MC},
#'   \code{BS}, \code{Unit}, \code{nHHLDs}, \code{nIndividuals}, \code{Mean},
#'   \code{avg_<indicator><line>}, benchmarked \code{bm_*} columns if requested, and
#'   \code{mse_<column>} for every estimate.}
#' \item{model}{The first-stage fit (\code{sae_lmm}).}
#' \item{transform}{The transformation (\code{\link{sae_transform}}); \code{$lam} is
#'   \eqn{\lambda} or \eqn{k}.}
#' \item{settings}{Options used.}
#' \item{boot_beta}{Matrix of the GLS coefficients of the bootstrap refits.}
#'
#' @references
#' Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
#' bootstraps. \emph{Journal of Statistical Computation and Simulation}, 91(16), 3304--3357.
#'
#' Gonzalez-Manteiga, W., Lombardia, M. J., Molina, I., Morales, D. and Santamaria, L. (2008).
#' Bootstrap mean squared error of a small-area EBLUP. \emph{Journal of Statistical Computation
#' and Simulation}, 78(5), 443--462.
#'
#' Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
#' models with heteroskedasticity and sampling weights. \emph{World Bank Policy Research Working
#' Paper} 7028.
#'
#' @seealso \code{\link{sae_model_h3}}, \code{\link{sae_sim_reml}}, \code{\link{sae_sim_reml2}},
#'   \code{\link{sae_data_import}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#'
#' # sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
#' #     mcrep(20) bsrep(10) indicators(fgt0) aggids(0 2) matin(census)
#' r <- sae_sim_h3(svy, Y ~ x1 + x2, area = "HID", lny = TRUE, uniqid = "hhid",
#'                 pwcensus = "hhsize", plinevar = "pvar", mcrep = 20, bsrep = 10,
#'                 indicators = "fgt0", aggids = c(0, 2), matin = cen)
#' head(r$estimates)
#' # coefficient of variation of the headcount
#' e <- r$estimates
#' summary(sqrt(e$mse_avg_fgt0_pvar) / e$avg_fgt0_pvar)
#'
#' \donttest{
#' # Box-Cox transformation of welfare, alpha model and benchmarking to domains
#' r2 <- sae_sim_h3(svy, E_Y ~ x1 + x2, area = "HID", bcox = TRUE, zvar = "x2",
#'                  uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
#'                  mcrep = 20, bsrep = 10, indicators = "fgt0", aggids = c(0, 2),
#'                  matin = cen, benchmarklevel = 2, bmindicator = "FGT0", wbm = "weights")
#' r2$transform$lam
#' head(r2$estimates)
#' }
#' @export
sae_sim_censuseb <- function(data, y, x = NULL, area, matin, pwcensus, uniqid, mcrep, bsrep, aggids,
                             indicators = NULL, weights = NULL, varest = "h3", zvar = NULL, yhat = NULL,
                             yhat2 = NULL, lny = FALSE, bcox = FALSE, lnskew = FALSE, lnskew_w = FALSE,
                             s2s_spec = FALSE, seed = 3498743, plines = NULL, plinevar = NULL, ydump = NULL,
                             addvars = NULL, method = NULL, benchmarklevel = NULL, bmindicator = NULL,
                             wbm = NULL, verbose = FALSE) {
  yx <- .parse_yx(y, x)
  varest <- tolower(varest)
  .check_method(method)
  if ((lnskew || lnskew_w) && bcox) stop("lnskew option can't be used with bcox option")
  pl_list <- sort(as.numeric(.as_list(plines)))
  if (!is.null(plinevar) && length(pl_list)) stop("You must specify only one option: plinevar or plines")
  plines_used <- if (!is.null(plinevar)) list(plinevar) else as.list(pl_list)
  pi <- parse_indicators(indicators)
  if (length(pi$fgt) && !length(plines_used)) stop("FGT indicators require plines() or plinevar()")
  aggids <- sort(as.numeric(.as_list(aggids)))
  bmind <- toupper(.as_list(bmindicator))
  if (is.null(benchmarklevel) != (length(bmind) == 0)) stop("benchmarklevel() and bmindicator() must be used together")
  if (length(bmind)) {
    bad <- setdiff(bmind, c("MEAN", "FGT0"))
    if (length(bad)) stop(paste(bad, collapse = " "), " are not supported for benchmarking")
    if (is.null(wbm)) stop("wbm() is required when benchmarking")
  }
  .set_seed(seed)
  df <- as.data.frame(data)
  df[[area]] <- .num_id(df[[area]], area)
  wvec <- NULL
  if (is.character(weights)) wvec <- as.numeric(df[[weights]])
  else if (!is.null(weights)) { wvec <- as.numeric(weights); df$.w <- wvec; weights <- ".w" }
  original_y <- as.numeric(df[[yx$y]])
  touse23 <- stats::complete.cases(df[c(yx$y, yx$x)])
  tw <- if (lnskew_w && !is.null(wvec)) wvec[touse23] else NULL
  ft <- .fit_transform(original_y[touse23], lny, bcox, lnskew || lnskew_w, tw)
  tr <- ft$tr
  df$.lhs <- NA_real_
  df$.lhs[touse23] <- ft$values

  vce_code <- .VCE_CODES[["robust"]]
  prep <- .prepare(df, ".lhs", yx$x, area, weights, zvar, yhat, yhat2, uniqid, NULL, verbose = verbose)
  fit <- .estimate_all(prep$y, prep$X, prep$w, prep$codes, prep$area_ids, prep$z, prep$yh, prep$yh2,
                       varest, vce_code, TRUE, FALSE)
  if (fit$sigma_eta2 < 0) stop("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
  model <- .lmm_result(varest, prep, fit, "robust", TRUE)
  if (verbose) summary(model)

  addv <- unique(c(.as_list(addvars), if (!is.null(plinevar)) plinevar))
  extra <- c(model$zvar, setdiff(c(model$yhat, model$yhat2), "_one"), addv)
  cen <- .census(matin, c(model$xvar, pwcensus, area), area, extra)
  cen$Xc <- cbind(cen$mat(model$xvar), 1)
  cen$wc <- cen$col(pwcensus)
  plan <- .agg_plan(cen$area, aggids)
  nm <- indicator_names(pi$fgt, plines_used, pi$ge, pi$gini)
  plv <- if (!is.null(plinevar)) stats::setNames(list(cen$col(plinevar)), plinevar) else NULL

  tocollapse <- if (length(bmind)) .bm_tocollapse(bmind, plines_used, plinevar) else character(0)
  if (length(bmind)) {
    wb <- as.numeric(df[[wbm]])
    welfare_svy <- if (lny) exp(original_y) else original_y
    plv_svy <- if (!is.null(plinevar)) as.numeric(df[[plinevar]]) else NULL
    direct <- .direct_bm(welfare_svy, as.numeric(df[[area]]), wb, benchmarklevel, tocollapse, plines_used, plv_svy)
    wb_prep <- wb[prep$index]
    plv_prep <- if (!is.null(plinevar)) plv_svy[prep$index] else NULL
  }

  writer <- if (!is.null(ydump)) .ydump_writer(ydump, cen, pwcensus, mcrep, addv) else NULL
  est <- .mc_censuseb(cen, model, fit, tr, mcrep, plan, pi, plines_used, plv, nm, writer = writer)$est
  if (!is.null(writer)) writer$close()
  finvars <- nm
  if (length(bmind)) {
    est <- .apply_bm(est, plan, benchmarklevel, direct, tocollapse)
    finvars <- c(finvars, vapply(tocollapse, .bm_col, ""))
  }

  sige_svy <- sqrt(fit$sige2)
  xb_svy <- as.vector(prep$X %*% fit$b_gls)
  svy_area <- prep$area
  mse <- NULL; all_beta <- list(); z <- 0; repitio <- 0
  if (verbose && bsrep > 0) message("Number of bootstraps: ", bsrep)
  while (z < bsrep) {
    sres <- .mc_censuseb(cen, model, fit, tr, 1, plan, pi, plines_used, plv, nm, doone = TRUE)
    S_df <- sres$est
    for (name in tocollapse) S_df[[.bm_col(name)]] <- S_df[[.sae_col(name)]]
    S <- as.matrix(S_df[finvars])
    pos <- match(svy_area, cen$area_ids)
    hit <- !is.na(pos)
    if (!all(hit) && !s2s_spec)
      stop("ERROR: All areas within the survey should be present within the census data (use s2s_spec = TRUE)")
    eta_s <- numeric(length(svy_area))
    eta_s[hit] <- sres$etas[pos[hit]]
    if (!all(hit)) {
      miss <- unique(svy_area[!hit])
      draws <- stats::rnorm(length(miss), 0, sqrt(fit$sigma_eta2))
      eta_s[!hit] <- draws[match(svy_area[!hit], miss)]
    }
    ystar <- xb_svy + eta_s + stats::rnorm(length(svy_area)) * sige_svy
    if (length(bmind))
      direct_b <- .direct_bm(.to_welfare(tr, ystar), svy_area, wb_prep, benchmarklevel, tocollapse, plines_used, plv_prep)
    fb <- .estimate_all(ystar, prep$X, prep$w, prep$codes, prep$area_ids, prep$z, prep$yh, prep$yh2,
                        varest, vce_code, TRUE, FALSE)
    if (fb$sigma_eta2 < 0) {
      repitio <- repitio + 1
      message(sprintf("Negative sigma eta Sq., I'm re-running this iteration...%d", z + 1))
      if (repitio > 20) stop("Reached a max. number of re-runs (20), sigma eta sq is still negative, fix the model")
      next
    }
    all_beta[[length(all_beta) + 1]] <- fb$b_gls
    Sb <- .mc_censuseb(cen, model, fb, tr, mcrep, plan, pi, plines_used, plv, nm)$est
    if (length(bmind)) Sb <- .apply_bm(Sb, plan, benchmarklevel, direct_b, tocollapse)
    d2 <- (S - as.matrix(Sb[finvars]))^2
    mse <- if (is.null(mse)) d2 else mse + d2
    repitio <- 0; z <- z + 1
    .dot(z, verbose)
  }
  out <- est
  out$nSim <- NULL; out$.level <- NULL
  out <- cbind(data.frame(MC = mcrep, BS = bsrep), out)
  if (bsrep > 0) {
    mse <- mse / bsrep
    for (j in seq_along(finvars)) out[[paste0("mse_", finvars[j])]] <- mse[, j]
  }
  rownames(out) <- NULL
  structure(list(estimates = out, model = model, transform = tr,
                 settings = list(method = "CensusEB", varest = varest, mcrep = mcrep, bsrep = bsrep),
                 boot_beta = if (length(all_beta)) do.call(rbind, all_beta) else NULL), class = "sae_eb")
}

#' @rdname sae_sim_censuseb
#' @export
sae_sim_h3 <- function(data, y, x = NULL, area, ...) sae_sim_censuseb(data, y, x, area, varest = "h3", ...)

#' @rdname sae_sim_censuseb
#' @export
sae_sim_elleb <- function(data, y, x = NULL, area, ...) sae_sim_censuseb(data, y, x, area, varest = "ell", ...)

#' @rdname print_methods
#' @export
print.sae_eb <- function(x, ...) {
  cat("Settings:", paste(names(x$settings), unlist(x$settings), sep = "=", collapse = ", "), "\n")
  print(utils::head(x$estimates, 20))
  invisible(x)
}
