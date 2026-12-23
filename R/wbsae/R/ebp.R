# EB / CensusEB under REML-fitted nested error models with parametric bootstrap MSE.
#   sae_sim_reml  : sae_ebp.ado + Mata _s2sc_sim_ebp   (Molina & Rao 2010, one-fold)
#   sae_sim_reml2 : sae_ebp_two.ado + Mata _s2sc_sim_ebp2 (Marhuenda et al. 2017, two-fold)

.svy_block <- function(welfare, w, area_svy, aggids, pi, plines, nm) {
  plan <- .agg_plan(area_svy, aggids)
  b <- .compute_block(welfare, w, plan, pi$fgt, plines, NULL, pi$ge, pi$gini)
  out <- data.frame(Unit = plan$unit, nHHLDs = plan$nHHLDs, nIndividuals = b$nind)
  for (j in seq_along(nm)) out[[nm[j]]] <- b$vals[, j]
  out$.level <- plan$level
  out
}

# groupfunction [aw=nIndividuals] of census simulations plus the appended survey rows
.combine_append <- function(cen_df, svy_df, nm) {
  m <- merge(cen_df, svy_df, by = c(".level", "Unit"), all = TRUE, suffixes = c("", "_s"))
  z0 <- function(v) ifelse(is.na(v), 0, v)
  nc <- z0(m$nIndividuals); ns <- z0(m$nIndividuals_s)
  out <- data.frame(nSim = ifelse(is.na(m$nSim), cen_df$nSim[1], m$nSim), Unit = m$Unit,
                    nIndividuals = nc + ns, nHHLDs = z0(m$nHHLDs) + z0(m$nHHLDs_s))
  for (v in nm) out[[v]] <- (z0(m[[v]]) * nc + z0(m[[paste0(v, "_s")]]) * ns) / (nc + ns)
  out$.level <- m$.level
  out <- out[order(out$Unit, out$.level), ]
  rownames(out) <- NULL
  out
}

.finish_eb <- function(est, mse, nm, mcrep, bsrep) {
  out <- est[c("Unit", "nIndividuals", "nHHLDs", nm)]
  out <- cbind(data.frame(MC = mcrep, BS = bsrep), out)
  if (bsrep > 0) for (j in seq_along(nm)) out[[paste0("mse_", nm[j])]] <- mse[, j] / bsrep
  rownames(out) <- NULL
  out
}

.prep_common <- function(plines, plinevar, indicators, appendsvy, complex, bcox, lnskew) {
  if (bcox && lnskew) stop("lnskew option can't be used with bcox option")
  pl_list <- sort(as.numeric(.as_list(plines)))
  if (!is.null(plinevar) && length(pl_list)) stop("You must specify only one option: plinevar or plines")
  if (!is.null(plinevar) && appendsvy)
    stop("I'm sorry, the plinevar option is not compatible with appendsvy option. If you want EB estimates please use plines()")
  if (complex && appendsvy) stop("Only Census EB is possible with Guadarrama et al's (2016) SAE")
  pi <- parse_indicators(indicators)
  if (appendsvy && (length(pi$ge) || pi$gini)) stop("appendsurvey option only works with FGT indicators")
  plines_used <- if (!is.null(plinevar)) list(plinevar) else as.list(pl_list)
  if (length(pi$fgt) && !length(plines_used)) stop("FGT indicators require plines() or plinevar()")
  list(pi = pi, plines = plines_used)
}

.mc_ebp <- function(cen, beta, s2u, s2e, svy, tr, rep, plan, pi, plines, plv, nm, ysvy, doone = FALSE,
                    appendsvy = FALSE, complex = FALSE, aggids = 0) {
  xb <- as.vector(cen$Xc %*% beta)
  G <- length(cen$area_ids)
  X <- svy$X; w <- svy$w; codes <- svy$codes; ids <- svy$ids
  nd <- tabulate(codes)
  if (complex) {
    sw <- .rs(w, codes); sw2 <- .rs(w^2, codes)
    ybar <- .rs(w * ysvy, codes) / sw
    xbar <- rowsum(w * X, codes, reorder = TRUE) / sw
    gam <- s2u / (s2u + s2e * sw2 / sw^2)
    eta_d <- gam * (ybar - as.vector(xbar %*% beta))
    var_d <- s2u * (1 - gam)
  } else {
    eta_d <- .blups_onefold(ysvy, X, beta, codes, s2u, s2e)$u
    var_d <- s2u * (1 - s2u / (s2u + s2e / nd))
  }
  me <- .match_area_effects(cen$area_ids, ids, eta_d, var_d, s2u)
  acc <- .accumulator(plan, nm)
  svy_welfare <- NULL
  for (s in seq_len(rep)) {
    e_c <- if (doone) stats::rnorm(G, 0, sqrt(s2u)) else stats::rnorm(G, me$mean, sqrt(me$var))
    yc <- xb + e_c[cen$codes] + stats::rnorm(cen$n, 0, sqrt(s2e))
    welfare <- .to_welfare(tr, yc)
    b <- .compute_block(welfare, cen$wc, plan, pi$fgt, plines, plv, pi$ge, pi$gini)
    acc$add(b$nind, b$vals)
    if (doone && s == 1) {
      pos <- match(ids, cen$area_ids)
      eta_area <- ifelse(is.na(pos), 0, e_c[pos])
      ystar <- as.vector(X %*% beta) + eta_area[codes] + stats::rnorm(nrow(X), 0, sqrt(s2e))
      svy_welfare <- .to_welfare(tr, ystar)
    }
  }
  est <- acc$frame(FALSE)
  if (appendsvy) {
    wel <- if (doone) svy_welfare else .to_welfare(tr, ysvy)
    est <- .combine_append(est, .svy_block(wel, w, svy$area, aggids, pi, plines, nm), nm)
  }
  list(est = est, svy_welfare = svy_welfare)
}

#' EB and CensusEB under a one-fold REML model with bootstrap MSE (sae sim reml)
#'
#' @description
#' Empirical best estimates of welfare indicators under the nested error model of Molina and Rao
#' (2010), fitted by REML (\code{\link{sae_model_reml}}), with MSE by parametric bootstrap. By
#' default the function computes CensusEB estimates, which simulate every census household. With
#' \code{appendsvy = TRUE} it computes EB estimates proper, which combine the simulated
#' non-sampled households with the observed welfare of the sampled ones.
#'
#' @param data Survey data frame.
#' @param y Dependent variable name, or a formula \code{y ~ x1 + x2} of variable names (create a
#'   transformed variable, such as \code{log(y)}, before the call).
#' @param x Covariate names.
#' @param area Area variable, with numeric identifiers (a factor is converted from its labels,
#'   which must be numbers).
#' @param matin Census file created with \code{\link{sae_data_import}}.
#' @param pwcensus Census expansion factor.
#' @param uniqid Household identifier (required).
#' @param mcrep Number of Monte Carlo simulations.
#' @param bsrep Number of bootstrap replications (0 for no MSE).
#' @param aggids Aggregation levels (see \code{\link{sae_sim_lmm}}).
#' @param indicators Indicators (see \code{\link{sae_sim_lmm}}). With \code{appendsvy} only FGT
#'   indicators are allowed.
#' @param pwsurvey Survey weights, used by \code{appendsvy} (to combine survey and census
#'   households) and by \code{complex}.
#' @param lny,bcox,lnskew Transformation of the dependent variable: log, zero-skewness Box-Cox
#'   (\code{\link{bcskew0}}) or zero-skewness log-shift (\code{\link{lnskew0}}).
#' @param seed Random seed (default 12345, as in Stata). The session's random-number state is restored on exit.
#' @param plines Numeric poverty lines.
#' @param plinevar Census poverty-line variable (not allowed with \code{appendsvy}).
#' @param appendsvy Combine the census simulations with the survey sample (EB estimator);
#'   the survey weights must not exceed 20 times the number of observations.
#' @param complex Use the survey-weighted EB of Guadarrama et al. (2016) for the area effects
#'   (CensusEB only).
#' @param verbose Print the model and progress.
#'
#' @details
#' Area effects of sampled areas are drawn from \eqn{N(\hat u_d, \sigma^2_u(1 - \gamma_d))}, with
#' \eqn{\gamma_d = \sigma^2_u / (\sigma^2_u + \sigma^2_e / n_d)}, and those of other areas from
#' \eqn{N(0, \sigma^2_u)}. The bootstrap generates a census and a matching survey from the fitted
#' model, refits the REML model on the bootstrap survey (re-running non-converged replications, at
#' most 20 times) and averages the squared errors. Simulated estimates differ from Stata's by Monte
#' Carlo error only.
#'
#' @return An object of class \code{sae_eb} (see \code{\link{sae_sim_censuseb}}) whose
#'   \code{estimates} have the columns \code{MC}, \code{BS}, \code{Unit}, \code{nIndividuals},
#'   \code{nHHLDs}, \code{Mean}, \code{avg_*} and \code{mse_*}, and whose \code{model} is a
#'   \code{sae_reml} fit.
#' @references
#' Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty indicators.
#' \emph{Canadian Journal of Statistics}, 38(3), 369--385.
#'
#' Guadarrama, M., Molina, I. and Rao, J. N. K. (2016). A comparison of small area estimation
#' methods for poverty mapping. \emph{Statistics in Transition new series}, 17(1), 41--66.
#' @seealso \code{\link{sae_model_reml}}, \code{\link{sae_sim_reml2}}, \code{\link{sae_sim_h3}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#' z <- stata_pctile(svy$E_Y, c(25))
#'
#' # sae sim reml Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) pline(z) ///
#' #     mcrep(20) bsrep(5) indicators(fgt0) aggids(0) matin(census) appendsvy
#' r <- sae_sim_reml(svy, Y ~ x1 + x2, area = "HID", lny = TRUE, uniqid = "hhid",
#'                   pwcensus = "hhsize", plines = z, mcrep = 20, bsrep = 5,
#'                   indicators = "fgt0", aggids = 0, matin = cen, appendsvy = TRUE)
#' head(r$estimates)
#' @export
sae_sim_reml <- function(data, y, x = NULL, area, matin, pwcensus, uniqid, mcrep, bsrep, aggids,
                         indicators = NULL, pwsurvey = NULL, lny = FALSE, bcox = FALSE, lnskew = FALSE,
                         seed = 12345, plines = NULL, plinevar = NULL, appendsvy = FALSE, complex = FALSE,
                         verbose = FALSE) {
  if (is.null(uniqid)) stop("Option uniqid() required")
  yx <- .parse_yx(y, x)
  pc <- .prep_common(plines, plinevar, indicators, appendsvy, complex, bcox, lnskew)
  aggids <- sort(as.numeric(.as_list(aggids)))
  .set_seed(seed)
  df <- as.data.frame(data)
  df[[area]] <- .num_id(df[[area]], area)
  df <- df[stats::complete.cases(df[c(yx$y, yx$x, area, pwsurvey)]), , drop = FALSE]
  kept <- .ssort(.rmcoll(.cols(df, yx$x), yx$x))
  ft <- .fit_transform(as.numeric(df[[yx$y]]), lny, bcox, lnskew)
  tr <- ft$tr
  df$.lhs <- ft$values
  df <- df[is.finite(df$.lhs), , drop = FALSE]
  df <- df[order(df[[area]], df[[uniqid]]), , drop = FALSE]
  X <- cbind(.cols(df, kept), 1)
  ysvy <- df$.lhs
  gc <- .group_codes(as.numeric(df[[area]]))
  w <- if (!is.null(pwsurvey)) as.numeric(df[[pwsurvey]]) else rep(1, nrow(df))
  if (appendsvy && !complex && sum(w) > 20 * length(w))
    stop("Your weights are more than 20 times your number of observations, this is inconsistent with appending")
  f <- fit_nested(ysvy, X, gc$codes)
  model <- .reml_result(f, kept, yx$y, nrow(df), length(gc$ids))
  if (verbose) print(model)
  svy <- list(X = X, w = w, codes = gc$codes, ids = gc$ids, area = as.numeric(df[[area]]))
  cen <- .census(matin, c(kept, pwcensus, area), area, if (!is.null(plinevar)) plinevar else character(0))
  cen$Xc <- cbind(cen$mat(kept), 1); cen$wc <- cen$col(pwcensus)
  plan <- .agg_plan(cen$area, aggids)
  nm <- indicator_names(pc$pi$fgt, pc$plines, pc$pi$ge, pc$pi$gini)
  plv <- if (!is.null(plinevar)) stats::setNames(list(cen$col(plinevar)), plinevar) else NULL
  run <- function(beta, s2u, s2e, rep, ys, doone = FALSE)
    .mc_ebp(cen, beta, s2u, s2e, svy, tr, rep, plan, pc$pi, pc$plines, plv, nm, ys, doone, appendsvy, complex, aggids)
  est <- run(f$beta, f$sigma2_u, f$sigma2_e, mcrep, ysvy)$est
  mse <- NULL; z <- 0; repitio <- 0
  while (z < bsrep) {
    S_r <- run(f$beta, f$sigma2_u, f$sigma2_e, 1, ysvy, doone = TRUE)
    S <- as.matrix(S_r$est[nm])
    ynew <- .to_model(tr, S_r$svy_welfare)
    fb <- if (all(is.finite(ynew))) fit_nested(ynew, X, gc$codes) else NULL
    if (is.null(fb) || !fb$converged) {
      repitio <- repitio + 1
      message(sprintf("Negative sigma eta Sq., I'm re-running this iteration...%d", z + 1))
      if (repitio > 20) stop("Reached a max. number of re-runs (20), I have not converged, revise model")
      next
    }
    Sb <- run(fb$beta, fb$sigma2_u, fb$sigma2_e, mcrep, ynew)$est
    d2 <- (S - as.matrix(Sb[nm]))^2
    mse <- if (is.null(mse)) d2 else mse + d2
    repitio <- 0; z <- z + 1
    .dot(z, verbose)
  }
  structure(list(estimates = .finish_eb(est, mse, nm, mcrep, bsrep), model = model, transform = tr,
                 settings = list(method = "EB-REML", mcrep = mcrep, bsrep = bsrep, appendsvy = appendsvy,
                                 complex = complex)), class = "sae_eb")
}

# conditional mean / s.d. per census subarea (Mata ebp_match_double)
.match_double <- function(cen_sub, cen_area_of_sub, sids, area_of_j, aids, u1, u2, gam, psi, s1, s2, se) {
  J <- length(cen_sub)
  mean <- numeric(J); sd <- rep(sqrt(s2 + s1 + se), J)
  p <- match(cen_sub, sids); hit <- !is.na(p)
  ph <- p[hit]; g <- gam[ph]
  mean[hit] <- u2[ph] + u1[area_of_j[ph]]
  sd[hit] <- sqrt(se * (1 + psi[area_of_j[ph]] * (1 + g * (g - 2))) + s2 * (1 - g))
  a <- match(cen_area_of_sub, aids)
  ah <- !hit & !is.na(a)
  mean[ah] <- u1[a[ah]]
  sd[ah] <- sqrt(se * (1 + psi[a[ah]]) + s2)
  list(mean = mean, sd = sd)
}

.mc_ebp2 <- function(cen, beta, s1, s2, se, svy, tr, rep, plan, pi, plines, plv, nm, ysvy, doone = FALSE,
                     appendsvy = FALSE, aggids = 0, digits = 0) {
  xb <- as.vector(cen$Xc %*% beta)
  X <- svy$X
  b <- .blups_twofold(ysvy, X, beta, svy$acodes, svy$scodes, s1, s2, se)
  cen_sub <- cen$area_ids
  cen_area_of_sub <- trunc(cen_sub / 10^digits)
  md <- .match_double(cen_sub, cen_area_of_sub, svy$sids, b$area_of_j, svy$aids, b$u1, b$u2, b$gamma, b$psi, s1, s2, se)
  cen_aids <- sort(unique(cen_area_of_sub))
  cen_acodes_sub <- match(cen_area_of_sub, cen_aids)
  acc <- .accumulator(plan, nm)
  svy_welfare <- NULL
  for (s in seq_len(rep)) {
    if (doone) {
      e2 <- stats::rnorm(length(cen_sub), 0, sqrt(s2))
      e1 <- stats::rnorm(length(cen_aids), 0, sqrt(s1))
      yc <- xb + e2[cen$codes] + e1[cen_acodes_sub][cen$codes] + stats::rnorm(cen$n, 0, sqrt(se))
      if (s == 1) {
        p2 <- match(svy$sids, cen_sub); eta2 <- ifelse(is.na(p2), 0, e2[p2])[svy$scodes]
        p1 <- match(svy$aids, cen_aids); eta1 <- ifelse(is.na(p1), 0, e1[p1])[svy$acodes]
        ystar <- as.vector(X %*% beta) + eta2 + eta1 + stats::rnorm(nrow(X), 0, sqrt(se))
        svy_welfare <- .to_welfare(tr, ystar)
      }
    } else {
      # each unit ~ N(xb + mean_j, sd_j) independently, as in the Stata code
      yc <- xb + md$mean[cen$codes] + stats::rnorm(cen$n) * md$sd[cen$codes]
    }
    welfare <- .to_welfare(tr, yc)
    bb <- .compute_block(welfare, cen$wc, plan, pi$fgt, plines, plv, pi$ge, pi$gini)
    acc$add(bb$nind, bb$vals)
  }
  est <- acc$frame(FALSE)
  if (appendsvy) {
    wel <- if (doone) svy_welfare else .to_welfare(tr, ysvy)
    est <- .combine_append(est, .svy_block(wel, svy$w, svy$sub, aggids, pi, plines, nm), nm)
  }
  list(est = est, svy_welfare = svy_welfare)
}

#' CensusEB under a two-fold REML model with bootstrap MSE (sae sim reml2)
#'
#' @description
#' CensusEB estimates under the two-fold nested error model of Marhuenda et al. (2017), with
#' area and subarea random effects fitted by REML (\code{\link{sae_model_reml2}}), and their MSE by
#' parametric bootstrap. Estimates can be produced at the subarea and at the area level.
#'
#' @inheritParams sae_sim_reml
#' @param subarea Subarea variable (hierarchical numeric identifier).
#' @param area Number of digits to drop from \code{subarea} to obtain the area.
#'
#' @details As in Stata (\code{_s2sc_sim_ebp2}), each simulated census household is drawn
#'   independently from its conditional distribution
#'   \eqn{N(x'\beta + \hat u_{1d} + \hat u_{2dj}, s^2_{dj})}, which includes the conditional
#'   variance of the area and subarea effects. This leaves the expected value of the mean and of the
#'   FGT indicators unchanged. Inequality indicators computed per simulation (Gini, GE), however, are
#'   larger than with effects shared by all households of a subarea. Subareas not in the survey use
#'   the area effect when their area is sampled, and are otherwise drawn from the unconditional
#'   distribution.
#' @return An object of class \code{sae_eb}, as \code{\link{sae_sim_reml}}.
#' @references Marhuenda, Y., Molina, I., Morales, D. and Rao, J. N. K. (2017). Poverty mapping
#'   in small areas under a twofold nested error regression model. \emph{Journal of the Royal
#'   Statistical Society A}, 180(4), 1111--1136.
#' @seealso \code{\link{sae_model_reml2}}, \code{\link{sae_sim_reml}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#'
#' # sae sim reml2 Y x1 x2, subarea(HID) area(2) lny uniqid(hhid) pwcensus(hhsize) ///
#' #     plinevar(pvar) mcrep(20) bsrep(5) indicators(fgt0) aggids(0 2) matin(census)
#' r <- sae_sim_reml2(svy, Y ~ x1 + x2, subarea = "HID", area = 2, lny = TRUE,
#'                    uniqid = "hhid", pwcensus = "hhsize", plinevar = "pvar",
#'                    mcrep = 20, bsrep = 5, indicators = "fgt0", aggids = c(0, 2),
#'                    matin = cen)
#' head(r$estimates)    # domains (aggids 2) first, then subareas
#' @export
sae_sim_reml2 <- function(data, y, x = NULL, subarea, area, matin, pwcensus, uniqid, mcrep, bsrep, aggids,
                          indicators = NULL, pwsurvey = NULL, lny = FALSE, bcox = FALSE, lnskew = FALSE,
                          seed = 12345, plines = NULL, plinevar = NULL, appendsvy = FALSE, complex = FALSE,
                          verbose = FALSE) {
  if (is.null(uniqid)) stop("Option uniqid() required")
  yx <- .parse_yx(y, x)
  pc <- .prep_common(plines, plinevar, indicators, appendsvy, complex, bcox, lnskew)
  aggids <- sort(as.numeric(.as_list(aggids)))
  .set_seed(seed)
  df <- as.data.frame(data)
  df[[subarea]] <- .num_id(df[[subarea]], subarea)
  df <- df[stats::complete.cases(df[c(yx$y, yx$x, subarea, pwsurvey)]), , drop = FALSE]
  if (nchar(format(trunc(df[[subarea]][1]), scientific = FALSE)) < area)
    stop("The digit value for subarea should be less than the number of digits in area()")
  kept <- .ssort(.rmcoll(.cols(df, yx$x), yx$x))
  ft <- .fit_transform(as.numeric(df[[yx$y]]), lny, bcox, lnskew)
  tr <- ft$tr
  df$.lhs <- ft$values
  df <- df[is.finite(df$.lhs), , drop = FALSE]
  df$.A <- trunc(as.numeric(df[[subarea]]) / 10^area)
  df <- df[order(df$.A, df[[subarea]], df[[uniqid]]), , drop = FALSE]
  X <- cbind(.cols(df, kept), 1)
  ysvy <- df$.lhs
  ga <- .group_codes(df$.A); gs <- .group_codes(as.numeric(df[[subarea]]))
  w <- if (!is.null(pwsurvey)) as.numeric(df[[pwsurvey]]) else rep(1, nrow(df))
  if (appendsvy && sum(w) > 20 * length(w))
    stop("Your weights are more than 20 times your number of observations, this is inconsistent with appending")
  f <- fit_nested(ysvy, X, ga$codes, gs$codes)
  if (!f$converged) stop("xtmixed of your specified model failed to converge")
  model <- .reml_result(f, kept, yx$y, nrow(df), length(ga$ids), length(gs$ids))
  if (verbose) print(model)
  svy <- list(X = X, w = w, acodes = ga$codes, scodes = gs$codes, aids = ga$ids, sids = gs$ids,
              sub = as.numeric(df[[subarea]]))
  cen <- .census(matin, c(kept, pwcensus, subarea), subarea, if (!is.null(plinevar)) plinevar else character(0))
  cen$Xc <- cbind(cen$mat(kept), 1); cen$wc <- cen$col(pwcensus)
  plan <- .agg_plan(cen$area, aggids)
  nm <- indicator_names(pc$pi$fgt, pc$plines, pc$pi$ge, pc$pi$gini)
  plv <- if (!is.null(plinevar)) stats::setNames(list(cen$col(plinevar)), plinevar) else NULL
  run <- function(ff, rep, ys, doone = FALSE)
    .mc_ebp2(cen, ff$beta, ff$sigma2_u, ff$sigma2_u2, ff$sigma2_e, svy, tr, rep, plan, pc$pi, pc$plines, plv, nm,
             ys, doone, appendsvy, aggids, area)
  est <- run(f, mcrep, ysvy)$est
  mse <- NULL; z <- 0; repitio <- 0
  while (z < bsrep) {
    S_r <- run(f, 1, ysvy, TRUE)
    S <- as.matrix(S_r$est[nm])
    ynew <- .to_model(tr, S_r$svy_welfare)
    fb <- if (all(is.finite(ynew))) fit_nested(ynew, X, ga$codes, gs$codes) else NULL
    if (is.null(fb) || !fb$converged) {
      repitio <- repitio + 1
      message(sprintf("Negative sigma eta Sq., I'm re-running this iteration...%d", z + 1))
      if (repitio > 20) stop("Reached a max. number of re-runs (20), I have not converged, revise model")
      next
    }
    Sb <- run(fb, mcrep, ynew)$est
    d2 <- (S - as.matrix(Sb[nm]))^2
    mse <- if (is.null(mse)) d2 else mse + d2
    repitio <- 0; z <- z + 1
    .dot(z, verbose)
  }
  structure(list(estimates = .finish_eb(est, mse, nm, mcrep, bsrep), model = model, transform = tr,
                 settings = list(method = "EB-REML-twofold", mcrep = mcrep, bsrep = bsrep, appendsvy = appendsvy)),
            class = "sae_eb")
}
