# Second stage of the traditional ELL / PovMap approach (sae sim ell / sae sim lmm).
# Port of povmap.ado (second stage) and Mata _s2sc_sim_cols2.

.sim_params <- function(model, rep, bootstrap, etanorm, epsnorm, EB, vce_code) {
  f <- model$fit
  hheff <- !is.null(f$alpha)
  P <- vector("list", rep)
  if (!bootstrap) {
    if (model$varest == "h3") stop("Parametric drawing with H3 option is not allowed")
    if (EB) stop("Parametric drawing with EB option is not allowed")
    bsim <- .chol_draw(rep, f$b_gls, f$V_gls)
    s2 <- f$sigma_eta2; v <- f$var_sigma_eta2
    locerr <- if (etanorm) stats::rgamma(rep, shape = s2^2 / v, scale = v / s2) else NULL
    asim <- if (hheff) .chol_draw(rep, f$alpha$b, f$alpha$V) else NULL
    for (r in seq_len(rep))
      P[[r]] <- list(b = bsim[r, ], a = if (hheff) asim[r, ] else NULL, maxA = f$maxA, varr = f$varr,
                     s2u = if (etanorm) locerr[r] else s2, eta_vec = f$loc[, 2], eps_vec = f$eps, loc = NULL,
                     s2e = f$ols$mse - f$sigma_eta2)
  } else {
    fits <- .bootstrap_fits(model$prep, model$varest, vce_code, EB, rep)
    for (r in seq_len(rep)) {
      bf <- fits[[r]]
      P[[r]] <- list(b = bf$b_gls, a = if (is.null(bf$alpha)) NULL else bf$alpha$b, maxA = bf$maxA,
                     varr = bf$varr, s2u = bf$sigma_eta2, eta_vec = bf$loc[, 2], eps_vec = bf$eps,
                     loc = if (EB) bf$loc else NULL, s2e = bf$ols$mse - bf$sigma_eta2)
    }
  }
  P
}

#' Draw the model parameters used by the ELL simulation
#'
#' @description
#' Draws \code{rep} sets of parameters (\eqn{\beta}, alpha-model coefficients and variance
#' components) in the way the second stage of \code{\link{sae_sim_lmm}} does: parametrically or by
#' cluster bootstrap.
#'
#' @param model A \code{sae_lmm} object.
#' @param rep Number of parameter sets.
#' @param bootstrap Cluster bootstrap instead of parametric drawing (always used for H3).
#' @param eta,epsilon \code{"normal"} or \code{"nonnormal"}.
#' @param ebest Empirical-best location effects; defaults to the setting of \code{model}.
#' @param seed Random seed. The session's random-number state is restored on exit.
#' @param vce OLS variance estimator used in the bootstrap refits; defaults to the model's.
#'
#' @details Parametric drawing (ELL only): \eqn{\beta \sim N(\hat\beta_{GLS}, \hat V_{GLS})},
#'   alpha coefficients from their estimated normal distribution, and \eqn{\sigma^2_\eta} from a
#'   gamma distribution with the estimated mean and sampling variance. Bootstrap: the first stage is
#'   refitted on samples of areas (or PSUs) drawn with replacement.
#' @return A list of \code{rep} parameter sets, each a list with \code{b}, \code{a}, \code{maxA},
#'   \code{varr}, \code{s2u}, \code{s2e}, \code{eta_vec}, \code{eps_vec} and \code{loc}.
#' @seealso \code{\link{sae_sim_lmm}}, \code{\link{fit_lmm}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' m <- sae_model_ell(svy, Y ~ x1 + x2, area = "HID", ebest = FALSE)
#' p <- draw_parameters(m, rep = 3)
#' t(sapply(p, function(s) c(s$b, s2u = s$s2u)))
#' @export
draw_parameters <- function(model, rep, bootstrap = FALSE, eta = "normal", epsilon = "normal", ebest = NULL,
                            seed = 123456789, vce = NULL) {
  .set_seed(seed)
  eb <- if (is.null(ebest)) model$ebest else ebest
  if (model$varest == "h3") bootstrap <- TRUE
  .sim_params(model, rep, bootstrap, eta == "normal", epsilon == "normal", eb,
              .VCE_CODES[[if (is.null(vce)) model$vce else vce]])
}

# household error variance in the census implied by the alpha model
.hetero_sigma <- function(cen, model, xb, a, maxA, varr) {
  parts <- list()
  z <- cen$mat(model$zvar)
  if (!is.null(z)) parts[[length(parts) + 1]] <- z
  if (length(model$yhat)) {
    yh <- if (identical(model$yhat, "_one")) matrix(1, cen$n, 1) else cen$mat(model$yhat)
    parts[[length(parts) + 1]] <- yh * xb
  }
  if (length(model$yhat2)) {
    yh2 <- if (identical(model$yhat2, "_one")) matrix(1, cen$n, 1) else cen$mat(model$yhat2)
    parts[[length(parts) + 1]] <- yh2 * xb^2
  }
  zb <- as.vector(cbind(do.call(cbind, parts), 1) %*% a)
  .alpha_sigma(exp(zb), maxA, varr)
}

#' ELL simulation of welfare in the census (sae sim lmm / sae sim ell)
#'
#' @description
#' Second stage of the ELL (PovMap) method. The function fits the first stage (\code{\link{fit_lmm}})
#' and draws \code{rep} sets of model parameters. For each set it simulates welfare for every
#' census household, \eqn{y^*_{ch} = x_{ch}'\beta^* + \eta^*_c + \varepsilon^*_{ch}}, and computes
#' the requested indicators at every aggregation level. Estimates are means over simulations;
#' their standard errors are the standard deviations over simulations. \code{sae_sim_ell} is
#' \code{sae sim ell}: \code{sae_sim_lmm} with \code{varest = "ell"} and \code{new = TRUE}.
#'
#' @inheritParams fit_lmm
#' @param matin Census file created with \code{\link{sae_data_import}}.
#' @param pwcensus Census expansion factor (e.g. household size); indicators are per individual.
#' @param uniqid Household identifier.
#' @param rep Number of simulations.
#' @param eta,epsilon Drawing of location effects and household errors: \code{"normal"}, or
#'   \code{"nonnormal"} to resample the empirical first-stage effects and residuals. With
#'   \code{ebest = TRUE} both are forced to \code{"normal"}.
#' @param lny The dependent variable is the log of welfare; simulated values are exponentiated.
#' @param plines Numeric poverty lines.
#' @param plinevar Census variable holding a household-specific poverty line (instead of
#'   \code{plines}).
#' @param bootstrap Draw the parameters by cluster bootstrap instead of parametrically (forced
#'   for H3).
#' @param ebest Draw the location effects of sampled areas from their empirical-best conditional
#'   distribution (requires \code{bootstrap = TRUE} and \code{new = TRUE}). Not recommended; use
#'   \code{\link{sae_sim_h3}} for CensusEB.
#' @param seed Random seed (default 123456789, as in Stata). The session's random-number state is restored on exit.
#' @param ydump Path of a \code{.wbsae} file in which every simulated welfare vector is saved
#'   (see \code{\link{sae_data_export}}, \code{\link{sae_proc_indicators}}).
#' @param ydumpdta Optional path to which the ydump is also exported (\code{.dta}, \code{.csv},
#'   \code{.rds}).
#' @param numfiles,prefix,saveold Options of the export, as in \code{\link{sae_data_export}}.
#' @param results Optional \code{.csv} path for the estimates.
#' @param addvars Census variables added to the ydump (for example, to group results later with
#'   \code{\link{sae_proc_stats}}).
#' @param indicators Indicators: any of \code{"fgt0"}, \code{"fgt1"}, \code{"fgt2"},
#'   \code{"ge0"}, \code{"ge1"}, \code{"ge2"}, \code{"gini"} (a vector or a space-separated
#'   string). The mean is always computed.
#' @param aggids Aggregation levels: the number of trailing digits truncated from the census
#'   area identifier, e.g. \code{c(0, 2)} for areas and for \code{trunc(area/100)}. A level with
#'   at least as many digits as the identifier gives the national total (\code{Unit = 0}).
#' @param allmata,colprocess Accepted for compatibility with Stata; they have no effect.
#' @param ... For \code{sae_sim_ell}, arguments passed to \code{sae_sim_lmm}.
#'
#' @details
#' Parameters are drawn by \code{\link{draw_parameters}}. In the parametric option,
#' \eqn{\beta^* \sim N(\hat\beta_{GLS}, \hat V)} and \eqn{\sigma^{2*}_\eta} is drawn from a gamma
#' distribution. Location effects are drawn per census area, and household errors from
#' \eqn{N(0, \sigma^2_{\varepsilon,ch})} with the alpha model, or from the empirical residuals.
#' Rows of the census with a missing model variable are excluded. FGT indicators count a household
#' as poor when \eqn{y \le z}.
#'
#' Results differ from Stata's by Monte Carlo error only, because R and Stata use different
#' random-number generators. The run-to-run standard deviation of an area estimate is roughly
#' \code{StdErr / sqrt(rep)}.
#'
#' @return An object of class \code{sae_sim}, a list with
#' \item{estimates}{Data frame with one row per unit of every aggregation level: \code{nSim},
#'   \code{Unit}, \code{nHHLDs}, \code{nIndividuals}, \code{Mean}, \code{avg_<indicator><line>},
#'   \code{StdErr} and \code{se_<indicator><line>}. \code{<line>} is \code{_<plinevar>}, or the
#'   line value with the decimal point replaced by \code{_} (\code{\link{pline_name}}).}
#' \item{model}{The first-stage fit (\code{sae_lmm}).}
#' \item{ydump}{Path of the ydump file, if any.}
#' \item{settings}{List of the options used.}
#'
#' @references Elbers, C., Lanjouw, J. O. and Lanjouw, P. (2003). Micro-level estimation of
#'   poverty and inequality. \emph{Econometrica}, 71(1), 355--364.
#' @seealso \code{\link{sae_sim_h3}} (CensusEB, recommended), \code{\link{fit_lmm}},
#'   \code{\link{sae_proc_indicators}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#'
#' # sae sim ell Y x1 x2 [aw=weights], area(HID) eta(normal) eps(normal) lny ///
#' #     uniqid(hhid) pwcensus(hhsize) plinevar(pvar) rep(20) indicators(fgt0) aggids(0 2)
#' r <- sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", weights = "weights", matin = cen,
#'                  pwcensus = "hhsize", uniqid = "hhid", eta = "normal", epsilon = "normal",
#'                  lny = TRUE, plinevar = "pvar", rep = 20, indicators = "fgt0",
#'                  aggids = c(0, 2))
#' head(r$estimates)
#' @export
sae_sim_lmm <- function(data, y, x = NULL, area, matin, pwcensus, uniqid, rep, varest = "ell", weights = NULL,
                        eta = "normal", epsilon = "normal", zvar = NULL, yhat = NULL, yhat2 = NULL, psu = NULL,
                        lny = FALSE, plines = NULL, plinevar = NULL, bootstrap = FALSE, ebest = FALSE,
                        seed = 123456789, ydump = NULL, ydumpdta = NULL, numfiles = 1, prefix = NULL,
                        saveold = FALSE, results = NULL, addvars = NULL, indicators = NULL, aggids = NULL,
                        vce = NULL, new = FALSE, method = NULL, allmata = TRUE, colprocess = 1, verbose = FALSE) {
  yx <- .parse_yx(y, x)
  varest <- tolower(varest); eta <- tolower(eta); epsilon <- tolower(epsilon)
  .check_method(method)
  if (!eta %in% c("normal", "nonnormal") || !epsilon %in% c("normal", "nonnormal"))
    stop("You must specify drawing method for eta and epsilon as normal or nonnormal")
  if (!is.null(plinevar) && length(plines)) stop("You must specify only one option: plinevar or plines")
  if (!varest %in% c("h3", "ell")) stop("Either H3 or ELL method must be specified")
  if (varest == "h3" && !bootstrap) {
    bootstrap <- TRUE
    message("You chose H3, parameters must be obtained via bootstrap I changed it for you.")
  }
  if (varest == "ell" && ebest) {
    msg <- paste("Please note that we do not recommend authors use this method of ELL, please see Corral,",
                 "Molina, Nguyen (2020) for the reasons. This is only provided for replication of old results.")
    if (!new && bootstrap) stop(msg)
    message(msg)
  }
  pl_list <- sort(as.numeric(.as_list(plines)))
  plines_used <- if (!is.null(plinevar)) list(plinevar) else as.list(pl_list)
  pi <- parse_indicators(indicators)
  aggids <- sort(as.numeric(.as_list(aggids)))
  if (length(pi$fgt) && length(aggids) && !length(plines_used) && !is.null(indicators))
    stop("FGT indicators require plines() or plinevar()")
  do_inds <- length(aggids) > 0 && (length(plines_used) > 0 || (!is.null(indicators) && !length(pi$fgt)))
  if (!do_inds && is.null(ydump))
    stop("You have requested the second stage to run, but forgot to specify where to save your ydump, ",
         "or options for processing: indicators(), aggids(), and plinevar() or plines()")
  etanorm <- eta == "normal"; epsnorm <- epsilon == "normal"
  if (ebest && (!etanorm || !epsnorm)) {
    message("I've changed your selection from semi-parametric to normal. When EB is chosen, only normal eta and epsilon drawings are allowed")
    etanorm <- epsnorm <- TRUE
  }
  vce <- tolower(if (is.null(vce)) (if (new) "robust" else "ell") else vce)
  .set_seed(seed)
  prep <- .prepare(data, yx$y, yx$x, area, weights, zvar, yhat, yhat2, uniqid, psu, verbose = verbose)
  fit <- .estimate_all(prep$y, prep$X, prep$w, prep$codes, prep$area_ids, prep$z, prep$yh, prep$yh2,
                       varest, .VCE_CODES[[vce]], ebest, FALSE)
  if (fit$sigma_eta2 < 0) stop("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
  if (fit$sigma_eps2 < 0) stop("Your variance of epsilon value is negative, please revise the model")
  model <- .lmm_result(varest, prep, fit, vce, ebest)
  if (verbose) summary(model)
  if (rep <= 0) return(structure(list(model = model, estimates = NULL, ydump = NULL, settings = list()), class = "sae_sim"))
  hheff <- !is.null(fit$alpha)
  params <- .sim_params(model, rep, bootstrap, etanorm, epsnorm, ebest, .VCE_CODES[[vce]])
  addv <- unique(c(.as_list(addvars), if (!is.null(plinevar)) plinevar))
  extra <- c(model$zvar, setdiff(c(model$yhat, model$yhat2), "_one"), addv)
  cen <- .census(matin, c(model$xvar, pwcensus, area), area, extra)
  Xc <- cbind(cen$mat(model$xvar), 1)
  wc <- cen$col(pwcensus)
  G <- length(cen$area_ids)
  writer <- if (!is.null(ydump)) .ydump_writer(ydump, cen, pwcensus, rep, addv, list(lny = lny)) else NULL
  acc <- NULL
  if (do_inds) {
    plan <- .agg_plan(cen$area, aggids)
    nm <- indicator_names(pi$fgt, plines_used, pi$ge, pi$gini)
    acc <- .accumulator(plan, nm)
    plv <- if (!is.null(plinevar)) stats::setNames(list(cen$col(plinevar)), plinevar) else NULL
  }
  for (s in seq_len(rep)) {
    p <- params[[s]]
    if (ebest) {
      me <- .match_area_effects(cen$area_ids, p$loc[, 1], p$loc[, 2], p$loc[, 3], p$s2u)
      etas <- stats::rnorm(G, me$mean, sqrt(me$var))
    } else if (etanorm) {
      etas <- stats::rnorm(G, 0, sqrt(p$s2u))
    } else etas <- p$eta_vec[sample.int(length(p$eta_vec), G, replace = TRUE)]
    xb <- as.vector(Xc %*% p$b)
    if (epsnorm) {
      eps <- if (hheff) stats::rnorm(cen$n, 0, sqrt(.hetero_sigma(cen, model, xb, p$a, p$maxA, p$varr)))
             else stats::rnorm(cen$n, 0, sqrt(p$s2e))
    } else eps <- p$eps_vec[sample.int(length(p$eps_vec), cen$n, replace = TRUE)]
    ysim <- xb + eps + etas[cen$codes]
    if (lny) ysim <- exp(ysim)
    if (!is.null(writer)) writer$add(ysim)
    if (!is.null(acc)) {
      b <- .compute_block(ysim, wc, plan, pi$fgt, plines_used, plv, pi$ge, pi$gini)
      acc$add(b$nind, b$vals)
    }
    .dot(s, verbose)
  }
  if (!is.null(writer)) writer$close()
  est <- NULL
  if (!is.null(acc)) {
    est <- acc$frame(TRUE); est$.level <- NULL
    if (!is.null(results)) utils::write.csv(est, results, row.names = FALSE)
  }
  if (!is.null(ydumpdta) && !is.null(ydump))
    sae_data_export(ydump, numfiles = numfiles, prefix = prefix, datasave = ydumpdta, saveold = saveold)
  structure(list(model = model, estimates = est, ydump = ydump,
                 settings = list(varest = varest, bootstrap = bootstrap, eta = if (etanorm) "normal" else "nonnormal",
                                 epsilon = if (epsnorm) "normal" else "nonnormal", ebest = ebest, rep = rep)),
            class = "sae_sim")
}

#' @rdname sae_sim_lmm
#' @export
sae_sim_ell <- function(data, y, x = NULL, area, ..., new = TRUE) sae_sim_lmm(data, y, x, area, varest = "ell", new = new, ...)

#' @rdname print_methods
#' @export
print.sae_sim <- function(x, ...) {
  cat("Simulation settings:", paste(names(x$settings), unlist(x$settings), sep = "=", collapse = ", "), "\n")
  if (!is.null(x$estimates)) print(utils::head(x$estimates, 20))
  invisible(x)
}
