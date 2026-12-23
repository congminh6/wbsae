#' wbsae: Unit-Level Small Area Estimation of Poverty
#'
#' @description
#' R implementation of the World Bank Stata package \code{sae} (version 2.2.4, Mata library
#' \code{lsae_povmap} 0.6) for unit-level small area estimation of poverty and inequality.
#' The package fits nested-error regression models to household survey data and simulates
#' welfare for every household of a census (or another large target data set) to produce
#' area-level estimates of mean welfare, poverty (FGT0, FGT1, FGT2) and inequality (GE(0), GE(1),
#' GE(2), Gini), together with their noise.
#'
#' @details
#' \strong{Methods.}
#' \itemize{
#' \item ELL (Elbers, Lanjouw and Lanjouw 2003): \code{\link{sae_sim_ell}}, \code{\link{sae_sim_lmm}}.
#' \item CensusEB under a Henderson III or ELL fit with parametric bootstrap MSE (Corral, Molina and
#'   Nguyen 2021): \code{\link{sae_sim_h3}}, \code{\link{sae_sim_elleb}}.
#' \item EB and CensusEB under a one-fold nested error model fitted by REML (Molina and Rao 2010):
#'   \code{\link{sae_sim_reml}}.
#' \item CensusEB under a two-fold nested error model (Marhuenda et al. 2017):
#'   \code{\link{sae_sim_reml2}}.
#' }
#' All methods accept survey weights, heteroskedastic household errors through an alpha model
#' (ELL and H3 fits), the transformations \code{lny}, \code{bcox}, \code{lnskew} and \code{lnskew_w},
#' several poverty lines or a poverty-line variable, and any set of hierarchical aggregation levels.
#'
#' \strong{Workflow.}
#' \enumerate{
#' \item Import the census once with \code{\link{sae_data_import}}.
#' \item Fit and select the model on the survey: \code{\link{sae_model_h3}}, \code{\link{sae_model_ell}},
#'   \code{\link{sae_model_reml}}, \code{\link{sae_model_reml2}}, \code{\link{sae_model_auto}}.
#' \item Simulate small area estimates: \code{\link{sae_sim_h3}}, \code{\link{sae_sim_reml}},
#'   \code{\link{sae_sim_reml2}}, \code{\link{sae_sim_ell}}.
#' \item Optionally save the simulated welfare vectors (\code{ydump}) and post-process them with
#'   \code{\link{sae_proc_indicators}} and \code{\link{sae_proc_stats}}.
#' }
#'
#' \strong{Correspondence with Stata.} Every \code{sae} subcommand has a function of the same name
#' (\code{sae sim h3} is \code{sae_sim_h3}), and every option keeps its Stata name in lower case.
#' \code{\link{sae}} offers a Stata-style dispatcher. On the same data, first-stage estimates equal
#' Stata's to every displayed digit. Simulated estimates agree in distribution: Stata and R use
#' different random-number generators, so they never match digit for digit.
#'
#' \strong{Differences from Stata.} Census and ydump files use the portable \code{.wbsae} format
#' (\code{\link{sae_file}}), shared with the Python package \code{wbsae}. The zero-skewness
#' transformations are solved exactly (Stata stops at |skewness| < 0.001). Simulated welfare that
#' cannot be back-transformed is excluded rather than counted as zero.
#'
#' @references
#' Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
#' bootstraps. \emph{Journal of Statistical Computation and Simulation}, 91(16), 3304--3357.
#'
#' Elbers, C., Lanjouw, J. O. and Lanjouw, P. (2003). Micro-level estimation of poverty and
#' inequality. \emph{Econometrica}, 71(1), 355--364.
#'
#' Marhuenda, Y., Molina, I., Morales, D. and Rao, J. N. K. (2017). Poverty mapping in small
#' areas under a twofold nested error regression model. \emph{Journal of the Royal Statistical
#' Society A}, 180(4), 1111--1136.
#'
#' Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty indicators.
#' \emph{Canadian Journal of Statistics}, 38(3), 369--385.
#'
#' Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
#' models with heteroskedasticity and sampling weights: a background study for the POVMAP project.
#' \emph{World Bank Policy Research Working Paper} 7028.
#'
#' @seealso Stata package: \url{https://github.com/pcorralrodas/SAE-Stata-Package}
"_PACKAGE"

.ssort <- function(x) sort(x, method = "radix")

#' Stata-style dispatcher for the sae commands
#'
#' @description
#' Calls the function that implements \code{sae <cmd> <subcmd>}, so that code can follow the
#' Stata syntax closely: \code{sae("sim", "h3", ...)} is \code{sae_sim_h3(...)}.
#'
#' @param cmd Command: \code{"data"}, \code{"model"}, \code{"sim"} (also \code{"simulate"},
#'   \code{"simulation"}) or \code{"proc"} (also \code{"process"}).
#' @param subcmd Subcommand, e.g. \code{"import"}, \code{"h3"}, \code{"reml2"}, \code{"indicator"}.
#' @param ... Arguments passed to the target function.
#'
#' @details
#' \tabular{ll}{
#' \code{sae("data", "import")} \tab \code{\link{sae_data_import}} \cr
#' \code{sae("data", "export")} \tab \code{\link{sae_data_export}} \cr
#' \code{sae("model", "lmm" | "h3" | "ell")} \tab \code{\link{sae_model_lmm}}, \code{\link{sae_model_h3}}, \code{\link{sae_model_ell}} \cr
#' \code{sae("model", "reml" | "reml2" | "auto")} \tab \code{\link{sae_model_reml}}, \code{\link{sae_model_reml2}}, \code{\link{sae_model_auto}} \cr
#' \code{sae("sim", "lmm" | "ell")} \tab \code{\link{sae_sim_lmm}}, \code{\link{sae_sim_ell}} \cr
#' \code{sae("sim", "h3" | "elleb")} \tab \code{\link{sae_sim_h3}}, \code{\link{sae_sim_elleb}} \cr
#' \code{sae("sim", "reml" | "reml2" | "auto")} \tab \code{\link{sae_sim_reml}}, \code{\link{sae_sim_reml2}}, \code{\link{sae_sim_auto}} \cr
#' \code{sae("proc", "indicator" | "ind" | "stats")} \tab \code{\link{sae_proc_indicators}}, \code{\link{sae_proc_stats}} \cr
#' }
#'
#' @return The value of the target function.
#' @seealso \code{\link{wbsae-package}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' m <- sae("model", "h3", svy, Y ~ x1 + x2, area = "HID")
#' coef_table(m)
#' @export
sae <- function(cmd, subcmd, ...) {
  cmd <- switch(cmd, simulation = , simulate = "sim", process = "proc", cmd)
  key <- paste(cmd, subcmd)
  f <- switch(key,
              "data import" = sae_data_import, "data export" = sae_data_export,
              "model lmm" = sae_model_lmm, "model h3" = sae_model_h3, "model ell" = sae_model_ell,
              "model reml" = sae_model_reml, "model reml2" = sae_model_reml2, "model auto" = sae_model_auto,
              "sim lmm" = sae_sim_lmm, "sim ell" = sae_sim_ell, "sim h3" = sae_sim_h3, "sim elleb" = sae_sim_elleb,
              "sim reml" = sae_sim_reml, "sim reml2" = sae_sim_reml2, "sim auto" = sae_sim_auto,
              "proc indicator" = , "proc ind" = sae_proc_indicators, "proc stats" = sae_proc_stats,
              stop(sprintf("unrecognized subcommand: sae %s %s", cmd, subcmd)))
  f(...)
}

#' Simulate a population with a two-fold nested error structure
#'
#' @description
#' Generates the synthetic census used in the examples of the Stata package (\code{Sae example do
#' file.do} and the validation do-files), following the design of Molina and Rao (2010) with an
#' additional cluster effect.
#'
#' @param n_obs Number of households.
#' @param area_size Households per domain (\code{dom}).
#' @param psu_size Households per cluster; clusters are the small areas \code{HID}.
#' @param sigma_eta Standard deviation of the domain effect \eqn{u_1}.
#' @param sigma_psu Standard deviation of the cluster effect \eqn{u_2}.
#' @param sigma_eps Standard deviation of the household error \eqn{e}.
#' @param beta Coefficients \eqn{(\beta_0, \beta_1, \beta_2)}.
#' @param seed Random seed. The session's random-number state is restored on exit.
#'
#' @details
#' Log welfare is \eqn{Y = \beta_0 + \beta_1 x_1 + \beta_2 x_2 + u_1 + u_2 + e}, with \eqn{x_1}
#' a binary variable whose probability increases with the domain and cluster index and \eqn{x_2 \sim}
#' Bernoulli(0.2). The hierarchical area identifier is \code{HID = 100 * (100 + dom) + tdom},
#' where \code{tdom} numbers the clusters within a domain, so \code{aggids = 2} aggregates
#' clusters to domains. The poverty line \code{pvar} is the 25th percentile of \code{E_Y}.
#'
#' @return A data frame with one row per household and columns \code{dom}, \code{tdom},
#'   \code{x1}, \code{x2}, \code{Y} (log welfare), \code{weights} (uniform random numbers),
#'   \code{E_Y} (welfare), \code{HID}, \code{hhid}, \code{hhsize} (= 1), \code{uno} (= 1) and
#'   \code{pvar}.
#' @references Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty indicators.
#'   \emph{Canadian Journal of Statistics}, 38(3), 369--385.
#' @seealso \code{\link{make_survey}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' head(pop)
#' length(unique(pop$HID))   # 100 clusters (areas)
#' @export
make_population <- function(n_obs = 20000, area_size = 500, psu_size = 50, sigma_eta = 0.15, sigma_psu = 0.07,
                            sigma_eps = 0.25, beta = c(3, 0.03, -0.04), seed = 734137) {
  .set_seed(seed)
  i <- 0:(n_obs - 1)
  dom <- i %/% area_size + 1
  psu <- i %/% psu_size + 1
  u1 <- stats::rnorm(max(dom), 0, sigma_eta)[dom]
  u2 <- stats::rnorm(max(psu), 0, sigma_psu)[psu]
  e <- stats::rnorm(n_obs, 0, sigma_eps)
  tdom <- (psu - 1) %% (area_size %/% psu_size) + 1
  x1 <- as.numeric(stats::runif(n_obs) < (0.2 + 0.4 * dom / 40 + 0.4 * tdom / 10))
  x2 <- as.numeric(stats::runif(n_obs) < 0.2)
  Y <- beta[1] + beta[2] * x1 + beta[3] * x2 + u1 + u2 + e
  df <- data.frame(dom = dom, tdom = tdom, x1 = x1, x2 = x2, Y = Y, weights = stats::runif(n_obs))
  df$E_Y <- exp(df$Y)
  df$HID <- 100 * (100 + df$dom) + df$tdom
  df$hhid <- seq_len(n_obs)
  df$hhsize <- 1; df$uno <- 1
  df$pvar <- as.numeric(stats::quantile(df$E_Y, 0.25, type = 7))
  df
}

#' Draw a stratified simple random sample from a population
#'
#' @description
#' Samples a fixed fraction of the households of every group without replacement, as
#' \code{sample 20, by(HID)} does in the Stata examples.
#'
#' @param pop Population data frame, e.g. from \code{\link{make_population}}.
#' @param frac Sampling fraction within each group.
#' @param by Name of the grouping variable.
#' @param seed Random seed. The session's random-number state is restored on exit.
#' @details At least three households are drawn in every group (the minimum cluster size
#'   used by the first stage).
#' @return The sampled rows of \code{pop}, in their original order.
#' @seealso \code{\link{make_population}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop, frac = 0.2)
#' table(table(svy$HID))     # 10 households in each of the 100 areas
#' @export
make_survey <- function(pop, frac = 0.2, by = "HID", seed = 1) {
  .set_seed(seed)
  idx <- unlist(lapply(split(seq_len(nrow(pop)), pop[[by]]), function(r) {
    k <- max(round(frac * length(r)), 3)
    sort(r[sample.int(length(r), k)])
  }), use.names = FALSE)
  out <- pop[sort(idx), , drop = FALSE]
  rownames(out) <- NULL
  out
}
