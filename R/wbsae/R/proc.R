# Processing of simulated welfare vectors stored in a ydump file
# (sae proc indicator -> Mata _s2sc_inds; sae proc stats -> Mata _s2sc_stats).

.sim_cols <- function(f) f$columns[startsWith(f$columns, "_YHAT")]

#' Indicators from saved simulations (sae proc indicator)
#'
#' @description
#' Computes indicators, averaged over simulations, from a ydump file written by the \code{ydump}
#' option of \code{\link{sae_sim_lmm}} or \code{\link{sae_sim_h3}}. Indicators can thus be obtained
#' for other poverty lines, indicators or aggregation levels without re-simulating.
#'
#' @param matasource Path of the ydump (\code{.wbsae}) file.
#' @param aggids Aggregation levels (digits truncated from the area identifier).
#' @param indicators Indicators: \code{"fgt0"}, \code{"fgt1"}, \code{"fgt2"}, \code{"ge0"},
#'   \code{"ge1"}, \code{"ge2"}, \code{"gini"}.
#' @param plines Numeric poverty lines.
#' @param plinevar Poverty-line variable stored in the ydump (pass it with \code{addvars} when
#'   simulating).
#' @param area Area variable in the ydump (default \code{_ID}).
#' @param weight Weight variable in the ydump (default \code{_WEIGHT}).
#' @return A data frame with \code{nSim}, \code{Unit}, \code{nHHLDs}, \code{nIndividuals},
#'   \code{Mean}, \code{avg_*}, \code{StdErr} and \code{se_*} (standard deviations over
#'   simulations).
#' @seealso \code{\link{sae_proc_stats}}, \code{\link{sae_data_export}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop)
#' cen <- tempfile(fileext = ".wbsae"); yd <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", matin = cen, pwcensus = "hhsize",
#'             uniqid = "hhid", rep = 10, lny = TRUE, ydump = yd)
#' sae_proc_indicators(yd, aggids = 2, indicators = c("fgt0", "fgt1", "gini"),
#'                     plines = c(15, 20))
#' @export
sae_proc_indicators <- function(matasource, aggids, indicators = NULL, plines = NULL, plinevar = NULL,
                                area = NULL, weight = NULL) {
  pl_list <- sort(as.numeric(.as_list(plines)))
  if (!is.null(plinevar) && length(pl_list)) stop("You must specify only one option: plinevar or plines")
  if (length(.as_list(area)) > 1) stop("You must specify only one variable for the area() option")
  if (length(.as_list(weight)) > 1) stop("You must specify only one variable for the weight() option")
  plines_used <- if (!is.null(plinevar)) list(plinevar) else as.list(pl_list)
  pi <- parse_indicators(indicators)
  if (length(pi$fgt) && !length(plines_used)) stop("FGT indicators require plines() or plinevar()")
  f <- sae_file(matasource)
  area <- if (is.null(area)) "_ID" else area
  weight <- if (is.null(weight)) "_WEIGHT" else weight
  a <- sae_col(f, area); o <- order(a); a <- a[o]
  w <- sae_col(f, weight)[o]
  plan <- .agg_plan(a, aggids)
  nm <- indicator_names(pi$fgt, plines_used, pi$ge, pi$gini)
  plv <- if (!is.null(plinevar)) stats::setNames(list(sae_col(f, plinevar)[o]), plinevar) else NULL
  acc <- .accumulator(plan, nm)
  for (s in .sim_cols(f)) {
    b <- .compute_block(sae_col(f, s)[o], w, plan, pi$fgt, plines_used, plv, pi$ge, pi$gini)
    acc$add(b$nind, b$vals)
  }
  out <- acc$frame(TRUE); out$.level <- NULL
  out
}

#' Profiles of the poor from saved simulations (sae proc stats)
#'
#' @description
#' From a ydump file, computes for the poor and the non-poor the distribution of categorical
#' variables and the mean of continuous variables, by unit and poverty line, averaged over
#' simulations.
#'
#' @inheritParams sae_proc_indicators
#' @param catvar Categorical variables stored in the ydump (\code{addvars}).
#' @param contvar Continuous variables stored in the ydump.
#' @details For a categorical variable \code{v} with sorted levels \eqn{1,\dots,K}, the column
#'   \code{avg_poor_1_v_k_r} is the share of category \eqn{k} among the poor and
#'   \code{avg_poor_0_v_k_r} among the non-poor. For a continuous variable, \code{avg_poor_1_v}
#'   and \code{avg_poor_0_v} are the means among the poor and the non-poor. A household is poor
#'   when \eqn{y \le z}.
#' @return A data frame with \code{nSim}, \code{Unit}, \code{Povline} (the line, or the index of
#'   the line variable), the \code{avg_poor_*} columns and their standard deviations over
#'   simulations (\code{se_poor_*}), one row per unit and line.
#' @seealso \code{\link{sae_proc_indicators}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop)
#' cen <- tempfile(fileext = ".wbsae"); yd <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", matin = cen, pwcensus = "hhsize",
#'             uniqid = "hhid", rep = 10, lny = TRUE, ydump = yd, addvars = c("x1", "x2"))
#' s <- sae_proc_stats(yd, aggids = 4, plines = 18, catvar = "x1", contvar = "x2")
#' s
#' @export
sae_proc_stats <- function(matasource, aggids, plines = NULL, plinevar = NULL, catvar = NULL, contvar = NULL,
                           area = NULL, weight = NULL) {
  plv_names <- .as_list(plinevar)
  pl_list <- sort(as.numeric(.as_list(plines)))
  if (length(plv_names) && length(pl_list)) stop("You must specify only one option: plinevar or plines")
  lines <- if (length(plv_names)) as.list(plv_names) else as.list(pl_list)
  if (!length(lines)) stop("plines() or plinevar() is required")
  catvar <- .as_list(catvar); contvar <- .as_list(contvar)
  f <- sae_file(matasource)
  area <- if (is.null(area)) "_ID" else area
  weight <- if (is.null(weight)) "_WEIGHT" else weight
  a <- sae_col(f, area); o <- order(a); a <- a[o]
  w0 <- sae_col(f, weight)[o]
  plan <- .agg_plan(a, aggids)
  cats <- lapply(stats::setNames(catvar, catvar), function(v) sae_col(f, v)[o])
  levs <- lapply(cats, function(v) sort(unique(v[is.finite(v)])))
  conts <- lapply(stats::setNames(contvar, contvar), function(v) sae_col(f, v)[o])
  linev <- lapply(stats::setNames(plv_names, plv_names), function(v) sae_col(f, v)[o])
  nm <- character(0)
  for (v in catvar) for (k in seq_along(levs[[v]])) for (cc in 0:1) nm <- c(nm, sprintf("avg_poor_%d_%s_%d_r", cc, v, k))
  for (v in contvar) for (cc in 0:1) nm <- c(nm, sprintf("avg_poor_%d_%s", cc, v))
  sims <- .sim_cols(f)
  nr <- plan$nrows
  store <- array(0, c(length(sims), length(lines) * nr, length(nm)))
  gsums <- function(x) unlist(lapply(plan$codes, function(cd) .gs(x, cd)))
  for (si in seq_along(sims)) {
    y <- sae_col(f, sims[si])[o]
    w <- w0; bad <- !is.finite(y); w[bad] <- 0
    for (li in seq_along(lines)) {
      l <- lines[[li]]
      zz <- if (is.character(l)) linev[[l]] else l
      poor <- (y <= zz) & !bad
      cols <- list()
      for (v in catvar) for (lev in levs[[v]]) {
        isc <- cats[[v]] == lev
        for (cc in 0:1) {
          grp <- if (cc == 1) poor else !poor
          cols[[length(cols) + 1]] <- gsums(w * grp * isc) / gsums(w * grp)
        }
      }
      for (v in contvar) for (cc in 0:1) {
        grp <- if (cc == 1) poor else !poor
        cols[[length(cols) + 1]] <- gsums(w * grp * conts[[v]]) / gsums(w * grp)
      }
      store[si, ((li - 1) * nr + 1):(li * nr), ] <- do.call(cbind, cols)
    }
  }
  mn <- apply(store, c(2, 3), mean)
  se <- if (length(sims) > 1) apply(store, c(2, 3), stats::sd) else mn * NA
  mn <- matrix(mn, ncol = length(nm)); se <- matrix(se, ncol = length(nm))
  pov <- unlist(lapply(seq_along(lines), function(li) rep(if (is.character(lines[[li]])) li else lines[[li]], nr)))
  out <- data.frame(nSim = length(sims), Unit = rep(plan$unit, length(lines)), Povline = pov)
  for (j in seq_along(nm)) out[[nm[j]]] <- mn[, j]
  for (j in seq_along(nm)) out[[paste0("se_", substring(nm[j], 5))]] <- se[, j]
  lvl <- rep(plan$level, length(lines))
  out <- out[order(out$Povline, out$Unit, lvl), ]
  rownames(out) <- NULL
  if (length(plv_names)) attr(out, "Povline_labels") <- stats::setNames(plv_names, seq_along(plv_names))
  out
}
