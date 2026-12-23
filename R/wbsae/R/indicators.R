# Poverty and inequality indicators by hierarchical aggregation level
# (replaces the Mata running-sum code and the PovcPlugin DLL).
#
#   fgt0/1/2 : sum w 1[y<=z] (1-y/z)^a / sum w
#   ge0      : ln(mean) - sum w ln y / sum w          ge1 : sum w y ln y / sum w y - ln(mean)
#   ge2      : 0.5 (sum w y^2 / sum w / mean^2 - 1)  gini: fastgini formula within unit
# Unit id at level a is trunc(area / 10^a); a level with a single unit is labelled Unit 0.

.FGT <- c("fgt0", "fgt1", "fgt2")
.GE <- c("ge0", "ge1", "ge2")

#' Parse the indicators option
#'
#' @param indicators Character vector or space-separated string of indicators: \code{"fgt0"},
#'   \code{"fgt1"}, \code{"fgt2"}, \code{"ge0"}, \code{"ge1"}, \code{"ge2"}, \code{"gini"}
#'   (\code{"mean"} is accepted and ignored, since the mean is always computed). \code{NULL} means
#'   \code{"fgt0"}.
#' @return A list with \code{fgt} and \code{ge} (character vectors, in the order given) and
#'   \code{gini} (logical).
#' @seealso \code{\link{indicator_names}}
#' @examples
#' parse_indicators("fgt0 fgt1 gini")
#' @export
parse_indicators <- function(indicators) {
  inds <- if (is.null(indicators) || length(indicators) == 0) "fgt0" else tolower(.as_list(indicators))
  inds <- inds[inds != "mean"]   # Mean is always produced (Stata ignores "mean")
  bad <- setdiff(inds, c(.FGT, .GE, "gini"))
  if (length(bad)) stop("Unknown indicator(s): ", paste(bad, collapse = ", "))
  list(fgt = inds[inds %in% .FGT], ge = inds[inds %in% .GE], gini = "gini" %in% inds)
}

.gs <- function(x, codes) as.vector(rowsum(x, codes, reorder = TRUE))

.agg_plan <- function(area, aggids) {
  aggids <- sort(as.numeric(aggids))
  if (!length(aggids)) stop("aggids() must contain at least one value")
  n <- length(area)
  codes <- units <- nhh <- list()
  G <- integer(0)
  for (i in seq_along(aggids)) {
    tid <- .trunc_id(area, aggids[i])
    u <- sort(unique(tid))
    cd <- match(tid, u)
    if (length(u) < 2) { u <- 0; cd <- rep(1L, n) }
    codes[[i]] <- cd
    units[[i]] <- u
    nhh[[i]] <- tabulate(cd, length(u))
    G[i] <- length(u)
  }
  list(aggids = aggids, codes = codes, units = units, G = G, n = n,
       level = rep(seq_along(aggids), G), unit = unlist(units), nHHLDs = as.numeric(unlist(nhh)),
       nrows = sum(G))
}

#' Output column names for a set of indicators
#'
#' @param fgt,ge Character vectors of FGT and GE indicators.
#' @param plines Numeric poverty lines or names of poverty-line variables.
#' @param gini Logical.
#' @return Character vector: \code{"Mean"}, then \code{avg_<fgt><line>} for each line and FGT
#'   indicator, \code{avg_<ge>} and \code{avg_gini}.
#' @seealso \code{\link{pline_name}}, \code{\link{parse_indicators}}
#' @examples
#' indicator_names(c("fgt0", "fgt1"), list(16.57, "pvar"), "ge0", TRUE)
#' @export
indicator_names <- function(fgt, plines, ge, gini) {
  nm <- "Mean"
  for (pl in plines) for (ind in fgt) nm <- c(nm, paste0("avg_", ind, pline_name(pl)))
  for (ind in ge) nm <- c(nm, paste0("avg_", ind))
  if (gini) nm <- c(nm, "avg_gini")
  nm
}

.gini_by <- function(codes, y, w, G) {
  o <- order(codes, y)
  cc <- codes[o]; ys <- y[o]; ws <- w[o]
  xw <- ys * ws
  cs <- cumsum(xw)
  starts <- match(seq_len(G), cc)
  offset <- c(0, cs)[starts]
  rxw <- cs - offset[cc] - xw / 2
  num <- .gs(rxw * ws, cc); den <- .gs(xw, cc); sw <- .gs(ws, cc)
  1 - 2 * ((num / den) / sw)
}

# indicators of one welfare vector for all units of all levels: list(nind, vals)
.compute_block <- function(y, w, plan, fgt, plines, plv = NULL, ge = character(0), gini = FALSE) {
  bad <- !is.finite(y)
  if (any(bad)) { y[bad] <- 0; w[bad] <- 0 }
  wy <- w * y
  L <- length(plan$codes)
  sw <- lapply(plan$codes, function(cd) .gs(w, cd))
  swy <- lapply(plan$codes, function(cd) .gs(wy, cd))
  cols <- list(unlist(Map(`/`, swy, sw)))
  for (pl in plines) {
    z <- if (is.character(pl)) plv[[pl]] else pl
    poor <- (y <= z) & !bad
    rgap <- 1 - y / z
    for (ind in fgt) {
      a <- as.integer(substr(ind, 4, 4))
      contrib <- w * poor * (if (a > 0) rgap^a else 1)
      cols[[length(cols) + 1]] <- unlist(lapply(seq_len(L), function(i) .gs(contrib, plan$codes[[i]]) / sw[[i]]))
    }
  }
  if (length(ge)) {
    lny <- ifelse(bad, 0, log(ifelse(bad, 1, y)))
    for (ind in ge) {
      cols[[length(cols) + 1]] <- unlist(lapply(seq_len(L), function(i) {
        cd <- plan$codes[[i]]
        mean <- swy[[i]] / sw[[i]]
        if (ind == "ge0") -(.gs(w * lny, cd) / sw[[i]]) + log(mean)
        else if (ind == "ge1") .gs(wy * lny, cd) / swy[[i]] - log(mean)
        else 0.5 * ((mean^-2) * (.gs(wy * y, cd) / sw[[i]]) - 1)
      }))
    }
  }
  if (gini) cols[[length(cols) + 1]] <- unlist(lapply(seq_len(L), function(i) .gini_by(plan$codes[[i]], y, w, plan$G[i])))
  list(nind = unlist(sw), vals = do.call(cbind, cols))
}

# running mean / variance (Welford) across simulations
.accumulator <- function(plan, names) {
  e <- new.env()
  e$plan <- plan; e$names <- names; e$n <- 0; e$nind <- NULL
  e$mean <- matrix(0, plan$nrows, length(names)); e$m2 <- e$mean
  e$add <- function(nind, vals) {
    e$n <- e$n + 1
    if (is.null(e$nind)) e$nind <- nind
    d <- vals - e$mean
    e$mean <- e$mean + d / e$n
    e$m2 <- e$m2 + d * (vals - e$mean)
  }
  e$frame <- function(se = TRUE) {
    p <- e$plan
    out <- data.frame(nSim = e$n, Unit = p$unit, nHHLDs = p$nHHLDs, nIndividuals = e$nind)
    for (j in seq_along(e$names)) out[[e$names[j]]] <- e$mean[, j]
    if (se) {
      sd <- if (e$n > 1) sqrt(e$m2 / (e$n - 1)) else e$m2 * NA
      for (j in seq_along(e$names)) {
        nm <- e$names[j]
        out[[if (nm == "Mean") "StdErr" else paste0("se_", substring(nm, 5))]] <- sd[, j]
      }
    }
    out$.level <- p$level
    out <- out[order(out$Unit, out$.level), ]
    rownames(out) <- NULL
    out
  }
  e
}

#' Indicators of one welfare vector by aggregation level
#'
#' @description Computes the mean and the requested indicators of a single welfare vector,
#'   for example direct survey estimates, at every aggregation level.
#' @param y Welfare.
#' @param w Weights.
#' @param area Hierarchical numeric area identifier.
#' @param aggids Aggregation levels (digits truncated from \code{area}).
#' @param indicators Indicators (see \code{\link{parse_indicators}}).
#' @param plines Numeric poverty lines.
#' @param plv Named list of poverty-line vectors, one element per line variable named in
#'   \code{plines}.
#' @return A data frame with \code{Unit}, \code{nHHLDs}, \code{nIndividuals} (sum of weights),
#'   \code{Mean} and the \code{avg_*} indicators.
#' @seealso \code{\link{fgt}}
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' head(direct_indicators(svy$E_Y, svy$hhsize, svy$HID, aggids = 2,
#'                        indicators = c("fgt0", "gini"), plines = 16.5))
#' @export
direct_indicators <- function(y, w, area, aggids, indicators = "fgt0", plines = numeric(0), plv = NULL) {
  pi <- parse_indicators(indicators)
  plan <- .agg_plan(as.numeric(.num_id(area, "area")), aggids)
  nm <- indicator_names(pi$fgt, plines, pi$ge, pi$gini)
  b <- .compute_block(as.numeric(y), as.numeric(w), plan, pi$fgt, plines, plv, pi$ge, pi$gini)
  out <- data.frame(Unit = plan$unit, nHHLDs = plan$nHHLDs, nIndividuals = b$nind)
  for (j in seq_along(nm)) out[[nm[j]]] <- b$vals[, j]
  out
}

#' Poverty and inequality indicators of a welfare vector
#'
#' @description Scalar versions of the indicators (Mata \code{_fFGT}, \code{_fGE},
#'   \code{_fGini}).
#' @param y Welfare.
#' @param z Poverty line.
#' @param w Optional weights.
#' @param alpha FGT parameter (0 headcount, 1 gap, 2 severity) or GE parameter (0 mean log
#'   deviation, 1 Theil, 2 half the squared coefficient of variation).
#' @return A number. \code{fgt}: \eqn{\sum w 1(y < z)((z - y)/z)^\alpha / \sum w}. Note that the
#'   simulation functions count \eqn{y \le z} as poor, like Stata. \code{ge}: generalized entropy
#'   index. \code{gini}: Gini coefficient.
#' @seealso \code{\link{direct_indicators}}
#' @examples
#' y <- exp(rnorm(1000, 3, 0.5))
#' c(fgt0 = fgt(y, 15), fgt1 = fgt(y, 15, alpha = 1), theil = ge(y, alpha = 1), gini = gini(y))
#' @export
fgt <- function(y, z, w = NULL, alpha = 0) {
  if (is.null(w)) w <- rep(1, length(y))
  sum(w * (y < z) * ((z - y) / z)^alpha) / sum(w)
}

#' @rdname fgt
#' @export
ge <- function(y, w = NULL, alpha = 0) {
  if (is.null(w)) w <- rep(1, length(y))
  m <- sum(w * y) / sum(w); r <- y / m
  if (alpha == 0) return(-sum(w * log(r)) / sum(w))
  if (alpha == 1) return(sum(w * log(r) * r) / sum(w))
  (1 / (alpha * (alpha - 1))) * sum(w * (r^alpha - 1)) / sum(w)
}

#' @rdname fgt
#' @export
gini <- function(y, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y))
  .gini_by(rep(1L, length(y)), y, w, 1)
}

#' Percentiles as computed by Stata
#'
#' @description Reproduces the percentiles of \code{summarize, detail} and \code{_pctile},
#'   with optional analytic weights, so that poverty lines defined as percentiles match Stata's.
#' @param x Values.
#' @param p Percentile, between 0 and 100.
#' @param w Optional weights.
#' @details With \eqn{W_i} the cumulative weight of the sorted data and \eqn{P = W_n p / 100},
#'   the percentile is \eqn{x_1} if \eqn{W_1 > P}; \eqn{(x_i + x_{i+1})/2} if \eqn{W_i = P}; and
#'   \eqn{x_{i+1}} if \eqn{W_i < P < W_{i+1}}.
#' @return A number.
#' @examples
#' svy <- make_survey(make_population(n_obs = 5000))
#' stata_pctile(svy$E_Y, 25)                 # sum E_Y, d -> r(p25)
#' stata_pctile(svy$E_Y, 25, svy$weights)    # sum E_Y [aw=weights], d
#' @export
stata_pctile <- function(x, p, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  ok <- is.finite(x) & is.finite(w)
  x <- x[ok]; w <- w[ok]
  o <- order(x); x <- x[o]; w <- w[o]
  W <- cumsum(w); P <- W[length(W)] * p / 100
  i <- which(W >= P * (1 - 1e-12))[1]
  if (i >= length(x)) return(x[length(x)])
  if (abs(W[i] - P) <= 1e-12 * abs(P)) return((x[i] + x[i + 1]) / 2)
  x[i]
}
