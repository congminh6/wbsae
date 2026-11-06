# Target (census) data access shared by the simulation routines.

# Masked view of a census file: rows with a missing value in any varinmodel variable are
# dropped (Mata _fdatamark); other columns are returned for the same rows.
.census <- function(path, varinmodel, area, extra = character(0)) {
  f <- sae_file(path)
  varinmodel <- unique(varinmodel)
  .check_vars(f, unique(c(varinmodel, area, extra[nzchar(extra)])))
  if (f$nrow == 0) stop("Your target dataset has no observations, please check")
  mask <- rep(TRUE, f$nrow)
  for (v in varinmodel) mask <- mask & !is.na(sae_col(f, v))
  ar <- sae_col(f, area)[mask]
  ord <- if (is.unsorted(ar)) order(ar) else NULL
  if (!is.null(ord)) ar <- ar[ord]
  gc <- .group_codes(ar)
  e <- new.env()
  e$file <- f; e$mask <- mask; e$ord <- ord; e$area <- ar; e$codes <- gc$codes; e$area_ids <- gc$ids
  e$n <- length(ar); e$cache <- list()
  e$col <- function(name) {
    if (is.null(e$cache[[name]])) {
      v <- sae_col(e$file, name)[e$mask]
      if (!is.null(e$ord)) v <- v[e$ord]
      e$cache[[name]] <- v
    }
    e$cache[[name]]
  }
  e$mat <- function(names) {
    if (!length(names)) return(NULL)
    m <- do.call(cbind, lapply(names, e$col)); colnames(m) <- names; m
  }
  e
}

# ydump writer: _ByID, _ID, _WEIGHT, _YHAT1.._YHATk, addvars
.ydump_writer <- function(path, cen, weight, nsim, addvars = character(0), meta = list()) {
  addvars <- unique(addvars)
  cols <- c("_ByID", "_ID", "_WEIGHT", paste0("_YHAT", seq_len(nsim)), addvars)
  w <- sae_writer(path, cen$n, cols, kind = "ydump", meta = c(list(nsim = nsim), meta))
  w$write(rep(1, cen$n)); w$write(cen$area); w$write(cen$col(weight))
  e <- new.env()
  e$add <- function(y) w$write(y)
  e$close <- function() { for (v in addvars) w$write(cen$col(v)); w$close() }
  e
}

# (mean, var) of each census area's location effect: survey values if sampled, else (0, default_var)
.match_area_effects <- function(census_ids, survey_ids, mean, var, default_var) {
  pos <- match(census_ids, survey_ids)
  hit <- !is.na(pos)
  m <- numeric(length(census_ids)); v <- rep(default_var, length(census_ids))
  m[hit] <- mean[pos[hit]]; v[hit] <- var[pos[hit]]
  list(mean = m, var = v)
}
