# sae data import / sae data export equivalents.

.read_any <- function(datain) {
  if (is.data.frame(datain)) return(datain)
  ext <- tolower(tools::file_ext(datain))
  if (ext == "dta") {
    if (!requireNamespace("haven", quietly = TRUE)) stop("Reading .dta files requires the haven package")
    return(as.data.frame(haven::read_dta(datain)))
  }
  if (ext %in% c("csv", "txt")) return(utils::read.csv(datain))
  if (ext == "rds") return(readRDS(datain))
  stop("Unsupported input format: ", datain)
}

.write_any <- function(df, path, saveold = FALSE) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "") { path <- paste0(path, ".dta"); ext <- "dta" }
  if (ext == "dta") {
    if (!requireNamespace("haven", quietly = TRUE)) stop("Writing .dta files requires the haven package")
    haven::write_dta(df, path, version = if (saveold) 13 else 14)
  } else if (ext == "csv") utils::write.csv(df, path, row.names = FALSE)
  else if (ext == "rds") saveRDS(df, path)
  else stop("Unsupported output format: ", path)
  invisible(path)
}

#' Import target (census) data (sae data import)
#'
#' @description
#' Writes the variables of the census, or any other target data set, that the simulations will
#' need to a column file in the portable \code{.wbsae} format. It is the equivalent of
#' \code{sae data import}.
#'
#' @param datain A data frame, or the path of a \code{.dta} (requires \pkg{haven}), \code{.csv}
#'   or \code{.rds} file.
#' @param varlist Variables to store: the covariates of the model, the expansion factor, the
#'   poverty-line variable, alpha-model variables and any variables to be passed with
#'   \code{addvars}. A character vector or a space-separated string.
#' @param area Numeric area identifier. It must be hierarchical if estimates are wanted at
#'   several levels (see \code{aggids} in \code{\link{sae_sim_h3}}).
#' @param uniqid Numeric household identifier; \code{area} and \code{uniqid} must identify rows
#'   uniquely.
#' @param dataout Path of the file to write.
#' @param verbose If \code{TRUE}, warn about missing values in the stored variables.
#'
#' @details
#' Rows are sorted by \code{area} and \code{uniqid}, and columns (\code{varlist}, \code{area} and
#' \code{uniqid}) are stored in alphabetical order, as in Stata. Missing values are kept: the
#' simulation commands drop census households with a missing value in any model variable. The
#' file can be read by the Python package \code{wbsae}. Stata's Mata files cannot be read, so
#' re-import the census from the original data.
#'
#' @return The path \code{dataout}, invisibly.
#' @seealso \code{\link{sae_file}}, \code{\link{read_census}}, \code{\link{sae_sim_h3}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID", uniqid = "hhid",
#'                 dataout = cen)
#' sae_file(cen)
#' @export
sae_data_import <- function(datain, varlist, area, uniqid, dataout, verbose = TRUE) {
  df <- .read_any(datain)
  sortvar <- c(area, uniqid)
  cols <- sort(unique(c(.as_list(varlist), sortvar)), method = "radix")
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop("Variable(s) ", paste(miss, collapse = " "), " not in the datain, please check.")
  for (v in sortvar) if (!is.numeric(df[[v]]))
    stop(sprintf("Your variable (%s) in the target data set is not numeric, please provide numeric IDs.", v))
  if (anyDuplicated(df[sortvar])) stop(sprintf("Identifiers (%s %s) not unique, please provide unique identifier", area, uniqid))
  df <- df[order(df[[area]], df[[uniqid]]), , drop = FALSE]
  wr <- sae_writer(dataout, nrow(df), cols, kind = "census", meta = list(area = area, uniqid = uniqid))
  for (cc in cols) {
    v <- suppressWarnings(as.numeric(df[[cc]]))
    if (verbose && any(is.na(v))) warning(sprintf("Caution, %d observations are missing for %s", sum(is.na(v)), cc))
    wr$write(v)
  }
  wr$close()
  invisible(dataout)
}

#' Export a ydump or census file (sae data export)
#'
#' @description
#' Reads a \code{.wbsae} file, typically the simulated welfare vectors saved with the
#' \code{ydump} option of the simulation functions, into one or more data frames and optionally
#' saves them.
#'
#' @param matasource Path of the \code{.wbsae} file.
#' @param numfiles Split the columns into this many data frames; the last one takes the
#'   remainder.
#' @param prefix If given, columns \code{_YHAT1}, \code{_YHAT2}, ... are renamed
#'   \code{prefix1}, \code{prefix2}, ...
#' @param datasave Optional output path (\code{.dta}, \code{.csv} or \code{.rds}; no extension
#'   means \code{.dta}). With \code{numfiles > 1}, \code{_1}, \code{_2}, ... are added to the
#'   file name.
#' @param saveold Write \code{.dta} files in Stata 13 format.
#'
#' @details A ydump has the columns \code{_ByID}, \code{_ID} (area), \code{_WEIGHT}
#'   (expansion factor), \code{_YHAT1} ... \code{_YHATR} (simulated welfare, back-transformed)
#'   and any \code{addvars}.
#' @return A data frame, or a list of \code{numfiles} data frames.
#' @seealso \code{\link{sae_proc_indicators}}, \code{\link{read_census}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' svy <- make_survey(pop)
#' cen <- tempfile(fileext = ".wbsae"); yd <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' sae_sim_ell(svy, Y ~ x1 + x2, area = "HID", matin = cen, pwcensus = "hhsize",
#'             uniqid = "hhid", rep = 5, lny = TRUE, ydump = yd)
#' d <- sae_data_export(yd)
#' dim(d)
#' @export
sae_data_export <- function(matasource, numfiles = 1, prefix = NULL, datasave = NULL, saveold = FALSE) {
  f <- sae_file(matasource)
  nms <- f$columns
  cc <- length(nms)
  if (numfiles > cc) stop("You have requested more files than variables in the ydump data")
  if (is.null(datasave)) message("Your output will not be saved, please use the datasave() option")
  frame <- function(sel) {
    d <- as.data.frame(stats::setNames(lapply(sel, function(n) sae_col(f, n)), sel), check.names = FALSE)
    if (!is.null(prefix)) {
      ys <- startsWith(sel, "_YHAT")
      names(d)[ys] <- paste0(prefix, substring(sel[ys], 6))
    }
    d
  }
  if (numfiles == 1) {
    d <- frame(nms)
    if (!is.null(datasave)) .write_any(d, datasave, saveold)
    return(d)
  }
  per <- cc %/% numfiles
  bounds <- cumsum(rep(per, numfiles)); bounds[numfiles] <- bounds[numfiles] + cc %% numfiles
  out <- list(); start <- 0
  for (k in seq_len(numfiles)) {
    d <- frame(nms[(start + 1):bounds[k]])
    if (!is.null(datasave)) {
      ext <- tools::file_ext(datasave)
      root <- if (nzchar(ext)) sub(paste0("\\.", ext, "$"), "", datasave) else datasave
      .write_any(d, paste0(root, "_", k, ".", if (nzchar(ext)) ext else "dta"), saveold)
    }
    out[[k]] <- d
    start <- bounds[k]
  }
  out
}

#' Read a whole .wbsae file into a data frame
#'
#' @param path Path of a census or ydump file in \code{.wbsae} format.
#' @return A data frame with one column per stored variable.
#' @seealso \code{\link{sae_file}}, \code{\link{sae_col}}, \code{\link{sae_data_export}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' head(read_census(cen))
#' @export
read_census <- function(path) {
  f <- sae_file(path)
  as.data.frame(stats::setNames(lapply(f$columns, function(n) sae_col(f, n)), f$columns), check.names = FALSE)
}
