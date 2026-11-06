# Portable column-store file used for census ("target") data and ydump files.
#
# Same layout as the Python port (files are interchangeable):
#   bytes 0-7    magic "WBSAE01\n"
#   bytes 8-15   uint64 little-endian length H of the JSON header
#   next H bytes UTF-8 JSON header {"format","version","kind","nrow","columns","meta"}
#   then         one block of nrow little-endian float64 per column (NA stored as NaN)

.WBSAE_MAGIC <- charToRaw("WBSAE01\n")

#' Open a .wbsae data file
#'
#' @description
#' Reads the header of a census or ydump file in the portable \code{.wbsae} format, which
#' replaces Stata's Mata files and is shared by the R and Python packages.
#'
#' @param path File path.
#' @details The file starts with the 8-byte magic string \code{"WBSAE01\\n"}, the length of a
#'   JSON header as a little-endian unsigned 64-bit integer, and the JSON header (format,
#'   version, kind, nrow, columns, meta). Then come the columns, each as \code{nrow}
#'   little-endian doubles, with missing values stored as NaN. Columns can therefore be read one
#'   at a time (\code{\link{sae_col}}).
#' @return An object of class \code{sae_file}: a list with \code{path}, \code{nrow},
#'   \code{columns}, \code{kind} (\code{"census"} or \code{"ydump"}), \code{meta} and
#'   \code{offset}.
#' @seealso \code{\link{sae_col}}, \code{\link{sae_writer}}, \code{\link{read_census}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "x2", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' f <- sae_file(cen)
#' f
#' summary(sae_col(f, "x1"))
#' @export
sae_file <- function(path) {
  if (!file.exists(path)) stop(sprintf("%s not found, please verify", path))
  con <- file(path, "rb")
  on.exit(close(con))
  magic <- readBin(con, "raw", 8)
  if (!identical(magic, .WBSAE_MAGIC)) stop(sprintf("%s is not a wbsae data file", path))
  lenraw <- readBin(con, "raw", 8)
  hlen <- sum(as.numeric(lenraw) * 256^(0:7))
  header <- jsonlite::fromJSON(rawToChar(readBin(con, "raw", hlen)), simplifyVector = TRUE)
  structure(list(path = path, nrow = as.numeric(header$nrow), columns = as.character(header$columns),
                 kind = if (is.null(header$kind)) "census" else header$kind,
                 meta = if (is.null(header$meta)) list() else header$meta,
                 offset = 16 + hlen), class = "sae_file")
}

#' @rdname sae_file
#' @param x A \code{sae_file} object.
#' @param ... Ignored.
#' @export
print.sae_file <- function(x, ...) {
  cat(sprintf("wbsae %s file: %s\n  %g rows, %d columns: %s\n", x$kind, x$path, x$nrow,
              length(x$columns), paste(utils::head(x$columns, 12), collapse = " ")))
  invisible(x)
}

#' Read one column of a .wbsae file
#'
#' @param f Object returned by \code{\link{sae_file}}.
#' @param name Column name.
#' @return Numeric vector of length \code{f$nrow} (NaN converted to \code{NA}).
#' @seealso \code{\link{sae_file}}
#' @examples
#' pop <- make_population(n_obs = 5000)
#' cen <- tempfile(fileext = ".wbsae")
#' sae_data_import(pop, c("x1", "hhsize"), area = "HID", uniqid = "hhid", dataout = cen)
#' mean(sae_col(sae_file(cen), "x1"))
#' @export
sae_col <- function(f, name) {
  j <- match(name, f$columns)
  if (is.na(j)) stop(sprintf("Variable %s not found in %s", name, f$path))
  con <- file(f$path, "rb")
  on.exit(close(con))
  seek(con, f$offset + (j - 1) * f$nrow * 8)
  v <- readBin(con, "double", n = f$nrow, size = 8, endian = "little")
  v[is.nan(v)] <- NA_real_
  v
}

.check_vars <- function(f, names) {
  miss <- setdiff(names, f$columns)
  if (length(miss)) stop("Variables missing from the target dataset: ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

.u64 <- function(x) {
  out <- raw(8)
  for (i in 1:8) {
    out[i] <- as.raw(x %% 256)
    x <- x %/% 256
  }
  out
}

#' Write a .wbsae file column by column
#'
#' @description
#' Low-level streaming writer used by \code{\link{sae_data_import}} and by the \code{ydump}
#' option of the simulation functions.
#'
#' @param path Output path.
#' @param nrow Number of rows.
#' @param columns Column names, in the order in which they will be written.
#' @param kind \code{"census"} or \code{"ydump"}.
#' @param meta Named list stored in the header.
#' @return An environment with functions \code{write(values)}, which writes the next column,
#'   and \code{close()}, which closes the file and checks that every declared column was
#'   written.
#' @seealso \code{\link{sae_file}}
#' @examples
#' p <- tempfile(fileext = ".wbsae")
#' w <- sae_writer(p, nrow = 3, columns = c("a", "b"))
#' w$write(1:3); w$write(c(0.5, NA, 2)); w$close()
#' read_census(p)
#' @export
sae_writer <- function(path, nrow, columns, kind = "census", meta = list()) {
  header <- list(format = "wbsae", version = 1L, kind = kind, nrow = nrow, columns = I(as.character(columns)),
                 meta = if (length(meta)) meta else structure(list(), names = character(0)))
  hb <- charToRaw(enc2utf8(as.character(jsonlite::toJSON(header, auto_unbox = TRUE, digits = NA))))
  con <- file(path, "wb")
  writeBin(.WBSAE_MAGIC, con)
  writeBin(.u64(length(hb)), con)
  writeBin(hb, con)
  e <- new.env()
  e$written <- 0L
  e$write <- function(values) {
    v <- as.double(values)
    if (length(v) != nrow) stop(sprintf("column has %d rows, expected %d", length(v), nrow))
    if (e$written >= length(columns)) stop("more columns written than declared in the header")
    v[is.na(v)] <- NaN
    writeBin(v, con, size = 8, endian = "little")
    e$written <- e$written + 1L
    invisible(NULL)
  }
  e$close <- function() {
    close(con)
    if (e$written != length(columns))
      stop(sprintf("%s: %d of %d columns written", path, e$written, length(columns)))
    invisible(path)
  }
  e
}
