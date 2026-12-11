# Stata-generated fixtures: every dataset and reference number used by the tests comes from
# Stata/fixtures/make_test_fixtures.do (synced here by tools/sync_fixtures.py), so the R and
# Python suites run on the same households. Set WBSAE_FIXTURES to use another copy.

fx_dir <- function() {
  d <- Sys.getenv("WBSAE_FIXTURES", "")
  if (nzchar(d)) d else testthat::test_path("fixtures", "stata")
}

.fx_cache <- new.env()
fx_read <- function(name) {
  if (!is.null(.fx_cache[[name]])) return(.fx_cache[[name]])
  p <- file.path(fx_dir(), paste0(name, ".dta"))
  if (!file.exists(p)) {
    stop(p, " not found. Generate the fixtures in Stata (Stata/fixtures/make_test_fixtures.do), ",
         "then run `python tools/sync_fixtures.py` from the repository root.", call. = FALSE)
  }
  d <- as.data.frame(haven::read_dta(p))
  d[] <- lapply(d, function(v) { attributes(v) <- NULL; v })   # drop Stata formats / labels
  .fx_cache[[name]] <- d
  d
}

# Tolerances, in one place (same values as Python/tests/stata_fx.py; see TESTING.md).
# testthat's expect_equal(tolerance = t) is a relative tolerance on the mean absolute difference.
# indicators: `sae data export` stores the ydump in float precision, so smooth indicators agree
# to ~1e-7; counts and FGT0 must agree exactly (indicators_exact).
TOL <- list(lmm = 1e-8, lmm_V = 1e-7, reml_beta = 1e-6, reml_var = 1e-5, reml_ll = 1e-9,
            skew = 1e-8, transform_param = 5e-3, indicators = 5e-7, indicators_exact = 1e-12)
EXACT_COLS <- c("nHHLDs", "nIndividuals", "avg_fgt0_", "se_fgt0_")

# e() of one Stata case
stata_e <- function(case) {
  e <- fx_read("expected_models")
  e <- e[e$caseid == case, ]
  if (!nrow(e)) stop("case ", case, " not in expected_models.dta")
  cs <- fx_read("cases")
  list(case = case, e = e, cmd = cs$cmd[cs$caseid == case], data = cs$data[cs$caseid == case])
}
st_scalars <- function(st) {
  s <- st$e[st$e$kind == "scalar", ]
  stats::setNames(as.list(s$value), s$name)
}
st_matrices <- function(st) unique(st$e$name[st$e$kind == "matrix"])
st_matrix <- function(st, name) {
  m <- st$e[st$e$kind == "matrix" & st$e$name == name, ]
  if (!nrow(m)) stop("e(", name, ") not stored for case ", st$case)
  out <- matrix(NA_real_, max(m$row), max(m$col))
  out[cbind(m$row, m$col)] <- m$value
  out
}
st_colnames <- function(st, name) {
  m <- st$e[st$e$kind == "matrix" & st$e$name == name & st$e$row == 1, ]
  m$colname[order(m$col)]
}
st_coef <- function(st, eq, term) {
  nm <- st_colnames(st, "b"); key <- paste0(eq, ":", term)
  if (!key %in% nm) stop(key, " not in e(b) of ", st$case, ": ", paste(nm, collapse = " "))
  st_matrix(st, "b")[1, match(key, nm)]
}
bare <- function(x) sub(".*:", "", x)

fx_transforms <- function() {
  t <- fx_read("expected_transforms")
  stats::setNames(as.list(t$value), t$name)
}

# Stata abbreviates long variable names (avg_fgt0~57419); find the full port name.
match_col <- function(s, cols) {
  if (s %in% cols) return(s)
  if (grepl("~", s, fixed = TRUE)) {
    p <- strsplit(s, "~", fixed = TRUE)[[1]]
    hit <- cols[startsWith(cols, p[1]) & endsWith(cols, p[2])]
    if (length(hit) == 1) return(hit)
  }
  hit <- cols[tolower(cols) == tolower(s)]
  if (length(hit)) hit[1] else NA_character_
}

# Compare every common column of two output tables aligned on Unit; returns the matched names.
expect_frames_equal <- function(stata, ours, tolerance, skip = c("nSim", "_level", "seed")) {
  testthat::expect_setequal(intersect(stata$Unit, ours$Unit), stata$Unit)
  o <- ours[match(stata$Unit, ours$Unit), ]
  matched <- character(0)
  for (cc in setdiff(names(stata), c("Unit", skip))) {
    oc <- match_col(cc, names(o))
    if (is.na(oc)) next
    testthat::expect_equal(o[[oc]], stata[[cc]], tolerance = tolerance, info = cc)
    matched <- c(matched, oc)
  }
  matched
}

expect_indicator_tables_equal <- function(stata, ours) {
  matched <- expect_frames_equal(stata, ours, tolerance = TOL$indicators)
  ex <- names(stata)[Reduce(`|`, lapply(EXACT_COLS, function(p) startsWith(names(stata), p)))]
  expect_frames_equal(stata[c("Unit", ex)], ours, tolerance = TOL$indicators_exact)
  matched
}

# Write a Stata-exported ydump (.dta) as a .wbsae ydump file.
write_wbsae_from_dta <- function(d, path) {
  nsim <- sum(startsWith(toupper(names(d)), "_YHAT"))
  w <- sae_writer(path, nrow(d), names(d), kind = "ydump", meta = list(nsim = nsim))
  for (cc in names(d)) w$write(d[[cc]])
  w$close()
  path
}

# ---- shared datasets used across the test files -------------------------------------------
# The fixtures are read with 'haven' (Suggests). Without it, or without the fixture files, the
# test files that need them are skipped (skip_if_no_fx() at their top) instead of failing.
HAVE_FX <- requireNamespace("haven", quietly = TRUE) &&
  file.exists(file.path(fx_dir(), "pop_main.dta"))
skip_if_no_fx <- function() {
  testthat::skip_if_not(HAVE_FX, "needs the 'haven' package and the Stata fixtures (TESTING.md)")
}

CENSUS_VARS <- c("x1", "x2", "z1", "uno", "hhsize", "pvar", "weights")
X2 <- c("x1", "x2")
if (HAVE_FX) {
  POP <- fx_read("pop_main")
  SVY <- fx_read("svy_main")
  PL <- POP$pvar[1]
  CEN <- tempfile(fileext = ".wbsae")
  sae_data_import(POP, CENSUS_VARS, "HID", "hhid", CEN, verbose = FALSE)
  SPOP <- fx_read("pop_small")
  SSVY <- fx_read("svy_small")
  SPL <- SPOP$pvar[1]
  SCEN <- tempfile(fileext = ".wbsae")
  sae_data_import(SPOP, CENSUS_VARS, "HID", "hhid", SCEN, verbose = FALSE)
  AUX <- fx_read("auxvec")
}
