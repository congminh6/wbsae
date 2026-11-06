# Build the reference manual of wbsae, as on CRAN:
#   * wbsae-manual.pdf : R CMD Rd2pdf (the PDF manual CRAN shows as "Reference manual")
#   * wbsae.html       : single-page HTML reference manual (CRAN's "refman" page)
# Usage (from the R folder):  Rscript tools/build_refman.R [package_dir] [out_dir]
# With R >= 4.4 the HTML page is built with tools::pkg2HTML(), the function CRAN uses.
# Older R versions use an equivalent builder based on tools::Rd2HTML().

args <- commandArgs(trailingOnly = TRUE)
pkg <- normalizePath(if (length(args) >= 1) args[1] else "wbsae")
out <- if (length(args) >= 2) args[2] else "docs"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out)
desc <- read.dcf(file.path(pkg, "DESCRIPTION"))[1, ]
name <- unname(desc["Package"])

# ---- PDF manual -------------------------------------------------------------------------
pdf <- file.path(out, paste0(name, "-manual.pdf"))
system2(file.path(R.home("bin"), "R"), c("CMD", "Rd2pdf", "--no-preview", "--force", "--batch",
        paste0("--output=", shQuote(pdf)), shQuote(pkg)), stdout = FALSE)
cat(if (file.exists(pdf)) "wrote" else "FAILED", pdf, "\n")

# ---- HTML reference manual --------------------------------------------------------------
html <- file.path(out, paste0(name, ".html"))
if (exists("pkg2HTML", envir = asNamespace("tools"))) {
  tools::pkg2HTML(dir = pkg, out = html)
  cat("wrote", html, "(tools::pkg2HTML)\n")
  quit(save = "no")
}

esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); gsub(">", "&gt;", x) }
rds <- sort(list.files(file.path(pkg, "man"), pattern = "\\.Rd$", full.names = TRUE))
db <- lapply(rds, tools::parse_Rd)
tag <- function(rd, t) { for (x in rd) if (identical(attr(x, "Rd_tag"), t)) return(x); NULL }
txt <- function(x) trimws(gsub("\\s+", " ", paste(unlist(x), collapse = "")))
topics <- data.frame(
  name = vapply(db, function(rd) txt(tag(rd, "\\name")), ""),
  title = vapply(db, function(rd) txt(tag(rd, "\\title")), ""),
  stringsAsFactors = FALSE)
aliases <- unlist(lapply(db, function(rd) vapply(Filter(function(x) identical(attr(x, "Rd_tag"), "\\alias"), rd), txt, "")))
pkgdoc <- grepl("-package$", topics$name)
ord <- c(which(pkgdoc), setdiff(order(tolower(topics$name)), which(pkgdoc)))

body <- vapply(ord, function(i) {
  h <- paste(utils::capture.output(tools::Rd2HTML(db[[i]], out = "", package = name, standalone = FALSE,
                                                  texmath = "katex")), collapse = "\n")
  for (a in unique(aliases)) {
    h <- gsub(paste0("<code>", esc(a), "</code>"),
              paste0("<code><a href='#topic+", a, "'>", esc(a), "</a></code>"), h, fixed = TRUE)
  }
  paste0("<hr>\n", h)
}, "")

fields <- c("Type", "Title", "Version", "Description", "License", "Encoding", "Language", "Depends", "Imports",
            "Suggests", "Authors@R", "Maintainer", "URL", "BugReports")
if (is.na(desc["Maintainer"])) {
  au <- eval(parse(text = desc["Authors@R"]))
  desc["Maintainer"] <- format(au[vapply(au, function(p) "cre" %in% p$role, TRUE)], include = c("given", "family", "email"))
  desc["Author"] <- paste(format(au, include = c("given", "family", "role")), collapse = ", ")
}
fields <- c(setdiff(fields, "Authors@R"), "Author")
rows <- vapply(intersect(c("Type", "Title", "Version", "Description", "License", "Encoding", "Language", "Depends",
                           "Imports", "Suggests", "Author", "Maintainer", "URL", "BugReports"), names(desc)),
               function(f) if (is.na(desc[f])) "" else
                 sprintf("<tr><td>%s:</td><td>%s</td></tr>", f, esc(gsub("\\s+", " ", desc[f]))), "")
contents <- paste0("<li><a href='#", topics$name[ord], "'><code>", esc(topics$name[ord]), "</code></a>: ",
                   esc(topics$title[ord]), "</li>", collapse = "\n")
css <- paste(readLines(file.path(R.home("doc"), "html", "R.css"), warn = FALSE), collapse = "\n")
katex <- "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/"
page <- c(
  "<!DOCTYPE html>", "<html lang='en'><head><meta charset='utf-8'>",
  "<meta name='viewport' content='width=device-width, initial-scale=1'>",
  sprintf("<title>Help for package %s</title>", name),
  sprintf("<link rel='stylesheet' href='%skatex.min.css'>", katex),
  sprintf("<script defer src='%skatex.min.js'></script>", katex),
  "<script>const macros = {'\\\\R': '\\\\textsf{R}', '\\\\mbox': '\\\\text', '\\\\code': '\\\\texttt'};",
  "document.addEventListener('DOMContentLoaded', function () { if (typeof katex === 'undefined') return;",
  "  for (const el of document.getElementsByClassName('reqn')) katex.render(el.textContent, el,",
  "    {throwOnError: false, macros: macros, displayMode: el.tagName === 'P' }); });</script>",
  "<style>", css, "body { margin: 0 auto; } h2 { text-align: left; } table.desc td:first-child { vertical-align: top;",
  "font-weight: bold; white-space: nowrap; padding-right: 1em; } pre { background: #f8f8f8; padding: .5em; overflow-x: auto; }",
  "</style></head><body><div class='container'>",
  sprintf("<h1>Package &lsquo;%s&rsquo;</h1>", name),
  sprintf("<p style='text-align:center'>%s</p>", format(Sys.Date(), "%B %d, %Y")),
  "<table class='desc'>", rows, "</table>",
  "<h2>Contents</h2><ul style='columns: 1'>", contents, "</ul>",
  body,
  "</div></body></html>")
writeLines(page, html, useBytes = TRUE)
cat("wrote", html, "\n")
