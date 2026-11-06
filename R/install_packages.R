# Install everything the R port needs. Run once:  Rscript D:\Minh\sae_new\R\install_packages.R
# (or source() it from RStudio). wbsae has no compiled code, so Rtools is not needed.
repos <- "https://cloud.r-project.org"
need <- c("jsonlite", "haven", "testthat", "lme4")      # haven reads .dta; testthat/lme4 for the unit tests
miss <- need[!need %in% rownames(installed.packages())]
if (length(miss)) install.packages(miss, repos = repos)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(.f)) dirname(normalizePath(sub("^--file=", "", .f[1]))) else "D:/Minh/sae_new/R"
install.packages(file.path(here, "wbsae"), repos = NULL, type = "source")
library(wbsae)
cat("wbsae", as.character(packageVersion("wbsae")), "installed\n")
