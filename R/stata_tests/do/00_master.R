# R port of 00.Master_tex.do: runs scripts 1-5 in order (each writes its own log)
.f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(.f)) dirname(normalizePath(sub("^--file=", "", .f[1]))) else "."
sd <- Sys.getenv("SAEDATA", file.path(here, "..", "..", "..", "Stata", "do", "sae"))
have_stata <- file.exists(file.path(sd, "survey.dta")) && file.exists(file.path(sd, "census.dta"))
for (s in c(if (!have_stata) "1_create_data.R", "2_model_fit_ell_example.R", "3_model_fit_H3EB_example.R",
            "4_model_fit_remlEB_example.R", "5_model_fit_reml2EB_example.R"))
  system2(file.path(R.home("bin"), "Rscript"), shQuote(file.path(here, s)))
