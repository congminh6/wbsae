//Master do-file: regenerates every log used in the Stata Journal article.
//Run with the working directory set to the folder that contains this file.
version 14
set more off
clear all
set linesize 80

//---------------------------------------------------------------------
// Set this once.  Everything below reads and writes here.
//   global saedata "C:/myproject/sae"
// Leave it empty to use a "sae" folder under Stata's PERSONAL directory.
//---------------------------------------------------------------------
global saedata ""

//sjlog is the tool The Stata Journal supports; texdoc output is not
//accepted for submission.  Install with:  ssc install sjlatex
//(or:  net from http://www.stata-journal.com/production)

local dofiles ///
    1.create_data           ///
    2.model_fit_ell_example ///
    3.model_fit_H3EB_example ///
    4.model_fit_remlEB_example ///
    5.model_fit_reml2EB_example

foreach f of local dofiles {
    texdoc do "`f'.do", replace
}
