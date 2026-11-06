*==============================================================================
* export_validation_fixtures.do
* Saves, at full precision, what the R / Python validation needs from Stata
* that the texdoc logs do not contain:
*
*   stata_transform_params.dta : lambda (bcskew0) and k (lnskew0, lnskew0w)
*                                with all digits (the logs show 7)
*   stata_full_<step>.dta      : the COMPLETE output of every `sae sim`
*                                (the logs only show `list in 1/10`)
*   stata_ydump_2f.dta         : the 100 simulated welfare vectors of the
*                                2f ELL run, for an exact indicator check
*
* Commands and options are identical to do-files 2-5, so the first 10 rows of
* each stata_full_<step>.dta should reproduce the logs. Writes into $saedata.
*==============================================================================
version 14
set more off
clear all
if ("$saedata" == "") {
    local p : sysdir PERSONAL
    if ("`c(os)'" == "MacOSX") local p = subinstr("`p'", "\", "/", .)
    global saedata "`p'sae"
}

*------------------------------------------------------------------------------
* 1. Transformation parameters at full precision
*------------------------------------------------------------------------------
use "$saedata/survey.dta", clear
bcskew0  double __bc  = E_Y
scalar bc_lambda = r(lambda)
lnskew0  double __ln  = E_Y
scalar ln_k = r(gamma)
lnskew0w double __lnw = E_Y, weight(hhweight)
scalar lnw_k = r(gamma)
clear
set obs 1
gen double bcskew0_lambda = scalar(bc_lambda)
gen double lnskew0_k      = scalar(ln_k)
gen double lnskew0w_k     = scalar(lnw_k)
format %21.0g bcskew0_lambda lnskew0_k lnskew0w_k
list, noobs
save "$saedata/stata_transform_params.dta", replace

*------------------------------------------------------------------------------
* 2. Full sae sim outputs (same commands as do-files 2-5)
*------------------------------------------------------------------------------
tempfile census_mata
sae data import, datain("$saedata/census.dta") varlist(x1 x2 hhsize pvar) ///
    area(HID) uniqid(hhid) dataout(`census_mata')

* 2e  ELL, normal errors
use "$saedata/survey.dta", clear
sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(normal) eps(normal) lny ///
    uniqid(hhid) pwcensus(hhsize) plinevar(pvar) rep(100) indicators(fgt0) ///
    aggids(0) matin(`census_mata')
save "$saedata/stata_full_2e_sim_ell_normal.dta", replace

* 2f  ELL, non-normal errors, 2 lines, national + area, with ydump
use "$saedata/survey.dta", clear
sum E_Y, d
local pline25 = r(p25)
local pline75 = r(p75)
tempfile thedump
sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(nonnormal) eps(nonnormal) lny ///
    uniqid(hhid) pwcensus(hhsize) pline(`pline25' `pline75') rep(100) ///
    indicators(fgt0) aggids(0 5) matin(`census_mata') allmata ydump(`thedump')
save "$saedata/stata_full_2f_sim_ell_nonnormal.dta", replace
sae data export, matasource(`thedump') datasave("$saedata/stata_ydump_2f.dta")

* 3f-3h  H3 CensusEB
use "$saedata/survey.dta", clear
sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
    mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata')
save "$saedata/stata_full_3f_sim_h3_lny.dta", replace

use "$saedata/survey.dta", clear
sae sim h3 E_Y x1 x2 [aw=hhweight], area(HID) zvar(x2) lnskew_w uniqid(hhid) ///
    pwcensus(hhsize) plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) ///
    aggids(0) matin(`census_mata')
save "$saedata/stata_full_3g_sim_h3_lnskew_w.dta", replace

use "$saedata/survey.dta", clear
sae sim h3 E_Y x1 x2 [aw=hhweight], area(HID) zvar(x2) bcox uniqid(hhid) ///
    pwcensus(hhsize) plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) ///
    aggids(0) matin(`census_mata')
save "$saedata/stata_full_3h_sim_h3_bcox.dta", replace

* 4b-4c  REML EB
use "$saedata/survey.dta", clear
sum E_Y [aw=hhweight], d
local pline25 = r(p25)
local pline75 = r(p75)
sae sim reml Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) ///
    pline(`pline25' `pline75') mcrep(100) bsrep(100) indicators(fgt0) ///
    aggids(0) matin(`census_mata') appendsvy
save "$saedata/stata_full_4b_sim_reml_appendsvy.dta", replace

use "$saedata/survey.dta", clear
sae sim reml E_Y x1 x2, area(HID) lnskew uniqid(hhid) pwcensus(hhsize) ///
    pline(`pline25' `pline75') mcrep(100) bsrep(100) indicators(fgt0) ///
    aggids(0) matin(`census_mata')
save "$saedata/stata_full_4c_sim_reml_lnskew.dta", replace

* 5b-5c  two-fold REML CensusEB
use "$saedata/survey.dta", clear
sae sim reml2 Y x1 x2, subarea(HID) area(2) lny uniqid(hhid) pwcensus(hhsize) ///
    plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) aggids(0 2) ///
    matin(`census_mata')
save "$saedata/stata_full_5b_sim_reml2_lny.dta", replace

use "$saedata/survey.dta", clear
sae sim reml2 E_Y x1 x2, subarea(HID) area(2) lnskew uniqid(hhid) ///
    pwcensus(hhsize) pline(`pline25' `pline75') mcrep(100) bsrep(100) ///
    indicators(fgt0) aggids(0 2) matin(`census_mata')
save "$saedata/stata_full_5c_sim_reml2_lnskew.dta", replace

*------------------------------------------------------------------------------
* 3. Optional: Stata's own Monte Carlo spread. Re-run a sim with a few seeds
*    (seed() option) and save each; e.g. for H3:
*------------------------------------------------------------------------------
* forval s = 1/10 {
*     use "$saedata/survey.dta", clear
*     sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
*         mcrep(100) bsrep(100) indicators(fgt0) aggids(0) matin(`census_mata') seed(`=1000+`s'')
*     gen seed = 1000+`s'
*     save "$saedata/stata_seed_3f_`s'.dta", replace
* }
