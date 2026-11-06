//DO file presents examples for running ELL
//Data must have been created beforehand (run 1.create_data.do).
//This do-file exercises the INSTALLED sae package: do not "run" a local build. 
set more off
set linesize 80
clear all

//---------------------------------------------------------------------
// $saedata is the ONE path these examples depend on: the folder holding
// survey.dta and census.dta.  Set it once, e.g.
//     global saedata "C:/myproject/sae"
// If it is not set, fall back to a "sae" folder under Stata's PERSONAL
// directory, which is what 1.create_data.do writes to by default.
//---------------------------------------------------------------------
if ("$saedata" == "") {
    local p : sysdir PERSONAL
    if ("`c(os)'" == "MacOSX") local p = subinstr("`p'", "\", "/", .)
    global saedata "`p'sae"
}
capture mkdir "$saedata"

texdoc stlog
*===============================================================================
// Model fitting under ELL
*===============================================================================
//Determine personal folder - this will only work if you've created the data
//import data
use "$saedata/survey.dta", clear
	//fit model
	sae model ell Y x1 x2, area(HID)
texdoc stlog close
texdoc stlog
//Determine personal folder - this will only work if you've created the data
//import data
use "$saedata/survey.dta", clear
	
	//Create dependent variable for alpha model
	// This is useful for alpha model selection
	// Just add any covariate to the zvar() option and specify alfatest()
	sae model ell Y x1 x2, area(HID) zvar(x1) alfatest(het)
	//new variables added to the data: 
// 1: het_alpha, the alpha model's dependent variable
// 2: het_xb, the predicted linear fit of the OLS model
// 3: _est_bGLS, dummy variable indicating which observations are use
texdoc stlog close
texdoc stlog
//Determine personal folder - this will only work if you've created the data
//import data
use "$saedata/survey.dta", clear
	
	//fit model with alpha model including interactions with linear fit
	sae model ell Y x1 x2, area(HID) yhat(x1)
	
texdoc stlog close
texdoc stlog
//Determine personal folder - this will only work if you've created the data
//import data
use "$saedata/survey.dta", clear

	//Same as before but interaction with squared linear fit
	sae model ell Y x1 x2, area(HID) yhat2(x1)
texdoc stlog close

texdoc stlog
*===============================================================================
// Importing the census for small area estimates
// Note that for the census we add the population expansion factors
// to the varlist(). We've also added a variable containing the poverty line
// "pvar".
*===============================================================================

tempfile census_mata
	sae data import, datain("$saedata/census.dta") varlist(x1 x2 hhsize pvar) ///
	area(HID) uniqid(hhid) dataout(`census_mata') 

*===============================================================================
//Obtain final small area estimates based on ELL approach
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	/*
	  The following model specifications are used:
	  1: Assume normal errors - eta(normal) and eps(normal)
	  2: Assumes that the Y variable is in log terms, we request to back //
	     transform before obtaining poverty and other indicators (lny)
	  3: The uniqid() option is necessary to ensure replicability
	  4: We indicate that the simulations are done at the household level
	     and indicate population expansion factors to obtain values for the
	     population, pwcensus().
	  5: We indicate that the poverty line to be used is in the variable 
	     "pvar" within the census data, plinevar()
	  6: We've requested for the estimates to be obtained from 100 simulated 
	     vectors, rep()
	  7: We've requested to estimate FGT0, headcount poverty, indicators(fgt0)
	  8: We've requested for results to be produced at the same level as the
	     area() variable, aggids(0).
	  9: We've indicated that the census data is in the mata file matin(`census_mata'), 
	     which was created using the sae data import command.
	  10: We add survey weights to the model fit via [aw=hhweight]
	*/
	sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(normal) eps(normal) lny ///
	uniqid(hhid) pwcensus(hhsize) plinevar(pvar) rep(100) indicators(fgt0) ///
	aggids(0) matin(`census_mata')
	
cap:texdoc stlog close

texdoc stlog
*===============================================================================
// Importing the census for small area estimates
// Note that for the census we add the population expansion factors
// to the varlist(). We've also added a variable containing the poverty line
// "pvar".
*===============================================================================

tempfile census_mata
	sae data import, datain("$saedata/census.dta") varlist(x1 x2 hhsize pvar) ///
	area(HID) uniqid(hhid) dataout(`census_mata') 
	
*===============================================================================
// Attempt to obtain estimates drawing errors from the empirical residuals and
// obtain poverty rates unde multiple lines
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	//obtain 2 poverty lines, 25th and 75th percentile
	sum E_Y, d
	local pline25 = r(p25)
	local pline75 = r(p75)
	//The following model specifications are modified from before:
	//1: Assume nonnormal errors - eta(normal) and eps(normal)
	//2: We indicate that poverty must be estimated at 2 lines, pline()
	//3: We'd also like for estimates to ALSO be aggregated to the national 
	//   level using aggids() and the hierarchical ID.
	tempfile thedump
	sae sim ell Y x1 x2 [aw=hhweight], area(HID) eta(nonnormal)  ///
	eps(nonnormal) lny uniqid(hhid) pwcensus(hhsize)  ///
	pline(`pline25' `pline75') rep(100) indicators(fgt0) ///
	aggids(0 5) matin(`census_mata') allmata ydump(`thedump')

//import the ydump - this is the rep(100) vectors of imputed welfare on the 
// census.
sae data export, matasource(`thedump')
	
texdoc stlog close
	

