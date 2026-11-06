//Do file presents examples for running REML2 CensusEB estimates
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
// Model fitting under REML2
// The model uses Stata's xtmixed in the background
*===============================================================================
//import data
use "$saedata/survey.dta", clear
	//fit model
	sae model reml2 Y x1 x2, subarea(HID) area(2) 
	//The use of REML does not allow for the inclusion of a model for 
	//heteroskedasticity.
cap: texdoc stlog close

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
//Obtain final small area estimates based on twofold census EB 
//Results are to be obtained at the PSU and the domain level
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	//obtain 2 poverty lines, 25th and 75th percentile
	sum E_Y [aw=hhweight], d
	local pline25 = r(p25)
	local pline75 = r(p75)

	//The following model specifications are used:
	//1: Assumes that the Y variable is in log terms, we request to back //
	//   transform before obtaining poverty and other indicators (lny)
	//2: The uniqid() option is necessary to ensure replicability
	//3: We indicate that the simulations are done at the household level
	//   and indicate population expansion factors to obtain values for the
	//   population
	//4: We indicate that the poverty line to be used is in the variable 
	//   "pvar" within the census data, plinevar()
	//5: We've requested for the estimates to be obtained from 100 Monte
	//	 Carlo repetitions, mcrep()
	//6: We've requested noise estimates (MSE) from 100 bootstrap replications,
	//   bsrep()
	//7: We've requested to estimate FGT0, headcount poverty, indicators(fgt0)
	//8: We've requested for results to be produced at the same level as noted
	//   under area() and subarea() options, aggids(0 2).
	//9: We've indicated that the census data is in the mata file `census_mata', 
	//   which was created using the sae data import command.
	sae sim reml2 Y x1 x2, subarea(HID) area(2)  lny uniqid(hhid) pwcensus(hhsize) ///
	plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) ///
	aggids(0 2) matin(`census_mata') 
cap: texdoc stlog close
sum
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
//Obtain final small area estimates based on EB
//Results are to be obtained at the PSU and the domain level
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	//obtain 2 poverty lines, 25th and 75th percentile
	sum E_Y [aw=hhweight], d
	local pline25 = r(p25)
	local pline75 = r(p75)

	//The following model specifications are modified from before:
	//1: We've added the appendsvy option to obtain censusEB estimates.
	//2. We've requested to apply the zero skewness log transformation
	sae sim reml2 E_Y x1 x2, subarea(HID) area(2)  lnskew uniqid(hhid) ///
	pwcensus(hhsize) pline(`pline25' `pline75') mcrep(100) bsrep(100) ///
	indicators(fgt0) aggids(0 2) matin(`census_mata') 
	
cap: texdoc stlog close
sum