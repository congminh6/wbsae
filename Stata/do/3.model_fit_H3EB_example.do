//Do file presents examples for running H3 census EB estimates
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
// Model fitting under H3 (see Van der Weide 2014; Nguyen et al. 2018)
*===============================================================================
//import data
use "$saedata/survey.dta", clear
	//fit model
	sae model h3 Y x1 x2, area(HID) 
texdoc stlog close

texdoc stlog
//import data
use "$saedata/survey.dta", clear
	
	//Create dependent variable for alpha model
	// This is useful for alpha model selection
	// Just add any covariate to the zvar() option and specify alfatest()
	sae model h3 Y x1 x2, area(HID) zvar(x1) alfatest(alpha)
	//new variables added to the data: 
	// 1: alpha_alpha, the alpha model's dependent variable
	// 2: alpha_xb, the predicted linear fit of the OLS model
	// 3: _est_bGLS, dummy variable indicating which observations are use
texdoc stlog close

texdoc stlog
//import data
use "$saedata/survey.dta", clear

	//fit model with alpha model including interactions with linear fit
	sae model h3 Y x1 x2, area(HID) yhat(x1)
	
texdoc stlog close

texdoc stlog	
//import data
use "$saedata/survey.dta", clear	
	
	//Same as before but interaction with squared linear fit
	sae model h3 Y x1 x2, area(HID) yhat2(x1)
texdoc stlog close

texdoc stlog
	
*===============================================================================
// Test different inverters
// Changing inverters can lead to faster model fitting and faster simulations
*===============================================================================
// The list below includes all the possible inverters
// invsym is the default method
local inverters invsym cholinv cholinv_la luinv luinv_la
local counter = 1
foreach inverter of local inverters{
	timer on `counter' 
	forval z = 1/100 {
		qui:sae model h3 Y x1 x2, area(HID) method(`inverter')
	}
	timer off `counter' 
	local counter = `counter'+1
}

timer list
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
//Obtain final small area estimates based on H3 census EB approach
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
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
	//8: We've requested for results to be produced at the same level as the
	//   area() variable, aggids(0).
	//9: We've indicated that the census data is in the mata file `census_mata', 
	//   which was created using the sae data import command.
	sae sim h3 Y x1 x2, area(HID)  lny uniqid(hhid) pwcensus(hhsize) ///
	plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) ///
	aggids(0) matin(`census_mata')
	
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
//Obtain final small area estimates based on H3 census EB approach
//Modify to use skewed natural log transformation with survey weights
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	//The following model specifications are modified from before:
	//1: Use lnskew_w option, note that we use the untransformed dependent 
	//   variable, E_Y. The command will transform the dependent variable 
	//   for the model and will backtransform the simulations. The _w suffix
	//   requests the command to use survey weights for the transformation.
	//2: Added alpha model to the simulation. 
	sae sim h3 E_Y  x1 x2 [aw=hhweight], area(HID) zvar(x2) lnskew_w ///
	uniqid(hhid) pwcensus(hhsize) plinevar(pvar) mcrep(100) bsrep(100) ///
	indicators(fgt0) aggids(0) matin(`census_mata')

cap:  texdoc stlog close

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
//Obtain final small area estimates based on H3 census EB approach
//Modify to use box-cox transformation
*===============================================================================
//Bring in the survey data
use "$saedata/survey.dta", clear
	//The following model specifications are modified from before:
	//1: Use bcox option, note that we use the untransformed dependent 
	//   variable, E_Y. The command will transform the dependent variable 
	//   for the model and will backtransform the simulations.
	sae sim h3 E_Y  x1 x2 [aw=hhweight], area(HID) zvar(x2) bcox ///
	uniqid(hhid) pwcensus(hhsize) plinevar(pvar) mcrep(100) bsrep(100) ///
	indicators(fgt0) aggids(0) matin(`census_mata')
	
cap: texdoc stlog close