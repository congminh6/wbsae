set more off
clear all

//---------------------------------------------------------------------
// $saebench is the ONE path this simulation depends on: the folder that
// holds popX.dta and receives the results.  Set it once, e.g.
//     global saebench "C:/myproject/sae_benchmarking/0.data"
//---------------------------------------------------------------------
if ("$saebench" == "") {
    display as error "set global saebench to the data folder first"
    exit 198
}
capture mkdir "$saebench"

cap set processors 8

/*
Author: Paul Corral
Version @2 differs from previous one in that we create a model where 
UC models have a better fit (R2 ~ 0.18), also welfare is somewhat more skewed

We start off by creating a fake data set illustrated in Marhuenda et al. (2017).
 https://rss.onlinelibrary.wiley.com/doi/pdf/10.1111/rssa.12306
*/
/*
Purpose of file is to test SAE model performance by imputing on to the 
population instead of a sample. This should remove all other sources of bias.
*/

cap which groupfunction
if (_rc) ssc install groupfunction

*===============================================================================
// Parameters for simulated data set
*===============================================================================
	version 15
	set seed 734137
	global numobs = 120000
	global areasize  = 3000
	global psusize   = 200
	
	//We have 2 location effects below
	global sigmaeta_psu   = 0.1  
	global sigmaeta_area  = 0.15
	//We have household specific errors
	global sigmaeps   = 0.5
	//locals
	local obsnum    = $numobs
	local areasize  = $areasize
	local psusize   = $psusize

	
	//Beta parameters
	local alpha1 2.5
	local alpha2 25
	
	//FOr gamma sampling, b=2.5 for n=50, and b = 1.5 for n=75
	local _A = 0.15
	local _B = 5.5
	
*===============================================================================
//1.Create simulated data
*===============================================================================
//Start off with # of observations
set obs `=`obsnum'/`areasize''	
	gen area = _n
		lab var area "Area identifier"
	//Create regions
	gen region = runiform()
	sort region
	replace region = ceil(_n/10)
	sort area
	//expand to create 10 psu per area
	expand `=`areasize'/`psusize''
	sort area
	//PSUs labelled from 1 to 10 within each area
	gen psu = _n - (area-1)*`=`areasize'/`psusize''
		lab var psu "PSU identifier"
	//expand to create 50 observations by psu	
	expand `psusize'
	sort area psu
	//Household id
	gen hhid = _n
		lab var hhid "Household identifier"
		
	//Covariates, some are corrlated to the area and psu's label
	gen x1=runiform()<=(0.3+.5*area/(`obsnum'/`areasize') + ///
	0.2*psu/(`areasize'/`psusize'))
	gen x2=runiform()<=(0.2)
	gen x3= runiform()<=(0.1 + .2*area/int(`obsnum'/`areasize'))
	gen x4= runiform()<=(0.5+0.3*area/int(`obsnum'/`areasize') + ///
	0.1*psu/int(`areasize'/`psusize'))
	gen x5= round(max(1,rpoisson(3)*(1-.1*area/int(`obsnum'/`areasize'))),1)
	gen x6= runiform()<=0.4
	gen x7=rpoisson(3)*(1*psu/int(`areasize'/`psusize')- 1*area/int(`obsnum'/`areasize')+ 1*uniform())
	
	//note that this matches the model from eq. 3 of Corral et al. (2021)
	//let's add 4 domains
	tab region, gen(lareg)
	gen XB = 3+ .09* x1-.04* x2 - 0.09*x3 + 0.4*x4 - 0.25*x5 + 0.1*x6 + 0.33*x7 + 0.25*lareg4 -0.1*lareg1
		lab var XB "Linear fit"
		
//Create psu level means...
groupfunction, mean(x*) merge by(area psu)
//Create area level variance
groupfunction, var(XB)  merge by(area)
//Indicate first area observation
bysort area: gen area_1st = 1 if _n==1
//Indicate first psu observation
bysort area psu: gen psu_1st = 1 if _n==1
sort hhid
//We need weights for SAE command
gen hhsize = 1
lab var hhsize "HH size for command"
//Save population's Xs and linear fit
//random area effects
	gen double eta_a = rnormal(0,$sigmaeta_area) if area_1st==1
	replace eta_a = eta_a[_n-1] if missing(eta_a)
	gen double eta_p = rnormal(0,$sigmaeta_psu) if psu_1st ==1
	replace eta_p = eta_p[_n-1] if missing(eta_p)
	//household errors
	gen eps = rnormal(0,$sigmaeps)
	//Y, normally distributed
	egen double Y = rsum(XB eta_a eta_p eps)
	
	
	pctile double y_p = Y, nq(100)
	forval z=1/99{
		gen pline_`z' = y_p[`z']
	}
	
	pctile double ye_p = exp(Y), nq(100)
	forval z=1/99{
		gen plinee_`z' = ye_p[`z']
	}

tempfile full
save `full'
*===============================================================================
//Determine sample 
*===============================================================================
keep region area psu
duplicates drop region area psu, force
	sample 60, by(region) count
	
merge 1:m area psu using `full'
	gen sample_psu = _m==3
	drop _m
	
//Select 15 hh by PSU selected
sort hhid	
bysort area psu: gen double uni = runiform()	
bysort area psu (uni): gen selected = (_n<=15) & (sample_psu==1)	
drop eta_a eta_p eps Y

sort hhid
	
save "$saebench/popX.dta", replace

