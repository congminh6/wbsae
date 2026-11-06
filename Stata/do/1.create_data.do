texdoc stlog, cmdlog
/*
Annex, building simulated data for simulations

Do file below constructs data for a two fold nested error model. It follows the 
approach illustrated in the paper from Molina and others in the link below.

We start off by creating a simulated data set as illustrated in that same paper.
 https://rss.onlinelibrary.wiley.com/doi/pdf/10.1111/rssa.12306
*/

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

*===============================================================================
// Parameters for simulated data set
*===============================================================================
	set seed 734137
	global numobs = 20000
	global outsample = 50
	global areasize  = 500
	global psusize   = 50
	
	//We have 2 location effects below
	global sigmaeta   = 0.15   
	global sigmapsu  = 0.07
	//We have household specific errors
	global sigmaeps   = 0.25
	global model x1 x2
	
	local obsnum    = $numobs
	local areasize  = $areasize
	local psusize   = $psusize
	
*===============================================================================
//Create fake dataset
*===============================================================================

	set obs `obsnum'
	
	//Random location effects
	gen dom = (mod(_n,`areasize')==1)*_n 
	gen psu  = (mod(_n,`psusize')==1)*_n
	
	gen u1 = rnormal(0,$sigmaeta) if dom!=0
	gen u2 = rnormal(0, $sigmapsu)  if psu!=0
	
	replace dom = dom[_n-1] if dom==0
	replace psu = psu[_n-1] if psu==0
	
	replace u1 = u1[_n-1] if u1==.
	replace u2 = u2[_n-1] if u2==.
	gen e      = rnormal(0,$sigmaeps)
	
	foreach i in dom psu{
		egen g2 = group(`i')
		replace `i' = g2
		drop g2
	}
	
	gen tdom=real(substr(string(psu),-1,1))
	replace tdom = 10 if tdom==0
	drop psu
	
	//Covariates
	gen x1 = runiform()<(0.2+0.4*dom/40+0.4*tdom/10)
	gen x2 = runiform()<0.2
	
	//Generate income
	gen Y = 3 + 0.03*x1 -0.04*x2 + u1 + u2 + e
	
	gen E_Y = exp(Y) 
	
	//Get poverty line
	sum E_Y,d
	local povline = r(p25)
	
	//Hierarchical identifiers
	gen HID = 100*(100+dom) +tdom
	gen hhid = _n
	gen hhsize = 1
	
	gen double pvar = `povline'
	
	gen uno =1
	count
	preserve
		sort hhid
		sample 20, by(HID)
		
		//Household weights, every household has the same likelihood of being 
		//sampled
		gen hhweight = 1/4000
		
		save "$saedata/survey.dta", replace
	restore
	
	save "$saedata/census.dta", replace
texdoc stlog close