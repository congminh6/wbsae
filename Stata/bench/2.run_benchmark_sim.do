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

cap set processors 4
set seed 346478

tempfile elcompleto test myPop true
forval z=1/1000{
	qui{
	use "$saebench/popX.dta", clear
	//random area effects
	gen double eta_a = rnormal(0,$sigmaeta_area) if area_1st==1
	replace eta_a = eta_a[_n-1] if missing(eta_a)
	gen double eta_p = rnormal(0,$sigmaeta_psu) if psu_1st ==1
	replace eta_p = eta_p[_n-1] if missing(eta_p)
	//household errors
	gen eps = rnormal(0,$sigmaeps)
	//Y, normally distributed
	egen double Y = rsum(XB eta_a eta_p eps)
	
	gen eps_sample =  rnormal(0,$sigmaeps) if selected==1
	egen double Y_s = rsum(XB eta_a eta_p eps_sample)
	
	gen hid = string(region)+"0"*(area<10)+string(area)
	
	gen double HID = real(hid)
	drop hid
	
	if (`z')==1{
		local thelines
		forval i=5(5)95{
			sum plinee_`i'
			local thelines `thelines' `r(mean)'
		}
	}
	
	preserve
		foreach ll of local thelines{
			mata: st_local("nom", strtoname(strofreal(`ll')))
			gen pov_`nom' = Y < ln(`ll') if !missing(Y)
		}
		
		gen true_Mean = exp(Y)
		groupfunction, mean(pov_* true_Mean) by(HID)
		
		rename HID Unit
	save `true', replace
	restore
	
	save `myPop', replace
	
	if (`z'==1){
		preserve
		sae data import, datain("`myPop'") varlist(x1 x2 x3 x4 x5 x6 x7 lareg4 lareg1 hhsize) ///
				area(HID) uniqid(hhid) dataout("`test'") 
		restore	
	}
	
	keep if selected==1

	sae sim h3 Y_s  x1 x2 x3 x4 x5 x6 x7 lareg4 lareg1 , area(HID) mcrep(50) bsrep(200) matin(`test') ///
	ind(mean fgt0) aggids(0) pwcensus(hhsize) uniqid(hhid) plines(`thelines') ///
	bench(4) bm(mean fgt0) wbm(hhsize) lny 
	 
	gen sim = `z'
	
	merge 1:1 Unit using `true'
		drop if _m==2
		drop _m
	 
	if (`z'>1) append using "$saebench/results_code_check.dta"
	save "$saebench/results_code_check.dta", replace

	}
	dis as error "done with sim `z'"
}	

