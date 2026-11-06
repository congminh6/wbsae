set more off
clear all

//---------------------------------------------------------------------
// 2.run_benchmark_sim_v2.do
// Same design as 2.run_benchmark_sim.do, with the random-number streams fixed.
//
// Problem in v1: -sae sim h3- passes seed(3498743) (its default) to povmap,
// which runs -set seed-. Stata's generator is global, so after the first call
// every population restarts from the same state: sims 2-1000 were identical.
//
// Fix 1 (always on): save c(rngstate) right after the population is drawn and
//   restore it after -sae sim h3-, so population z+1 continues the stream.
// Fix 2 (switch below, default on): give -sae sim h3- a different seed in each
//   population, so its 50 Monte Carlo and 200 bootstrap draws also differ.
//   Without it those draws are the same in every population and their noise
//   does not average out (the "bias" column then mostly measures that noise).
//   Population 1 uses 3498743, the -sae- default, so sim 1 reproduces v1's sim 1.
//
// Output: $saebench/results_code_check_v2.dta  (v1's file is left untouched).
// Then: do 3.export_bench_table.do "$saebench/results_code_check_v2.dta" <texdir>
//       do 4.figure_bench_mse.do   "$saebench/results_code_check_v2.dta" <figdir>
//---------------------------------------------------------------------
if ("$saebench" == "") {
    display as error "set global saebench to the data folder first"
    exit 198
}
capture mkdir "$saebench"

local varyseed 1                      // 1 = Fix 2 on; 0 = fixed sae seed as in v1
local resfile "$saebench/results_code_check_v2.dta"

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

	//Fix 1: remember where the population stream is after this population's draws
	local popstate `c(rngstate)'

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

	//Fix 2: a different sae seed per population (sim 1 = the sae default 3498743)
	if (`varyseed'==1) local saeseed = 3498743 + `z' - 1
	else               local saeseed = 3498743

	sae sim h3 Y_s  x1 x2 x3 x4 x5 x6 x7 lareg4 lareg1 , area(HID) mcrep(50) bsrep(200) matin(`test') ///
	ind(mean fgt0) aggids(0) pwcensus(hhsize) uniqid(hhid) plines(`thelines') ///
	bench(4) bm(mean fgt0) wbm(hhsize) lny seed(`saeseed')

	//Fix 1: put the population stream back, so population z+1 continues from it
	set rngstate `popstate'

	gen sim = `z'
	gen saeseed = `saeseed'

	merge 1:1 Unit using `true'
		drop if _m==2
		drop _m

	if (`z'>1) append using "`resfile'"
	save "`resfile'", replace

	}
	dis as error "done with sim `z'"
}

//---------------------------------------------------------------------
// Check: every population should now be different
//---------------------------------------------------------------------
use "`resfile'", clear
preserve
	collapse (mean) true_Mean, by(sim)
	quietly duplicates report true_Mean
	local npop = r(unique_value)
	quietly count
	display as text "distinct populations: `npop' of `r(N)'"
	if (`npop' < r(N)) display as error "WARNING: some populations are repeated"
restore
