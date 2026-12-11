*==============================================================================
* make_test_fixtures.do
*
* ONE source for every dataset and every reference number used by the R and
* Python unit tests of wbsae.  Run it in Stata whenever the design of the test
* data changes or a new version of the Stata `sae' package should become the
* reference; then run   python tools/sync_fixtures.py   and commit.
*
* Writes into  <repo>/fixtures/stata/
*
*   Data (all variables stored as double, so R / Python read the exact values)
*     pop_main.dta     20,000 households, 400 small areas (HID), 40 domains
*     svy_main.dta     20% sample of pop_main by HID
*     pop_small.dta     4,000 households,  80 small areas,  8 domains
*     svy_small.dta    30% sample of pop_small by HID
*     auxvec.dta       4,000 rows of plain random vectors for unit tests that
*                      need "some numbers" (uniform, normal, lognormal)
*
*   Reference values from Stata (deterministic; the ports must reproduce them)
*     cases.dta            one row per case: case id, dataset, exact command
*     expected_models.dta  every e() scalar and every element of every e()
*                          matrix after each case, long format
*     expected_transforms.dta  bcskew0 / lnskew0 / lnskew0w parameters and the
*                          skewness Stata obtains with them
*     ydump_ell_small.dta  the simulated welfare vectors of one `sae sim ell'
*     sim_ell_small.dta    Stata's output of that same run (indicators computed
*                          from exactly those vectors)
*     proc_ind_small.dta   `sae proc indicator' on that ydump
*
*   Reference distributions from Stata (random; compared statistically)
*     sim_h3_seeds.dta     `sae sim h3' on the small data, $NSEEDS seeds
*     sim_ell_seeds.dta    `sae sim ell' on the small data, $NSEEDS seeds
*     sim_reml_seeds.dta, sim_reml2_seeds.dta, sim_elleb_seeds.dta,
*     sim_lmm_eb_seeds.dta, sim_lmm_np_seeds.dta   the other simulation commands
*     expected_auto.dta    VIFs and stepwise selections (`sae model auto' steps)
*
*     manifest.txt         Stata version, sae version, date, seeds
*
* Requires the installed sae package (ssc / net install from
* github.com/pcorralrodas/SAE-Stata-Package). Takes a few minutes.
*==============================================================================
version 17
set more off
set linesize 120
clear all
set rng mt64            // fix the generator explicitly: results must not depend on defaults
set type double         // every generated variable is double

*------------------------------------------------------------------------------
* 0. Paths and settings
*------------------------------------------------------------------------------
* $REPO = root of the git repository (the folder holding Python/, R/, Stata/).
if ("$REPO" == "") global REPO "D:/Minh/sae_new"
global FX "$REPO/fixtures/stata"
capture mkdir "$REPO/fixtures"
capture mkdir "$FX"

global NSEEDS   = 20          // Stata runs per simulation for the statistical tests
global SEED0    = 20261105    // first seed of those runs (seed s = SEED0 + s)
global PLINES   16 24         // round poverty lines -> predictable column names
global MCREP    = 50
global BSREP    = 50

*------------------------------------------------------------------------------
* Helper programs
*------------------------------------------------------------------------------
* Population with a two-fold nested error structure: the design of
* Stata/do/1.create_data.do (Molina, Corral and Nguyen), parameterised.
capture program drop fx_makepop
program define fx_makepop
    syntax , n(integer) areasize(integer) psusize(integer) seed(integer)  ///
        [sigmaeta(real 0.15) sigmapsu(real 0.07) sigmaeps(real 0.25)]
    clear
    set seed `seed'
    set obs `n'
    gen double dom = (mod(_n, `areasize') == 1) * _n
    gen double psu = (mod(_n, `psusize')  == 1) * _n
    gen double u1  = rnormal(0, `sigmaeta') if dom != 0
    gen double u2  = rnormal(0, `sigmapsu') if psu != 0
    replace dom = dom[_n-1] if dom == 0
    replace psu = psu[_n-1] if psu == 0
    replace u1  = u1[_n-1]  if missing(u1)
    replace u2  = u2[_n-1]  if missing(u2)
    gen double e = rnormal(0, `sigmaeps')
    foreach v in dom psu {
        egen double g2 = group(`v')
        replace `v' = g2
        drop g2
    }
    gen double tdom = mod(psu - 1, `areasize' / `psusize') + 1   // subarea within domain
    gen double x1 = runiform() < (0.2 + 0.4*dom/40 + 0.4*tdom/10)
    gen double x2 = runiform() < 0.2
    gen double z1 = rnormal()                 // extra covariate for alpha models
    gen double weights = runiform()           // census-side weight variable
    gen double Y   = 3 + 0.03*x1 - 0.04*x2 + u1 + u2 + e
    gen double E_Y = exp(Y)
    gen double HID    = 100*(100 + dom) + tdom
    gen double hhid   = _n
    gen double hhsize = 1
    gen double uno    = 1
    _pctile E_Y, p(25)
    gen double pvar = r(r1)
    drop psu
    order hhid HID dom tdom
    sort hhid
end

* Stratified sample by HID plus survey-side weights.
capture program drop fx_makesvy
program define fx_makesvy
    syntax , pct(real) seed(integer)
    set seed `seed'
    sort hhid
    sample `pct', by(HID)
    gen double w        = 0.5 + 2.5*runiform()   // unequal survey weights
    gen double hhweight = 1/4000                  // constant weight, as in the examples
    gen double x9       = rnormal()               // pure-noise covariate (selection tests)
    gen double AREA2    = int(HID/1e2)            // = area(2) of reml2: the domain
    sort hhid
end

* Post every e() scalar and every element of every e() matrix.
capture program drop fx_dump_e
program define fx_dump_e
    args case
    local sc : e(scalars)
    foreach s of local sc {
        post fx_e ("`case'") ("scalar") ("`s'") (1) (1) ("") ("") (e(`s'))
    }
    local mats : e(matrices)
    foreach m of local mats {
        tempname M
        matrix `M' = e(`m')
        local rn : rowfullnames `M'
        local cn : colfullnames `M'
        forvalues i = 1/`=rowsof(`M')' {
            local r : word `i' of `rn'
            forvalues j = 1/`=colsof(`M')' {
                local c : word `j' of `cn'
                post fx_e ("`case'") ("matrix") ("`m'") (`i') (`j') ("`r'") ("`c'") (`M'[`i',`j'])
            }
        }
    }
end

* Run one case: load data, run command, record command and e().
capture program drop fx_case
program define fx_case
    gettoken case 0 : 0
    gettoken data 0 : 0
    local cmd `0'
    use "$FX/`data'.dta", clear
    di as txt _n "{hline}" _n as res "`case'" as txt ":  `cmd'"
    `cmd'
    post fx_c ("`case'") ("`data'") (`"`cmd'"')
    fx_dump_e `case'
end

*------------------------------------------------------------------------------
* 1. Data
*------------------------------------------------------------------------------
fx_makepop, n(20000) areasize(500) psusize(50) seed(734137)
save "$FX/pop_main.dta", replace
fx_makesvy, pct(20) seed(1)
save "$FX/svy_main.dta", replace

fx_makepop, n(4000) areasize(500) psusize(50) seed(11)
save "$FX/pop_small.dta", replace
fx_makesvy, pct(30) seed(3)
save "$FX/svy_small.dta", replace

clear
set seed 5
set obs 4000
gen double row     = _n
gen double unif    = runiform()
gen double norm_a  = rnormal()
gen double norm_b  = rnormal()
gen double lnorm_a = exp(rnormal(1, 0.6))
gen double lnorm_b = exp(rnormal(0, 0.8)) + 5
gen double lnorm_c = exp(rnormal(2, 0.5))
save "$FX/auxvec.dta", replace   // not "aux": AUX is a reserved device name on Windows

*------------------------------------------------------------------------------
* 2. First-stage models: e() at full precision
*------------------------------------------------------------------------------
postfile fx_c str32 caseid str16 data str244 cmd using "$FX/cases.dta", replace
postfile fx_e str32 caseid str8 kind str32 name double(row col) str80(rowname colname) ///
    double value using "$FX/expected_models.dta", replace

* small data: every model and option the ports implement
fx_case h3_basic      svy_small sae model h3  Y x1 x2, area(HID)
fx_case h3_w_alpha    svy_small sae model h3  Y x1 x2 [aw=w], area(HID) zvar(z1) yhat(x1) yhat2(x2)
fx_case ell_basic     svy_small sae model ell Y x1 x2, area(HID)
fx_case ell_w_alpha   svy_small sae model ell Y x1 x2 [aw=w], area(HID) zvar(z1)
foreach v in none robust cluster ell {
    fx_case h3_vce_`v' svy_small sae model h3  Y x1 x2 [aw=w], area(HID) vce(`v')
}
* REML: sae model reml / reml2 call xtmixed; record xtmixed's e() directly
* (it is exactly the call made inside sae_ebp.ado / sae_ebp_two.ado).
fx_case reml          svy_small xtmixed Y x1 x2 || HID:, reml
fx_case reml2         svy_small xtmixed Y x1 x2 || AREA2: || HID:, reml difficult

* main data: the do-file examples at full size
fx_case main_h3       svy_main  sae model h3  Y x1 x2, area(HID)
fx_case main_ell      svy_main  sae model ell Y x1 x2, area(HID)
fx_case main_h3_alpha svy_main  sae model h3  Y x1 x2, area(HID) zvar(x1)

postclose fx_e
postclose fx_c

*------------------------------------------------------------------------------
* 3. Zero-skewness transformations
*    Stata stops at |skewness| < 0.001, the ports solve the root exactly, so
*    lambda / k differ slightly. The tests check (a) the ports' transform of
*    E_Y with Stata's parameter reproduces Stata's skewness exactly and
*    (b) the ports' parameters are within Stata's stopping tolerance.
*------------------------------------------------------------------------------
postfile fx_t str32 name double value using "$FX/expected_transforms.dta", replace
foreach d in svy_small svy_main {
    use "$FX/`d'.dta", clear
    bcskew0 double __bc = E_Y
    post fx_t ("`d':bcskew0_lambda") (r(lambda))
    qui summarize __bc, detail
    post fx_t ("`d':bcskew0_skewness") (r(skewness))
    lnskew0 double __ln = E_Y
    post fx_t ("`d':lnskew0_k") (r(gamma))
    qui summarize __ln, detail
    post fx_t ("`d':lnskew0_skewness") (r(skewness))
    lnskew0w double __lnw = E_Y, weight(w)
    post fx_t ("`d':lnskew0w_k") (r(gamma))
    qui summarize __lnw [aw=w], detail
    post fx_t ("`d':lnskew0w_skewness") (r(skewness))
}
postclose fx_t

*------------------------------------------------------------------------------
* 4. Indicator stage, exactly: Stata's own simulated vectors
*------------------------------------------------------------------------------
tempfile cen_small thedump
sae data import, datain("$FX/pop_small.dta") varlist(x1 x2 z1 hhsize pvar) ///
    area(HID) uniqid(hhid) dataout(`cen_small')

use "$FX/svy_small.dta", clear
sae sim ell Y x1 x2 [aw=w], area(HID) eta(normal) eps(normal) lny          ///
    uniqid(hhid) pwcensus(hhsize) plines($PLINES) rep(20)                 ///
    indicators(fgt0 fgt1 fgt2) aggids(0 2) matin(`cen_small') allmata     ///
    ydump(`thedump') seed($SEED0)
save "$FX/sim_ell_small.dta", replace
sae data export, matasource(`thedump') datasave("$FX/ydump_ell_small.dta")

sae proc indicator, matasource(`thedump') aggids(0 2)                     ///
    indicators(fgt0 fgt1 fgt2 ge0 ge1 ge2 gini) plines($PLINES)
save "$FX/proc_ind_small.dta", replace

*------------------------------------------------------------------------------
* 5. Simulations with many seeds: Stata's Monte Carlo distribution
*------------------------------------------------------------------------------
tempfile acc
forvalues s = 1/$NSEEDS {
    use "$FX/svy_small.dta", clear
    qui sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize)   ///
        plines($PLINES) mcrep($MCREP) bsrep($BSREP) indicators(fgt0)      ///
        aggids(0 2) matin(`cen_small') seed(`=$SEED0 + `s'')
    gen double seed = $SEED0 + `s'
    if (`s' > 1) append using `acc'
    save `acc', replace
    di as txt "h3 seed `s' / $NSEEDS"
}
use `acc', clear
sort seed Unit
save "$FX/sim_h3_seeds.dta", replace

forvalues s = 1/$NSEEDS {
    use "$FX/svy_small.dta", clear
    qui sae sim ell Y x1 x2 [aw=w], area(HID) eta(normal) eps(normal) lny ///
        uniqid(hhid) pwcensus(hhsize) plines($PLINES) rep($MCREP)         ///
        indicators(fgt0) aggids(0 2) matin(`cen_small') allmata seed(`=$SEED0 + `s'')
    gen double seed = $SEED0 + `s'
    if (`s' > 1) append using `acc'
    save `acc', replace
    di as txt "ell seed `s' / $NSEEDS"
}
use `acc', clear
sort seed Unit
save "$FX/sim_ell_seeds.dta", replace

* The other simulation commands, same design. Each block: one Stata run per seed, stacked.
capture program drop fx_seeds
program define fx_seeds
    gettoken name 0 : 0
    local cmd `0'
    tempfile acc
    forvalues s = 1/$NSEEDS {
        use "$FX/svy_small.dta", clear
        qui `cmd' seed(`=$SEED0 + `s'')
        gen double seed = $SEED0 + `s'
        if (`s' > 1) append using `acc'
        save `acc', replace
        di as txt "`name' seed `s' / $NSEEDS"
    }
    use `acc', clear
    sort seed Unit
    save "$FX/`name'.dta", replace
end

* CensusEB under a one-fold REML fit (sae_ebp.ado)
fx_seeds sim_reml_seeds sae sim reml Y x1 x2, area(HID) lny uniqid(hhid)        ///
    pwcensus(hhsize) plines($PLINES) mcrep($MCREP) bsrep($BSREP)                ///
    indicators(fgt0) aggids(0 2) matin(`cen_small')
* CensusEB under a two-fold REML fit (sae_ebp_two.ado): subarea HID, area = HID/100
fx_seeds sim_reml2_seeds sae sim reml2 Y x1 x2, subarea(HID) area(2) lny        ///
    uniqid(hhid) pwcensus(hhsize) plines($PLINES) mcrep($MCREP) bsrep($BSREP)   ///
    indicators(fgt0) aggids(0 2) matin(`cen_small')
* CensusEB under an ELL fit (sae_mc_bs.ado, varest(ell))
fx_seeds sim_elleb_seeds sae sim elleb Y x1 x2, area(HID) lny uniqid(hhid)      ///
    pwcensus(hhsize) plines($PLINES) mcrep($MCREP) bsrep($BSREP)                ///
    indicators(fgt0) aggids(0 2) matin(`cen_small')
* sim lmm: H3 fit (bootstrap drawing is forced), EB location effects, alpha model
fx_seeds sim_lmm_eb_seeds sae sim lmm Y x1 x2 [aw=w], area(HID) varest(h3)      ///
    eta(normal) eps(normal) ebest zvar(z1) lny uniqid(hhid) pwcensus(hhsize)    ///
    plines($PLINES) rep($MCREP) indicators(fgt0) aggids(0 2) matin(`cen_small') allmata
* sim lmm: ELL fit, non-normal (empirical) eta and epsilon, bootstrap drawing
fx_seeds sim_lmm_np_seeds sae sim lmm Y x1 x2 [aw=w], area(HID) varest(ell)     ///
    eta(nonnormal) eps(nonnormal) bootstrap lny uniqid(hhid) pwcensus(hhsize)   ///
    plines($PLINES) rep($MCREP) indicators(fgt0) aggids(0 2) matin(`cen_small') allmata

*------------------------------------------------------------------------------
* 5b. Building blocks of `sae model auto'
*     sae 2.2.4 does not ship sae_model_auto.ado, and the GitHub version stops
*     with a Mata error against lsae_povmap 0.6, so the command itself has no
*     Stata reference. Its two selection steps do: the VIFs of the Mata
*     function _f_vif_mata and Stata's  stepwise, pr(): regress [aw=].
*------------------------------------------------------------------------------
use "$FX/svy_small.dta", clear
gen double x1z = x1*z1
gen double x2z = x2*z1
gen double x12 = x1*x2
global AUTOX x1 x2 z1 x9 x1z x2z x12
postfile fx_a str32 name double value str244 text using "$FX/expected_auto.dta", replace
mata: st_matrix("VIF", _f_vif_mata(st_data(., tokens("$AUTOX")), st_data(., "w")))
local i = 0
foreach v of global AUTOX {
    local ++i
    post fx_a ("vif:`v'") (VIF[`i', 1]) ("")
}
foreach p in 0.05 0.3 {
    stepwise, pr(`p'): regress Y $AUTOX [aw=w]
    local sel : colnames e(b)
    local cons _cons
    local sel : list sel - cons
    local sel : list sort sel
    post fx_a ("stepwise:`p'") (`p') ("`sel'")
}
postclose fx_a

*------------------------------------------------------------------------------
* 6. Manifest
*------------------------------------------------------------------------------
tempname fh
file open `fh' using "$FX/manifest.txt", write text replace
file write `fh' "generated_by: Stata/fixtures/make_test_fixtures.do" _n
file write `fh' "date: `c(current_date)' `c(current_time)'" _n
file write `fh' "stata_version: `c(stata_version)' (`c(flavor)', `c(os)')" _n
file write `fh' "rng: `c(rng_current)'" _n
file write `fh' "nseeds: $NSEEDS  seed0: $SEED0  mcrep: $MCREP  bsrep: $BSREP" _n
file write `fh' "plines: $PLINES" _n
file close `fh'
* append the header line of sae.ado (holds its version) to the manifest
capture findfile sae.ado
if (!_rc) {
    tempname in out
    file open `in'  using "`r(fn)'", read text
    file read `in' line
    file open `out' using "$FX/manifest.txt", write text append
    file write `out' "sae_ado_header: `macval(line)'" _n
    file close `out'
    file close `in'
}
type "$FX/manifest.txt"
di as res _n "Fixtures written to $FX. Next: python tools/sync_fixtures.py"
