*! 4.figure_bench_mse.do
*! Draws figure 2 of the article: reported against realized RMSE of the
*! headcount ratio at all nineteen poverty lines, benchmarked and
*! unbenchmarked.
*!
*! Input : results_code_check.dta (1,000 populations), from
*!         2.run_benchmark_sim.do.
*! Output: fig_bench_mse.eps (and .pdf) in <figdir>.
*!
*! usage: do 4.figure_bench_mse.do <results.dta> <figdir>

version 17
clear all
set more off
args resfile figdir
if ("`resfile'" == "" | "`figdir'" == "") {
    display as error "usage: do 4.figure_bench_mse.do <results.dta> <figdir>"
    exit 198
}
confirm file "`resfile'"

use "`resfile'", clear
quietly levelsof sim, local(sims)
local L : word count `sims'
if (`L' != 1000) {
    display as error "expected 1,000 populations, found `L' -- refusing to draw"
    exit 459
}

unab allfgt : avg_fgt0_*
local lines
foreach v of local allfgt {
    local nm = subinstr("`v'", "avg_fgt0_", "", .)
    local lines `lines' `nm'
}
local nlines : word count `lines'
if (`nlines' != 19) {
    display as error "expected 19 poverty lines, found `nlines'"
    exit 459
}

// ---- collapse to one row per line: mean over areas of the area-level RMSEs
tempname P
tempfile plotdata
postfile `P' int ptile double(real_eb rep_eb real_bm rep_bm) using `plotdata', replace

local k = 1
foreach t of local lines {
    local p = `k'*5
    preserve
        keep Unit pov__`t' avg_fgt0_`t' bm_fgt0_`t' ///
             mse_avg_fgt0_`t' mse_bm_fgt0_`t'
        generate double e1 = avg_fgt0_`t' - pov__`t'
        generate double e2 = bm_fgt0_`t'  - pov__`t'
        generate double s1 = e1^2
        generate double s2 = e2^2
        collapse (mean) s1 s2 mse_avg_fgt0_`t' mse_bm_fgt0_`t', by(Unit)
        foreach v in s1 s2 mse_avg_fgt0_`t' mse_bm_fgt0_`t' {
            quietly replace `v' = sqrt(`v')*100
        }
        quietly summarize s1, meanonly
        local r1 = r(mean)
        quietly summarize mse_avg_fgt0_`t', meanonly
        local q1 = r(mean)
        quietly summarize s2, meanonly
        local r2 = r(mean)
        quietly summarize mse_bm_fgt0_`t', meanonly
        local q2 = r(mean)
    restore
    post `P' (`p') (`r1') (`q1') (`r2') (`q2')
    local k = `k' + 1
}
postclose `P'

use `plotdata', clear
label variable ptile "Poverty line (percentile of welfare)"

twoway (connected rep_eb  ptile, lpattern(dash) msymbol(square) msize(small)) ///
       (connected real_eb ptile, lpattern(solid) msymbol(circle) msize(small)) ///
       , name(unb, replace) nodraw scheme(sj)                                  ///
         title("Unbenchmarked", size(medsmall))                                ///
         ytitle("RMSE of FGT{sub:0} ({&times}100)") ylabel(0(0.5)3, angle(0))  ///
         xlabel(10(20)90) legend(off)

twoway (connected rep_bm  ptile, lpattern(dash) msymbol(square) msize(small)) ///
       (connected real_bm ptile, lpattern(solid) msymbol(circle) msize(small)) ///
       , name(bm, replace) nodraw scheme(sj)                                   ///
         title("Benchmarked", size(medsmall))                                  ///
         ytitle("") ylabel(0(0.5)3, angle(0)) xlabel(10(20)90)                 ///
         legend(order(2 "Realized (empirical)" 1 "Reported (bootstrap MSE)")   ///
                rows(1) size(small) region(lstyle(none)))

graph combine unb bm, rows(1) xcommon ycommon scheme(sj) ///
    graphregion(color(white))
graph export "`figdir'/fig_bench_mse.eps", replace
capture graph export "`figdir'/fig_bench_mse.pdf", replace
display as result "Wrote `figdir'/fig_bench_mse.eps"
