*! 3.export_bench_table.do
*! Writes generated/table_bench_rows.tex (table 1 of the article) from the
*! completed benchmarking simulation archive.
*!
*! Input : results_code_check.dta -- one row per area per population, written
*!         by 2.run_benchmark_sim.do.  Must contain 1,000 populations.
*! Output: table_bench_rows.tex in <texdir>.
*!
*! usage: do 3.export_bench_table.do <results.dta> <texdir>

version 17
clear all
set more off
args resfile texdir
if ("`resfile'" == "" | "`texdir'" == "") {
    display as error ///
        "usage: do 3.export_bench_table.do <results.dta> <texdir>"
    exit 198
}
confirm file "`resfile'"

use "`resfile'", clear
confirm variable sim Unit Mean bm_Mean mse_Mean mse_bm_Mean true_Mean

quietly levelsof sim, local(sims)
local L : word count `sims'
if (`L' != 1000) {
    display as error "expected 1,000 populations, found `L' -- refusing to write"
    exit 459
}

// the 19 poverty lines, in ascending order, as they appear in the variable names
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

// report the 10th, 25th, 50th, 75th and 90th percentile lines
local wanted 2 5 10 15 18          // positions in the 5(5)95 grid
local ptiles 10 25 50 75 90

tempname T
file open `T' using "`texdir'/table_bench_rows.tex", write text replace

local k = 1
foreach pos of local wanted {
    local t : word `pos' of `lines'
    local p : word `k' of `ptiles'
    local zline = real(subinstr("`t'", "_", ".", .))

    preserve
        keep Unit pov__`t' avg_fgt0_`t' bm_fgt0_`t' ///
             mse_avg_fgt0_`t' mse_bm_fgt0_`t'
        generate double e_eb = avg_fgt0_`t' - pov__`t'
        generate double e_bm = bm_fgt0_`t'  - pov__`t'
        generate double s_eb = e_eb^2
        generate double s_bm = e_bm^2
        collapse (mean) e_eb e_bm s_eb s_bm ///
                 mse_avg_fgt0_`t' mse_bm_fgt0_`t', by(Unit)
        // area-level summaries, then averaged over areas, x100
        generate double aab_eb   = abs(e_eb)*100
        generate double aab_bm   = abs(e_bm)*100
        generate double armse_eb = sqrt(s_eb)*100
        generate double armse_bm = sqrt(s_bm)*100
        generate double rep_eb   = sqrt(mse_avg_fgt0_`t')*100
        generate double rep_bm   = sqrt(mse_bm_fgt0_`t')*100
        foreach q in aab_eb armse_eb rep_eb aab_bm armse_bm rep_bm {
            quietly summarize `q', meanonly
            local `q' : display %5.2f r(mean)
        }
        file write `T' "`p'th (" %4.1f (`zline') ") & `aab_eb' & `armse_eb'" ///
            " & `rep_eb' & `aab_bm' & `armse_bm' & `rep_bm' \\" _n
    restore
    local k = `k' + 1
}
file close `T'
display as result "Wrote `texdir'/table_bench_rows.tex"
