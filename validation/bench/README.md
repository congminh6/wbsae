# Benchmark validation: Stata vs R vs Python (1,000 populations)

Inputs: run_results/stata/bench/results_code_check.dta, run_results/{python,r}/bench/results_code_check_all.csv

    cd D:\Minh\sae_new\validation\bench
    python bench_analyze.py   # per-line R vs Python comparison, Stata vs port distributions -> by_line_python_vs_r.csv, summary.json
    python bench_halves.py    # split-half test for frozen Monte Carlo noise

Main findings (see the "SAE benchmark validation" doc):
- Stata's results_code_check.dta holds 2 distinct populations (sim 1, and sims 2-1000 identical), because
  sae sim h3 runs `set seed 3498743` on every call. Fix: save c(rngstate) after drawing the population, restore it after sae.
- R and Python: same population draws, same true RMSE and coverage at all 19 lines.
- Per-area bias and estimated RMSE differ slightly between R and Python because each program's fixed seed freezes
  its Monte Carlo / bootstrap noise across populations (split-half correlation 0.89-0.92 within, 0.33 across).
- Stata's two populations fall inside the ports' 5-95% band on all 20 summaries.
