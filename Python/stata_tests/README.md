# Python ports of the Stata test do-files

One script per do-file in `Stata/do` and `Stata/bench`, with the same commands and options:

| Stata | Python |
|---|---|
| `do/00.Master_tex.do` | `do/00_master.py` |
| `do/1.create_data.do` | `do/1_create_data.py` |
| `do/2.model_fit_ell_example.do` | `do/2_model_fit_ell_example.py` |
| `do/3.model_fit_H3EB_example.do` | `do/3_model_fit_H3EB_example.py` |
| `do/4.model_fit_remlEB_example.do` | `do/4_model_fit_remlEB_example.py` |
| `do/5.model_fit_reml2EB_example.do` | `do/5_model_fit_reml2EB_example.py` |
| `bench/1.dataprep.do` | `bench/1_dataprep.py` |
| `bench/2.run_benchmark_sim.do` | `bench/2_run_benchmark_sim.py [NSIM MCREP BSREP] [--from A --to B]` (default 1000 50 200; resumable) |
| `bench/3.export_bench_table.do` | `bench/3_export_bench_table.py <results.csv> <texdir> [--allow-partial]` |
| `bench/4.figure_bench_mse.do` | `bench/4_figure_bench_mse.py <results.csv> <figdir> [--allow-partial]` |
| (parallel 1,000-population run) | `bench/run_parallel.py` + `bench/merge_chunks.py` |

**Data.** The scripts read your Stata data directly: `Stata/do/sae/survey.dta` and `census.dta`
(override with the environment variable `SAEDATA`) and `Stata/bench/popX.dta` (override with `SAEBENCH`).
If those files are missing, `1_create_data.py` / `bench/1_dataprep.py` rebuild the same design with
Python's random numbers, which will not match Stata draw for draw.

**Outputs** go to `run_results/python/do` and `run_results/python/bench` (override with `SAE_RESULTS`);
nothing is written into the Stata folders.

```bat
cd D:\Minh\sae_new\Python\stata_tests
python do\00_master.py
```

## The 1,000-population benchmark

`bench/2_run_benchmark_sim.py` reproduces `2.run_benchmark_sim.do` (seed 346478, mcrep 50, bsrep 200,
19 poverty lines from popX). Run sequentially it takes days, so run it in parallel chunks:

```bat
cd D:\Minh\sae_new\Python\stata_tests\bench
python run_parallel.py --workers 8
python 3_export_bench_table.py ..\..\..\run_results\python\bench\results_code_check_v2_all.csv ..\..\..\run_results\python\bench
python 4_figure_bench_mse.py   ..\..\..\run_results\python\bench\results_code_check_v2_all.csv ..\..\..\run_results\python\bench
```

* Seeds follow Stata's `2.run_benchmark_sim_v2.do`: the population stream is kept separate from `sae`, and
  population z's `sim_h3` call uses seed 3498743 + z - 1, so Monte Carlo and bootstrap draws also differ across
  populations. Files are named `results_code_check_v2_*`. Add `--fixed-seed` to reproduce the first run
  (seed 3498743 in every call, files `results_code_check_*`); the two never overwrite each other.
* `--workers` = number of parallel processes (default: CPU cores minus 1). Each one runs a contiguous
  block of populations, single-threaded, and writes `results_code_check_A-B.csv`, `worker_A-B.out` and a log.
* The populations are **identical** to a single sequential run: all population errors come from one
  seeded stream drawn in order, so the chunking does not change any number (tested).
* Resumable: if the machine stops, run the same command with the **same `--workers`**; finished
  populations are skipped. `merge_chunks.py` (run automatically at the end, or by hand) writes
  `results_code_check_v2_all.csv` and lists any populations still missing.
* Try a quick test first, e.g. `--nsim 4 --mcrep 2 --bsrep 2` with `SAE_RESULTS` set to a scratch folder.

## What should match Stata

On the same data: every `sae model` result (coefficients, SEs, sigma's, alpha model, `alfatest`
variables), the poverty lines, and the transformation parameters. Simulation, bootstrap and benchmark
results use different random-number generators, so compare them statistically (point estimates within a
few Monte Carlo s.e.; MSEs of the same order), not digit for digit.
