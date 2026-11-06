"""Run the 1,000-population benchmark in parallel chunks, then merge the results.

Usage: python run_parallel.py [--workers W] [--nsim 1000] [--mcrep 50] [--bsrep 200] [--fixed-seed]

Default seeds follow Stata's 2.run_benchmark_sim_v2.do (sae seed 3498743 + z - 1; files results_code_check_v2_*);
--fixed-seed reproduces the first run (seed 3498743 in every population; files results_code_check_*).

Splits populations 1..NSIM into W contiguous chunks and runs 2_run_benchmark_sim.py on each
in its own process (one thread each). Each chunk writes results_code_check_A-B.csv and a log
in <results>/bench. The populations are identical to a single sequential run with the same seed.
Rerun the same command (same --workers) to resume after an interruption: finished
populations are skipped. When all chunks finish, merge_chunks.py writes results_code_check_all.csv.
Default workers = number of CPU cores minus 1."""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _common import BENCH_OUT, SAEBENCH, popx_file  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
ap.add_argument("--nsim", type=int, default=1000)
ap.add_argument("--mcrep", type=int, default=50)
ap.add_argument("--bsrep", type=int, default=200)
ap.add_argument("--fixed-seed", action="store_true")
o = ap.parse_args()

try:
    print(f"population file: {popx_file()}")
except FileNotFoundError:
    sys.exit(f"popX.dta not found in {SAEBENCH}.\nCopy Stata's bench folder there, or set SAEBENCH to the folder "
             f"that holds popX.dta, e.g.  set SAEBENCH=D:\\Minh\\sae_new\\Stata\\bench")
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
pre = "" if o.fixed_seed else "v2_"
step = -(-o.nsim // o.workers)
procs = []
for lo in range(1, o.nsim + 1, step):
    hi = min(o.nsim, lo + step - 1)
    out = open(BENCH_OUT / f"worker_{pre}{lo}-{hi}.out", "a")
    cmd = [sys.executable, str(HERE / "2_run_benchmark_sim.py"), str(o.nsim), str(o.mcrep), str(o.bsrep),
           "--from", str(lo), "--to", str(hi)] + (["--fixed-seed"] if o.fixed_seed else [])
    procs.append((lo, hi, subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT, env=env), out))
    print(f"started populations {lo}-{hi}")
t0 = time.time()
while any(p.poll() is None for _, _, p, _ in procs):
    time.sleep(60)
    ndone = 0
    for lo, hi, _, _ in procs:
        f = BENCH_OUT / f"worker_{pre}{lo}-{hi}.out"
        ndone += f.read_text(errors="ignore").count("done with sim") if f.exists() else 0
    print(f"[{(time.time() - t0) / 60:6.1f} min] populations finished this session: {ndone}", flush=True)
bad = [(lo, hi) for lo, hi, p, _ in procs if p.returncode != 0]
for *_, f in procs:
    f.close()
if bad:
    shown = set()
    for lo, hi in bad:
        tail = (BENCH_OUT / f"worker_{pre}{lo}-{hi}.out").read_text(errors="ignore").strip().splitlines()[-12:]
        key = "\n".join(tail[-3:])
        if key not in shown:
            shown.add(key)
            print(f"\n---- end of worker_{lo}-{hi}.out ----\n" + "\n".join(tail))
    sys.exit(f"chunks failed: {bad} -- see worker_*.out in {BENCH_OUT}; rerun the same command to resume")
subprocess.run([sys.executable, str(HERE / "merge_chunks.py"), "--nsim", str(o.nsim)], check=True)
