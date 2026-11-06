"""Python port of bench/2.run_benchmark_sim.do (design-based check of benchmarked H3 CensusEB).

For each population z = 1..NSIM: redraw area/PSU/household errors on popX, compute the true
area FGT0 at 19 lines and the true mean, re-draw the sample's errors, run
    sae sim h3 Y_s x1-x7 lareg4 lareg1, area(HID) mcrep(50) bsrep(200) ind(mean fgt0)
        aggids(0) plines(<19 lines>) bench(4) bm(mean fgt0) wbm(hhsize) lny
and append the merged results to <results>/bench/results_code_check.csv.
Uses Stata's popX.dta (SAEBENCH) when present, so every population starts from the same X's,
sample and poverty lines as the Stata run.

Usage: python 2_run_benchmark_sim.py [NSIM] [MCREP] [BSREP] [--from A --to B] [--fixed-seed]
       (defaults 1000 50 200, as in Stata)
Seeds, as in Stata's 2.run_benchmark_sim_v2.do: population z's sim_h3 call uses seed 3498743 + z - 1,
so Monte Carlo and bootstrap draws differ across populations; results go to results_code_check_v2*.csv.
--fixed-seed: seed 3498743 in every call (as v1 / sae's default); results go to results_code_check*.csv.
The run is resumable: populations already in the results file are skipped.
--from/--to run only populations A..B and write results_code_check_A-B.csv. Every population's
errors are drawn from one seeded stream in order 1..NSIM, so chunks give exactly the same
populations as a single run; run_parallel.py launches the chunks and merge_chunks.py combines them."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from _common import BENCH_OUT, TMP, Log, popx_file, read_dta, wbsae  # noqa: E402
from wbsae._utils import pline_name  # noqa: E402

argv, opt = [], {}
it = iter(sys.argv[1:])
for a_ in it:
    if a_ == "--fixed-seed":
        opt["fixed"] = 1
    elif a_ in ("--from", "--to"):
        opt[a_[2:]] = int(next(it))
    else:
        argv.append(a_)
NSIM = int(argv[0]) if len(argv) > 0 else 1000
MCREP = int(argv[1]) if len(argv) > 1 else 50
BSREP = int(argv[2]) if len(argv) > 2 else 200
ZFROM, ZTO = opt.get("from", 1), opt.get("to", NSIM)
CHUNK = "from" in opt or "to" in opt
FIXED = "fixed" in opt
tag = ("" if FIXED else "_v2") + (f"_{ZFROM}-{ZTO}" if CHUNK else "")
sig_psu, sig_area, sig_eps = 0.1, 0.15, 0.5
log = Log("bench_2_run_benchmark_sim" + tag, BENCH_OUT)
rng = np.random.default_rng(346478)                                  # set seed 346478
px = popx_file()
print(f"-- population file: {px}")
pop0 = read_dta(px)
if "plinee_5" in pop0.columns:                 # Stata's popX: sum plinee_`i' ; r(mean)
    thelines = [float(pop0[f"plinee_{i}"].mean()) for i in range(5, 100, 5)]
    pop0 = pop0.drop(columns=[c for c in pop0.columns if c.startswith("pline")])
else:
    pl = pd.read_csv(BENCH_OUT / "plines.csv")
    thelines = [float(pl.loc[pl.z == i, "plinee"].iloc[0]) for i in range(5, 100, 5)]
X = ["x1", "x2", "x3", "x4", "x5", "x6", "x7", "lareg4", "lareg1"]
resfile = BENCH_OUT / f"results_code_check{tag}.csv"
done = set(pd.read_csv(resfile, usecols=["sim"])["sim"]) if resfile.exists() else set()
census = str(TMP / f"census_bench{tag}.wbsae")
if not done and Path(census).exists():
    Path(census).unlink()                      # new run: rebuild the census from this popX
for v in ("area", "psu", "region"):           # Stata stores them as float
    pop0[v] = pop0[v].astype(int)
a = pop0["area"].to_numpy()
pidx = ((pop0["area"] - 1) * 15 + pop0["psu"] - 1).to_numpy()
pop0["HID"] = (pop0["region"].astype(str) + np.where(pop0["area"] < 10, "0", "") + pop0["area"].astype(str)).astype(float)
print(f"sae seed: {'3498743 in every population' if FIXED else '3498743 + z - 1'}")
print(f"populations {ZFROM}-{ZTO} of {NSIM}, mcrep({MCREP}) bsrep({BSREP}); lines: {np.round(thelines, 4).tolist()}")
for z in range(1, ZTO + 1):
    eta_a = rng.normal(0, sig_area, a.max())[a - 1]
    eta_p = rng.normal(0, sig_psu, pidx.max() + 1)[pidx]
    eps = rng.normal(0, sig_eps, len(pop0))
    eps_s = rng.normal(0, sig_eps, len(pop0))
    if z < ZFROM or z in done:
        continue
    pop = pop0.copy()
    pop["Y"] = pop["XB"] + eta_a + eta_p + eps
    pop["Y_s"] = np.where(pop["selected"] == 1, pop["XB"] + eta_a + eta_p + eps_s, np.nan)
    true = pd.DataFrame({"Unit": np.sort(pop["HID"].unique())})
    g = pop.groupby("HID")
    for ll in thelines:
        true["pov_" + pline_name(ll)] = g["Y"].apply(lambda y: np.mean(y < np.log(ll))).to_numpy()
    true["true_Mean"] = g["Y"].apply(lambda y: np.mean(np.exp(y))).to_numpy()
    if not Path(census).exists():
        wbsae.data_import(pop, X + ["hhsize"], "HID", "hhid", census, verbose=False)
    svy = pop.loc[pop["selected"] == 1]
    r = wbsae.sim_h3(svy, "Y_s", X, "HID", mcrep=MCREP, bsrep=BSREP, matin=census, indicators="mean fgt0",
                     aggids=[0], pwcensus="hhsize", uniqid="hhid", plines=thelines, benchmarklevel=4,
                     bmindicator="mean fgt0", wbm="hhsize", lny=True,
                     seed=3498743 if FIXED else 3498743 + z - 1)
    out = r.estimates.copy()
    out["sim"] = z
    out["saeseed"] = 3498743 if FIXED else 3498743 + z - 1
    out = out.merge(true, on="Unit", how="left")
    out.to_csv(resfile, mode="a", header=not resfile.exists(), index=False, float_format="%.10g")
    print(f"done with sim {z}  (avg fgt0 at median line = {out['avg_fgt0' + pline_name(thelines[9])].mean():.4f}, "
          f"true = {out['pov_' + pline_name(thelines[9])].mean():.4f})", flush=True)
log.close()
