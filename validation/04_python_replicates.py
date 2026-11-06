"""Stage 3a - Monte Carlo reference distribution: re-run each `sae sim` with K different seeds.

The spread across seeds is the noise you should expect between ANY two correct implementations
(Stata, R, Python) that use different random-number generators. 05_sim_consistency.py uses it.
Resumable: finished seeds are skipped.   Usage: python 04_python_replicates.py [K] [steps]
Runtime (one core): ELL ~0.2 s, H3 ~10 s, REML ~20 s per seed with mcrep=bsrep=100.
"""
import contextlib
import io
import sys
import time

import pandas as pd

from _common import SAEDATA, WORK  # noqa: E402  (sets sys.path)
import wbsae  # noqa: E402

K = int(sys.argv[1]) if len(sys.argv) > 1 else 25
REPS = WORK / "reps"
REPS.mkdir(exist_ok=True)
s0 = pd.read_stata(SAEDATA / "survey.dta", convert_categoricals=False)
cen = str(WORK / "census_reps.wbsae")
wbsae.data_import(str(SAEDATA / "census.dta"), ["x1", "x2", "hhsize", "pvar"], "HID", "hhid", cen, verbose=False)
X = ["x1", "x2"]
p25, p75 = wbsae.stata_pctile(s0["E_Y"], 25), wbsae.stata_pctile(s0["E_Y"], 75)
w25, w75 = wbsae.stata_pctile(s0["E_Y"], 25, s0["hhweight"]), wbsae.stata_pctile(s0["E_Y"], 75, s0["hhweight"])
C = dict(pwcensus="hhsize", uniqid="hhid", indicators="fgt0", matin=cen)
# same commands and options as the do-files (see Python/stata_tests/do)
CFG = {
    "2e_sim_ell_normal": lambda s, sd: wbsae.sim_ell(s, "Y", X, "HID", weights="hhweight", eta="normal",
        epsilon="normal", lny=True, plinevar="pvar", rep=100, aggids=[0], seed=sd, **C),
    "2f_sim_ell_nonnormal": lambda s, sd: wbsae.sim_ell(s, "Y", X, "HID", weights="hhweight", eta="nonnormal",
        epsilon="nonnormal", lny=True, plines=[p25, p75], rep=100, aggids=[0, 5], seed=sd, **C),
    "3f_sim_h3_lny": lambda s, sd: wbsae.sim_h3(s, "Y", X, "HID", lny=True, plinevar="pvar", mcrep=100,
        bsrep=100, aggids=[0], seed=sd, **C),
    "3g_sim_h3_lnskew_w": lambda s, sd: wbsae.sim_h3(s, "E_Y", X, "HID", weights="hhweight", zvar=["x2"],
        lnskew_w=True, plinevar="pvar", mcrep=100, bsrep=100, aggids=[0], seed=sd, **C),
    "3h_sim_h3_bcox": lambda s, sd: wbsae.sim_h3(s, "E_Y", X, "HID", weights="hhweight", zvar=["x2"], bcox=True,
        plinevar="pvar", mcrep=100, bsrep=100, aggids=[0], seed=sd, **C),
    "4b_sim_reml_appendsvy": lambda s, sd: wbsae.sim_reml(s, "Y", X, "HID", lny=True, plines=[w25, w75],
        mcrep=100, bsrep=100, aggids=[0], appendsvy=True, seed=sd, **C),
    "4c_sim_reml_lnskew": lambda s, sd: wbsae.sim_reml(s, "E_Y", X, "HID", lnskew=True, plines=[w25, w75],
        mcrep=100, bsrep=100, aggids=[0], seed=sd, **C),
    "5b_sim_reml2_lny": lambda s, sd: wbsae.sim_reml2(s, "Y", X, "HID", 2, lny=True, plinevar="pvar",
        mcrep=100, bsrep=100, aggids=[0, 2], seed=sd, **C),
    "5c_sim_reml2_lnskew": lambda s, sd: wbsae.sim_reml2(s, "E_Y", X, "HID", 2, lnskew=True, plines=[w25, w75],
        mcrep=100, bsrep=100, aggids=[0, 2], seed=sd, **C),
}
steps = sys.argv[2].split(",") if len(sys.argv) > 2 else list(CFG)
for name in steps:
    out = REPS / f"{name}.csv"
    done = set(pd.read_csv(out).seed.unique()) if out.exists() else set()
    for k in range(K):
        sd = 1000 + k
        if sd in done:
            continue
        t = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            r = CFG[name](s0.copy(), sd)
        e = r.estimates.copy()
        e["seed"] = sd
        e.to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"{name} seed {sd}: {time.time() - t:.1f}s", flush=True)
