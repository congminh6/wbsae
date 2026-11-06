"""Stage 2 - simulation logic, R vs Python with IDENTICAL random numbers.

R (Mersenne-Twister) and numpy (PCG64) produce different draws, so their simulated estimates can
only agree statistically. To check the simulation code itself, this script writes one stream of
standard normals (work/common_z.bin) and uniforms (work/common_u.bin), replaces numpy's generator
inside wbsae with a reader of that stream, and runs every `sae sim` of the do-files with small
mcrep/bsrep. 03_common_draws.R does the same in R by overriding stats::rnorm / stats::rgamma.
03_compare_common_draws.py then compares the two outputs: they should agree to ~1e-10
(REML runs ~1e-6, the REML optimiser tolerance).

Conventions aligned for the test (not bugs): numpy fills the (rep x k) beta-draw matrix by row,
R's matrix(rnorm(n*k), n, k) by column; gamma draws are taken as qgamma(u) in both.

Usage:  python 03_common_draws.py [steps]      (default: all;  steps e.g. 3f,4b)
"""
import contextlib
import io
import sys

import numpy as np
import pandas as pd
import scipy.stats as st

from _common import SAEDATA, WORK  # noqa: E402  (sets sys.path)

ZFILE, UFILE = WORK / "common_z.bin", WORK / "common_u.bin"
if not ZFILE.exists():
    g = np.random.default_rng(20261023)
    g.standard_normal(6_000_000).astype("<f8").tofile(ZFILE)
    g.uniform(size=1000).astype("<f8").tofile(UFILE)
Z = np.fromfile(ZFILE, "<f8")
U = np.fromfile(UFILE, "<f8")


class CommonStream:
    """Drop-in for numpy.random.Generator that reads the shared stream (normal / gamma only)."""

    def __init__(self, *a, **k):
        self.i = self.j = 0

    def _take(self, n):
        out = Z[self.i:self.i + n]
        self.i += n
        if out.size != n:
            raise RuntimeError("common stream exhausted: lower mcrep/bsrep")
        return out

    def normal(self, loc=0.0, scale=1.0, size=None):
        loc, scale = np.asarray(loc, float), np.asarray(scale, float)
        shape = size if size is not None else np.broadcast(loc, scale).shape
        shape = (int(shape),) if np.isscalar(shape) else tuple(shape)
        n = int(np.prod(shape)) if shape else 1
        return loc + scale * self._take(n).reshape(shape)

    def standard_normal(self, size):
        n, k = size
        return self._take(n * k).reshape((n, k), order="F")

    def gamma(self, shape, scale, size):
        u = U[self.j:self.j + size]
        self.j += size
        return st.gamma.ppf(u, shape) * scale

    def integers(self, *a, **k):
        raise NotImplementedError("non-normal (resampling) draws are not part of the common-stream test")


np.random.default_rng = CommonStream
import wbsae  # noqa: E402

s0 = pd.read_stata(SAEDATA / "survey.dta", convert_categoricals=False)
cen = str(WORK / "census_py.wbsae")
wbsae.data_import(str(SAEDATA / "census.dta"), ["x1", "x2", "hhsize", "pvar"], "HID", "hhid", cen, verbose=False)
X = ["x1", "x2"]
w25 = wbsae.stata_pctile(s0["E_Y"], 25, s0["hhweight"])
w75 = wbsae.stata_pctile(s0["E_Y"], 75, s0["hhweight"])
C = dict(pwcensus="hhsize", uniqid="hhid", indicators="fgt0", matin=cen, seed=1)
MC, BS = 20, 5
CFG = {
    "2e": lambda s: wbsae.sim_ell(s, "Y", X, "HID", weights="hhweight", eta="normal", epsilon="normal", lny=True,
                                  plinevar="pvar", rep=50, aggids=[0], **C),
    "3f": lambda s: wbsae.sim_h3(s, "Y", X, "HID", lny=True, plinevar="pvar", mcrep=MC, bsrep=BS, aggids=[0], **C),
    "3g": lambda s: wbsae.sim_h3(s, "E_Y", X, "HID", weights="hhweight", zvar=["x2"], lnskew_w=True, plinevar="pvar",
                                 mcrep=MC, bsrep=BS, aggids=[0], **C),
    "3h": lambda s: wbsae.sim_h3(s, "E_Y", X, "HID", weights="hhweight", zvar=["x2"], bcox=True, plinevar="pvar",
                                 mcrep=MC, bsrep=BS, aggids=[0], **C),
    "4b": lambda s: wbsae.sim_reml(s, "Y", X, "HID", lny=True, plines=[w25, w75], mcrep=MC, bsrep=BS, aggids=[0],
                                   appendsvy=True, **C),
    "4c": lambda s: wbsae.sim_reml(s, "E_Y", X, "HID", lnskew=True, plines=[w25, w75], mcrep=MC, bsrep=BS,
                                   aggids=[0], **C),
    "5b": lambda s: wbsae.sim_reml2(s, "Y", X, "HID", 2, lny=True, plinevar="pvar", mcrep=MC, bsrep=BS,
                                    aggids=[0, 2], **C),
    "5c": lambda s: wbsae.sim_reml2(s, "E_Y", X, "HID", 2, lnskew=True, plines=[w25, w75], mcrep=MC, bsrep=BS,
                                    aggids=[0, 2], **C),
}
steps = sys.argv[1].split(",") if len(sys.argv) > 1 else list(CFG)
for k in steps:
    with contextlib.redirect_stdout(io.StringIO()):
        r = CFG[k](s0.copy())
    r.estimates.to_csv(WORK / f"common_py_{k}.csv", index=False, float_format="%.17g")
    print(k, "done")
