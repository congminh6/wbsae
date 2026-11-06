"""Builds the R <-> Python parity fixture used by both test suites.

Run from the Python folder:  python tests/fixtures/make_fixtures.py
Produces survey.csv, census.wbsae, ydump.wbsae and expected.json in this folder.

The DATA come from Stata (tests/fixtures/stata, written by Stata/fixtures/make_test_fixtures.do);
this script only adds the port's own deterministic results, written by Python, so the R suite
can check R == Python to ~1e-9 and that each package reads the other's files. Agreement with
Stata itself is tested separately in test_stata_exact.py / test-stata-exact.R."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import wbsae  # noqa: E402
from wbsae._io import SaeWriter  # noqa: E402
import pandas as pd  # noqa: E402
from wbsae.transforms import bcskew0, lnskew0  # noqa: E402

STATA = os.path.normpath(os.path.join(HERE, "..", "..", "..", "fixtures", "stata"))  # repo root: run before sync
pop = pd.read_stata(os.path.join(STATA, "pop_small.dta"), convert_categoricals=False)
svy = pd.read_stata(os.path.join(STATA, "svy_small.dta"), convert_categoricals=False)
aux = pd.read_stata(os.path.join(STATA, "auxvec.dta"), convert_categoricals=False)
svy.to_csv(os.path.join(HERE, "survey.csv"), index=False, float_format="%.17g")
wbsae.data_import(pop, ["x1", "x2", "z1", "hhsize", "pvar"], "HID", "hhid", os.path.join(HERE, "census.wbsae"),
                  verbose=False)

# ydump: 600 households, 4 simulated vectors, all values taken from Stata's auxvec.dta
n = 600
area = np.repeat(np.arange(1, 13), 50) + 1000.0
cols = ["_ByID", "_ID", "_WEIGHT", "_YHAT1", "_YHAT2", "_YHAT3", "_YHAT4", "pl", "cat"]
a = aux.iloc[:n * 4]
vals = {"_ByID": np.ones(n), "_ID": area, "_WEIGHT": 1 + 3 * aux["unif"].to_numpy()[:n], "pl": np.full(n, 9.0),
        "cat": 1 + np.floor(3 * aux["unif"].to_numpy()[n:2 * n])}
for k in range(1, 5):
    vals[f"_YHAT{k}"] = a["lnorm_c"].to_numpy()[(k - 1) * n:k * n]
with SaeWriter(os.path.join(HERE, "ydump.wbsae"), n, cols, kind="ydump", meta={"nsim": 4}) as w:
    for c in cols:
        w.write(vals[c])

exp = {}
X = ["x1", "x2"]
m = wbsae.model_h3(svy, "Y", X, "HID", weights="w", zvar=["z1"], yhat=["x1"], yhat2=["x2"])
exp["h3"] = dict(b_gls=m.fit.b_gls.tolist(), V_gls=m.fit.V_gls.ravel().tolist(), b_ols=m.fit.ols.b.tolist(),
                 V_ols=m.fit.ols.V.ravel().tolist(), b_alpha=m.fit.alpha.b.tolist(),
                 V_alpha=m.fit.alpha.V.ravel().tolist(), s2u=m.fit.sigma_eta2, s2e=m.fit.sigma_eps2,
                 maxA=m.fit.maxA, varr=m.fit.varr, loc=m.fit.loc.ravel().tolist(), r2=m.fit.ols.r2,
                 F=m.fit.ols.F, sige2_head=m.fit.sige2[:10].tolist())
e = wbsae.model_ell(svy, "Y", X, "HID", weights="w", zvar=["z1"])
exp["ell"] = dict(b_gls=e.fit.b_gls.tolist(), V_gls=e.fit.V_gls.ravel().tolist(), s2u=e.fit.sigma_eta2,
                  var_s2u=e.fit.var_sigma_eta2, b_alpha=e.fit.alpha.b.tolist(), s2e=e.fit.sigma_eps2)
for v in ("none", "robust", "cluster", "ell"):
    mm = wbsae.model_h3(svy, "Y", X, "HID", weights="w", vce=v)
    exp["vce_" + v] = mm.fit.ols.V.ravel().tolist()
exp["h3_noebest_loc"] = wbsae.model_h3(svy, "Y", X, "HID", ebest=False).fit.loc.ravel().tolist()
r = wbsae.model_reml(svy, "Y", X, "HID")
exp["reml"] = dict(beta=r.fit.beta.tolist(), s2u=r.fit.sigma2_u, s2e=r.fit.sigma2_e, ll=r.fit.loglik)
r2m = wbsae.model_reml2(svy, "Y", X, "HID", 2)
exp["reml2"] = dict(beta=r2m.fit.beta.tolist(), s1=r2m.fit.sigma2_u, s2=r2m.fit.sigma2_u2, se=r2m.fit.sigma2_e,
                    ll=r2m.fit.loglik)
b = bcskew0(svy["E_Y"].to_numpy())
l = lnskew0(svy["E_Y"].to_numpy())
lw = lnskew0(svy["E_Y"].to_numpy(), svy["w"].to_numpy())
exp["transforms"] = dict(bc_lambda=b.lam, ln_gamma=l.gamma, lnw_gamma=lw.gamma)
pi = wbsae.proc_indicators(os.path.join(HERE, "ydump.wbsae"), aggids=[0, 1, 4], indicators="fgt0 fgt1 fgt2 ge0 ge1 ge2 gini",
                           plines=[9.0])
exp["proc_ind"] = {c: pi[c].tolist() for c in pi.columns}
ps = wbsae.proc_stats(os.path.join(HERE, "ydump.wbsae"), aggids=[0, 4], plinevar="pl", catvar="cat", contvar="_WEIGHT")
exp["proc_stats"] = {c: [None if np.isnan(v) else v for v in ps[c].tolist()] for c in ps.columns}
with open(os.path.join(HERE, "expected.json"), "w") as fh:
    json.dump(exp, fh, indent=1)
print("fixtures written to", HERE)
