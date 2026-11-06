"""Stage 1b - transformed models with Stata's lambda / k pinned.

Stata's bcskew0 / lnskew0 stop iterating when |skewness| < 0.001 while wbsae solves the root
exactly, so lambda (bcox) and k (lnskew) differ in the 4th-5th digit and everything downstream
moves with them. Here the Python port is re-run with Stata's own value, which shows whether the
transform parameter is the ONLY source of the model-stage difference.

Stata prints lambda/k with 7 digits, so the script also runs lambda +/- half a displayed digit:
Stata's values should lie between the two bracketing runs. For an exact check, export r(lambda)
/ r(gamma) at full precision from Stata (see stata/export_validation_fixtures.do) and pass it with
--bcox-lambda / --lnskew-k.
"""
import argparse
import contextlib
import io

import numpy as np
import pandas as pd

from _common import RESULTS, SAEDATA, SCALAR_MAP, WORK, display_tol, stata_logs  # noqa: E402  (sets sys.path)
import wbsae  # noqa: E402
import wbsae.transforms as T  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--bcox-lambda", type=str, default=None)
ap.add_argument("--lnskew-k", type=str, default=None)
args = ap.parse_args()

logs = stata_logs()
s0 = pd.read_stata(SAEDATA / "survey.dta", convert_categoricals=False)
cen = str(WORK / "census.wbsae")
wbsae.data_import(str(SAEDATA / "census.dta"), ["x1", "x2", "hhsize", "pvar"], "HID", "hhid", cen, verbose=False)


def pin(bc_lam=None, ln_k=None):
    if bc_lam is not None:
        T.bcskew0 = lambda x, weights=None: T.BCResult(T.boxcox(np.asarray(x, float), bc_lam), bc_lam, np.nan)
    if ln_k is not None:
        T.lnskew0 = lambda x, weights=None: T.LnSkewResult(np.log(np.asarray(x, float) - ln_k), ln_k, 1, np.nan)


C = dict(pwcensus="hhsize", uniqid="hhid", indicators="fgt0", matin=cen, plinevar="pvar", aggids=[0], mcrep=1, bsrep=0)
cases = [("3h", "3.model_fit_H3EB_example_8", "bcox", args.bcox_lambda),
         ("3g", "3.model_fit_H3EB_example_7", "lnskew_w", args.lnskew_k)]
rows = []
for step, log, opt, full in cases:
    st = logs[log]
    shown = st["transform"]["value"]
    h = display_tol(shown)
    values = {"stata_value": float(full or shown)}
    if full is None:
        values.update(lower=float(shown) - h, upper=float(shown) + h)
    for lab, val in values.items():
        pin(bc_lam=val if opt == "bcox" else None, ln_k=val if opt == "lnskew_w" else None)
        with contextlib.redirect_stdout(io.StringIO()):
            r = wbsae.sim_h3(s0.copy(), "E_Y", ["x1", "x2"], "HID", weights="hhweight", zvar=["x2"], seed=1,
                             **{opt: True}, **C)
        sc = r.model.scalars()
        for e in st["coef"]:
            t = r.model.coef_table(e["model"])
            rows.append(dict(step=step, run=lab, param=val, item=f"{e['model']} {e['term']} coef",
                             stata=float(e["coef"]), port=t.loc[e["term"], "coef"], tol=display_tol(e["coef"])))
            rows.append(dict(step=step, run=lab, param=val, item=f"{e['model']} {e['term']} se",
                             stata=float(e["se"]), port=t.loc[e["term"], "std_err"], tol=display_tol(e["se"])))
        for k, v in st["scalars"].items():
            if k in SCALAR_MAP and SCALAR_MAP[k] in sc:
                rows.append(dict(step=step, run=lab, param=val, item=SCALAR_MAP[k], stata=float(v),
                                 port=sc[SCALAR_MAP[k]], tol=display_tol(v)))
# REML with lnskew (4c one-fold, 5c two-fold): coefficients and sd of random effects
w25 = wbsae.stata_pctile(s0["E_Y"], 25, s0["hhweight"])
w75 = wbsae.stata_pctile(s0["E_Y"], 75, s0["hhweight"])
CR = dict(pwcensus="hhsize", uniqid="hhid", indicators="fgt0", matin=cen, plines=[w25, w75], mcrep=1, bsrep=0)
for step, log in (("4c", "4.model_fit_remlEB_example_4"), ("5c", "5.model_fit_reml2EB_example_3")):
    st = logs[log]
    shown = (st["transform"] or logs["4.model_fit_remlEB_example_4"]["transform"])["value"]
    h = display_tol(shown)
    values = {"stata_value": float(args.lnskew_k or shown)}
    if args.lnskew_k is None:
        values.update(lower=float(shown) - h, upper=float(shown) + h)
    for lab, val in values.items():
        pin(ln_k=val)
        with contextlib.redirect_stdout(io.StringIO()):
            if step == "4c":
                r = wbsae.sim_reml(s0.copy(), "E_Y", ["x1", "x2"], "HID", lnskew=True, aggids=[0], seed=1, **CR)
                names = ["var(area)", "var(Residual)"]
            else:
                r = wbsae.sim_reml2(s0.copy(), "E_Y", ["x1", "x2"], "HID", 2, lnskew=True, aggids=[0, 2], seed=1, **CR)
                names = ["var(area)", "var(subarea)", "var(Residual)"]
        t = r.model.coef_table()
        vc = r.model.variance_components()
        for e in st["coef"]:
            if e["model"] == "re":
                nm = names[int(e["term"].split("#")[1])]
                rows.append(dict(step=step, run=lab, param=val, item=f"sd of {nm}", stata=float(e["coef"]),
                                 port=float(np.sqrt(vc[nm])), tol=display_tol(e["coef"])))
            else:
                rows.append(dict(step=step, run=lab, param=val, item=f"reml {e['term']} coef", stata=float(e["coef"]),
                                 port=t.loc[e["term"], "coef"], tol=display_tol(e["coef"])))
                rows.append(dict(step=step, run=lab, param=val, item=f"reml {e['term']} se", stata=float(e["se"]),
                                 port=t.loc[e["term"], "std_err"], tol=display_tol(e["se"])))
d = pd.DataFrame(rows)
d["match"] = (d.port - d.stata).abs() <= d.tol * 1.01
# bracket test: is Stata's value between the lower/upper runs?
w = d.pivot_table(index=["step", "item", "stata", "tol"], columns="run", values="port").reset_index()
if {"lower", "upper"} <= set(w.columns):
    lo, hi = np.minimum(w.lower, w.upper), np.maximum(w.lower, w.upper)
    w["bracketed"] = (w.stata >= lo - w.tol) & (w.stata <= hi + w.tol)
d.to_csv(RESULTS / "02_pinned_transform.csv", index=False)
w.to_csv(RESULTS / "02_pinned_transform_bracket.csv", index=False)
print(d[d.run == "stata_value"].groupby("step").match.agg(["size", "sum"]).rename(columns={"size": "values", "sum": "match"}))
if "bracketed" in w:
    print("\nStata value bracketed by lambda/k +/- half displayed digit:")
    print(w.groupby("step").bracketed.agg(["size", "sum"]).rename(columns={"size": "values", "sum": "bracketed"}))
