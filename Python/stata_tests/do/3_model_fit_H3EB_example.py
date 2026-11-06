"""Python port of 3.model_fit_H3EB_example.do (H3 model fitting, inverters, H3 CensusEB)."""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd  # noqa: E402

from _common import Log, import_census, model_out, save, show, survey, wbsae  # noqa: E402

log = Log("3_model_fit_H3EB_example")
X = ["x1", "x2"]

print("\n*** sae model h3 Y x1 x2, area(HID)")
model_out(wbsae.model_h3(survey(), "Y", X, "HID"), "3a_model_h3")

print("\n*** sae model h3 Y x1 x2, area(HID) zvar(x1) alfatest(alpha)")
d = survey()
m = wbsae.model_h3(d, "Y", X, "HID", zvar=["x1"], alfatest="alpha")
model_out(m, "3b_model_h3_alfatest")
save(d[["hhid", "HID"]].join(m.alfatest), "3b_alfatest_vars")

print("\n*** sae model h3 Y x1 x2, area(HID) yhat(x1)")
model_out(wbsae.model_h3(survey(), "Y", X, "HID", yhat=["x1"]), "3c_model_h3_yhat")
print("\n*** sae model h3 Y x1 x2, area(HID) yhat2(x1)")
model_out(wbsae.model_h3(survey(), "Y", X, "HID", yhat2=["x1"]), "3d_model_h3_yhat2")

print("\n*** inverters: 100 x sae model h3 ... method(...)")
d = survey()
rows = []
for k, inv in enumerate(["invsym", "cholinv", "cholinv_la", "luinv", "luinv_la"], 1):
    t0 = time.time()
    for _ in range(100):
        mm = wbsae.model_h3(d, "Y", X, "HID", method=inv)
    rows.append(dict(timer=k, method=inv, seconds=time.time() - t0, b_x1=mm.b_gls["x1"],
                     sigma_eta2=mm.fit.sigma_eta2))
tim = pd.DataFrame(rows)
print(tim.to_string(index=False))
save(tim, "3e_inverter_timer")

print("\n*** sae sim h3 Y x1 x2, area(HID) lny plinevar(pvar) mcrep(100) bsrep(100) indicators(fgt0) aggids(0)")
cen = import_census()
r = wbsae.sim_h3(survey(), "Y", X, "HID", lny=True, uniqid="hhid", pwcensus="hhsize", plinevar="pvar",
                 mcrep=100, bsrep=100, indicators="fgt0", aggids=[0], matin=cen, seed=3498743)
show(r.estimates)
save(r.estimates, "3f_sim_h3_lny")

print("\n*** sae sim h3 E_Y x1 x2 [aw=hhweight], zvar(x2) lnskew_w ... mcrep(100) bsrep(100)")
r = wbsae.sim_h3(survey(), "E_Y", X, "HID", weights="hhweight", zvar=["x2"], lnskew_w=True, uniqid="hhid",
                 pwcensus="hhsize", plinevar="pvar", mcrep=100, bsrep=100, indicators="fgt0", aggids=[0],
                 matin=cen, seed=3498743)
print(f"lnskew0w gamma = {r.transform.lam:.6f}")
model_out(r.model, "3g_sim_h3_lnskew_w_model")
show(r.estimates)
save(r.estimates, "3g_sim_h3_lnskew_w")

print("\n*** sae sim h3 E_Y x1 x2 [aw=hhweight], zvar(x2) bcox ... mcrep(100) bsrep(100)")
r = wbsae.sim_h3(survey(), "E_Y", X, "HID", weights="hhweight", zvar=["x2"], bcox=True, uniqid="hhid",
                 pwcensus="hhsize", plinevar="pvar", mcrep=100, bsrep=100, indicators="fgt0", aggids=[0],
                 matin=cen, seed=3498743)
print(f"bcskew0 lambda = {r.transform.lam:.6f}")
model_out(r.model, "3h_sim_h3_bcox_model")
show(r.estimates)
save(r.estimates, "3h_sim_h3_bcox")
log.close()
