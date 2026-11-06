"""Python port of 5.model_fit_reml2EB_example.do (REML two-fold CensusEB)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _common import Log, import_census, model_out, save, show, survey, wbsae  # noqa: E402

log = Log("5_model_fit_reml2EB_example")
X = ["x1", "x2"]

print("\n*** sae model reml2 Y x1 x2, subarea(HID) area(2)")
model_out(wbsae.model_reml2(survey(), "Y", X, "HID", 2), "5a_model_reml2")

cen = import_census()
d = survey()
pline25 = wbsae.stata_pctile(d["E_Y"], 25, d["hhweight"])
pline75 = wbsae.stata_pctile(d["E_Y"], 75, d["hhweight"])
print(f"pline25 = {pline25:.6f}  pline75 = {pline75:.6f}")

print("\n*** sae sim reml2 Y x1 x2, subarea(HID) area(2) lny plinevar(pvar) mcrep(100) bsrep(100) aggids(0 2)")
r = wbsae.sim_reml2(d, "Y", X, "HID", 2, lny=True, uniqid="hhid", pwcensus="hhsize", plinevar="pvar",
                    mcrep=100, bsrep=100, indicators="fgt0", aggids=[0, 2], matin=cen, seed=12345)
show(r.estimates)
save(r.estimates, "5b_sim_reml2_lny")

print("\n*** sae sim reml2 E_Y x1 x2, subarea(HID) area(2) lnskew pline(p25 p75) mcrep(100) bsrep(100) aggids(0 2)")
r = wbsae.sim_reml2(d, "E_Y", X, "HID", 2, lnskew=True, uniqid="hhid", pwcensus="hhsize",
                    plines=[pline25, pline75], mcrep=100, bsrep=100, indicators="fgt0", aggids=[0, 2],
                    matin=cen, seed=12345)
print(f"lnskew0 gamma = {r.transform.lam:.6f}")
model_out(r.model, "5c_sim_reml2_lnskew_model")
show(r.estimates)
save(r.estimates, "5c_sim_reml2_lnskew")
log.close()
