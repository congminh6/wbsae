"""Python port of 4.model_fit_remlEB_example.do (REML one-fold, EB and CensusEB)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _common import Log, import_census, model_out, save, show, survey, wbsae  # noqa: E402

log = Log("4_model_fit_remlEB_example")
X = ["x1", "x2"]

print("\n*** sae model reml Y x1 x2, area(HID)")
model_out(wbsae.model_reml(survey(), "Y", X, "HID"), "4a_model_reml")

cen = import_census()
d = survey()
pline25 = wbsae.stata_pctile(d["E_Y"], 25, d["hhweight"])     # sum E_Y [aw=hhweight], d
pline75 = wbsae.stata_pctile(d["E_Y"], 75, d["hhweight"])
print(f"pline25 = {pline25:.6f}  pline75 = {pline75:.6f}")

print("\n*** sae sim reml Y x1 x2, area(HID) lny pline(p25 p75) mcrep(100) bsrep(100) indicators(fgt0) "
      "aggids(0) appendsvy")
r = wbsae.sim_reml(d, "Y", X, "HID", lny=True, uniqid="hhid", pwcensus="hhsize", plines=[pline25, pline75],
                   mcrep=100, bsrep=100, indicators="fgt0", aggids=[0], matin=cen, appendsvy=True, seed=12345)
show(r.estimates)
save(r.estimates, "4b_sim_reml_appendsvy")

print("\n*** sae sim reml E_Y x1 x2, area(HID) lnskew pline(p25 p75) mcrep(100) bsrep(100) aggids(0)")
r = wbsae.sim_reml(d, "E_Y", X, "HID", lnskew=True, uniqid="hhid", pwcensus="hhsize",
                   plines=[pline25, pline75], mcrep=100, bsrep=100, indicators="fgt0", aggids=[0], matin=cen,
                   seed=12345)
print(f"lnskew0 gamma = {r.transform.lam:.6f}")
model_out(r.model, "4c_sim_reml_lnskew_model")
show(r.estimates)
save(r.estimates, "4c_sim_reml_lnskew")
log.close()
