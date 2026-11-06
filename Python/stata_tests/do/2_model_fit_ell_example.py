"""Python port of 2.model_fit_ell_example.do (ELL model fitting and simulation)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _common import TMP, Log, import_census, model_out, save, show, survey, wbsae  # noqa: E402

log = Log("2_model_fit_ell_example")
X = ["x1", "x2"]

print("\n*** sae model ell Y x1 x2, area(HID)")
model_out(wbsae.model_ell(survey(), "Y", X, "HID"), "2a_model_ell")

print("\n*** sae model ell Y x1 x2, area(HID) zvar(x1) alfatest(het)")
d = survey()
m = wbsae.model_ell(d, "Y", X, "HID", zvar=["x1"], alfatest="het")
model_out(m, "2b_model_ell_alfatest")
d = d.join(m.alfatest)
save(d[["hhid", "HID", "het_alfa", "het_xb"]], "2b_alfatest_vars")
show(d[["het_alfa", "het_xb"]])

print("\n*** sae model ell Y x1 x2, area(HID) yhat(x1)")
model_out(wbsae.model_ell(survey(), "Y", X, "HID", yhat=["x1"]), "2c_model_ell_yhat")

print("\n*** sae model ell Y x1 x2, area(HID) yhat2(x1)")
model_out(wbsae.model_ell(survey(), "Y", X, "HID", yhat2=["x1"]), "2d_model_ell_yhat2")

print("\n*** sae data import ... ; sae sim ell Y x1 x2 [aw=hhweight], eta(normal) eps(normal) lny "
      "plinevar(pvar) rep(100) indicators(fgt0) aggids(0)")
cen = import_census()
r = wbsae.sim_ell(survey(), "Y", X, "HID", weights="hhweight", eta="normal", epsilon="normal", lny=True,
                  uniqid="hhid", pwcensus="hhsize", plinevar="pvar", rep=100, indicators="fgt0", aggids=[0],
                  matin=cen, seed=123456789)
model_out(r.model, "2e_sim_ell_model")
show(r.estimates)
save(r.estimates, "2e_sim_ell_normal")

print("\n*** sae sim ell ... eta(nonnormal) eps(nonnormal) pline(p25 p75) aggids(0 5) allmata ydump()")
d = survey()
pline25, pline75 = wbsae.stata_pctile(d["E_Y"], 25), wbsae.stata_pctile(d["E_Y"], 75)
print(f"pline25 = {pline25:.6f}  pline75 = {pline75:.6f}")
yd = str(TMP / "2f_thedump.wbsae")
r = wbsae.sim_ell(d, "Y", X, "HID", weights="hhweight", eta="nonnormal", epsilon="nonnormal", lny=True,
                  uniqid="hhid", pwcensus="hhsize", plines=[pline25, pline75], rep=100, indicators="fgt0",
                  aggids=[0, 5], matin=cen, allmata=True, ydump=yd, seed=123456789)
show(r.estimates)
save(r.estimates, "2f_sim_ell_nonnormal")
print("\n*** sae data export, matasource(thedump)")
ex = wbsae.data_export(yd)
print(ex.iloc[:5, :8].to_string())
print(f"exported ydump: {ex.shape[0]} rows x {ex.shape[1]} columns")
log.close()
