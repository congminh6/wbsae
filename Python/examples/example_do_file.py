"""Python version of "Sae example do file.do" from the Stata package.

Builds the two-fold synthetic population, imports the census, fits H3 models and
runs H3-CensusEB, REML EB (with appendsvy) and two-fold REML EB with bootstrap MSE.
Run from the Python folder:  python examples/example_do_file.py
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import numpy as np  # noqa: E402

import wbsae  # noqa: E402
from wbsae.simdata import make_population, make_survey  # noqa: E402

# ---- simulated data set (set seed 734137; 20,000 obs; areas of 500, PSUs of 50) ----
pop = make_population(n_obs=20000, area_size=500, psu_size=50, sigma_eta=0.15, sigma_psu=0.07,
                      sigma_eps=0.25, seed=734137)
povline = float(np.quantile(pop["E_Y"], 0.25))
survey = make_survey(pop, frac=0.2, by="HID", seed=1)          # sample 20, by(HID)

# ---- sae data import ----
census = os.path.join(tempfile.mkdtemp(), "censo.wbsae")
wbsae.data_import(pop, ["x1", "x2", "uno", "hhsize", "pvar", "weights"], area="HID", uniqid="hhid", dataout=census)

# ---- sae model h3 Y x1 x2, area(dom) / area(HID) ----
B = np.vstack([wbsae.model_h3(survey, "Y", ["x1", "x2"], "dom").b_gls.values,
               wbsae.model_h3(survey, "Y", ["x1", "x2"], "HID").b_gls.values])
print("GLS coefficients by area level:\n", B)

# ---- sae sim h3 ... yhat(uno) lny s2s_spec ----
h3 = wbsae.sim_h3(survey, "Y", ["x1", "x2"], "HID", yhat=["uno"], mcrep=5, bsrep=2, matin=census,
                  indicators=["fgt0", "gini", "ge0", "ge1", "ge2"], aggids=[9, 8, 7, 6, 5, 4, 3, 2, 1, 0],
                  pwcensus="hhsize", uniqid="hhid", plinevar="pvar", lny=True, s2s_spec=True, method="luinv_la")
print(h3.estimates.head())

# ---- sae sim reml ... appendsvy ----
eb = wbsae.sim_reml(survey, "Y", ["x1", "x2"], "HID", mcrep=50, bsrep=10, matin=census,
                    indicators=["fgt0", "fgt1"], aggids=[2, 0], pwcensus="hhsize", uniqid="hhid",
                    plines=[povline], lny=True, appendsvy=True)
print(eb.estimates.head())

# ---- sae sim reml2 ... area(2) subarea(HID) ----
eb2 = wbsae.sim_reml2(survey, "Y", ["x1", "x2"], "HID", 2, mcrep=50, bsrep=10, matin=census,
                      indicators=["fgt0", "fgt1"], aggids=[2, 0], pwcensus="hhsize", uniqid="hhid",
                      plinevar="pvar", lny=True)
print(eb2.estimates.head())
