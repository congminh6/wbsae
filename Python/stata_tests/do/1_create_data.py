"""Python port of 1.create_data.do (two-fold nested error population, survey = 20% by HID).

Writes survey_py.dta and census_py.dta to the results folder (never over Stata's data).  (numpy's random numbers differ from
Stata's, so this is the same design, not the same draws.  The other scripts use Stata's
survey.dta / census.dta from SAEDATA whenever they exist.)"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402

from _common import OUT, Log, wbsae  # noqa: E402

log = Log("1_create_data")
rng = np.random.default_rng(734137)                     # set seed 734137
numobs, areasize, psusize = 20000, 500, 50
sigmaeta, sigmapsu, sigmaeps = 0.15, 0.07, 0.25

n = np.arange(1, numobs + 1)
dom = (n - 1) // areasize + 1                           # egen group(dom)
psu = (n - 1) // psusize + 1
u1 = rng.normal(0, sigmaeta, dom.max())[dom - 1]
u2 = rng.normal(0, sigmapsu, psu.max())[psu - 1]
e = rng.normal(0, sigmaeps, numobs)
tdom = psu % 10                                         # real(substr(string(psu),-1,1))
tdom[tdom == 0] = 10
x1 = (rng.uniform(size=numobs) < (0.2 + 0.4 * dom / 40 + 0.4 * tdom / 10)).astype(np.int8)
x2 = (rng.uniform(size=numobs) < 0.2).astype(np.int8)
Y = 3 + 0.03 * x1 - 0.04 * x2 + u1 + u2 + e
import pandas as pd  # noqa: E402
df = pd.DataFrame(dict(dom=dom, u1=u1, u2=u2, e=e, tdom=tdom, x1=x1, x2=x2, Y=Y))
df["E_Y"] = np.exp(df["Y"])
povline = wbsae.stata_pctile(df["E_Y"], 25)             # sum E_Y, d ; r(p25)
df["HID"] = 100 * (100 + df["dom"]) + df["tdom"]
df["hhid"] = n
df["hhsize"] = 1
df["pvar"] = povline
df["uno"] = 1
print(f"count = {len(df)};  poverty line (p25 of E_Y) = {povline:.6f}")

# sample 20, by(HID)
parts = []
for _, g in df.sort_values("hhid").groupby("HID", sort=True):
    k = int(round(0.2 * len(g)))
    parts.append(g.iloc[np.sort(rng.choice(len(g), k, replace=False))])
svy = pd.concat(parts).sort_values(["HID", "hhid"]).reset_index(drop=True)
svy["hhweight"] = 1 / 4000
svy.to_stata(OUT / "survey_py.dta", write_index=False)
df.to_stata(OUT / "census_py.dta", write_index=False)
print(f"survey: {len(svy)} obs in {svy.HID.nunique()} HIDs; census: {len(df)} obs")
log.close()
