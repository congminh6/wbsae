"""Shared paths and helpers for the Stata vs R vs Python validation scripts.

Layout assumed (as in D:/Minh/sae_new):
    <root>/Stata/do/sae/survey.dta, census.dta          inputs (from 1.create_data.do)
    <root>/run_results/stata/do/*.log                    texdoc logs from Stata
    <root>/run_results/{python,r}/do/*.csv               outputs of the ported test scripts
    <root>/Python/wbsae                                  Python package
    <root>/validation                                    this folder
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

VAL = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("SAE_ROOT", VAL.parent))   # set SAE_ROOT to point elsewhere
SAEDATA = ROOT / "Stata" / "do" / "sae"
STATA_LOGS = ROOT / "run_results" / "stata" / "do"
PORT = {"python": ROOT / "run_results" / "python" / "do", "r": ROOT / "run_results" / "r" / "do"}
RESULTS = VAL / "results"
# Stata fixtures from stata/export_validation_fixtures.do: validation/stata if present, else $saedata
FIXTURES = VAL / "stata" if any((VAL / "stata").glob("stata_full_*.dta")) else SAEDATA
WORK = VAL / "work"
for d in (RESULTS, WORK):
    d.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "Python"))

# Stata texdoc log  <->  step prefix used by the ported scripts
MODEL_STEPS = {
    "2a": ("2.model_fit_ell_example_1", "2a_model_ell"),
    "2b": ("2.model_fit_ell_example_2", "2b_model_ell_alfatest"),
    "2c": ("2.model_fit_ell_example_3", "2c_model_ell_yhat"),
    "2d": ("2.model_fit_ell_example_4", "2d_model_ell_yhat2"),
    "2e": ("2.model_fit_ell_example_5", "2e_sim_ell_model"),
    "3a": ("3.model_fit_H3EB_example_1", "3a_model_h3"),
    "3b": ("3.model_fit_H3EB_example_2", "3b_model_h3_alfatest"),
    "3c": ("3.model_fit_H3EB_example_3", "3c_model_h3_yhat"),
    "3d": ("3.model_fit_H3EB_example_4", "3d_model_h3_yhat2"),
    "3g": ("3.model_fit_H3EB_example_7", "3g_sim_h3_lnskew_w_model"),
    "3h": ("3.model_fit_H3EB_example_8", "3h_sim_h3_bcox_model"),
    "4a": ("4.model_fit_remlEB_example_1", "4a_model_reml"),
    "4c": ("4.model_fit_remlEB_example_4", "4c_sim_reml_lnskew_model"),
    "5a": ("5.model_fit_reml2EB_example_1", "5a_model_reml2"),
    "5c": ("5.model_fit_reml2EB_example_3", "5c_sim_reml2_lnskew_model"),
}
SIM_STEPS = {
    "2e_sim_ell_normal": "2.model_fit_ell_example_5",
    "2f_sim_ell_nonnormal": "2.model_fit_ell_example_6",
    "3f_sim_h3_lny": "3.model_fit_H3EB_example_6",
    "3g_sim_h3_lnskew_w": "3.model_fit_H3EB_example_7",
    "3h_sim_h3_bcox": "3.model_fit_H3EB_example_8",
    "4b_sim_reml_appendsvy": "4.model_fit_remlEB_example_3",
    "4c_sim_reml_lnskew": "4.model_fit_remlEB_example_4",
    "5b_sim_reml2_lny": "5.model_fit_reml2EB_example_2",
    "5c_sim_reml2_lnskew": "5.model_fit_reml2EB_example_3",
}
SCALAR_MAP = {
    "beta:Root MSE": "rmse_beta", "beta:R-squared": "r2_beta", "beta:F-stat": "F_beta",
    "beta:Adjusted R-squared": "r2a_beta", "alpha:Root MSE": "rmse_alpha", "alpha:R-squared": "r2_alpha",
    "alpha:F-stat": "F_alpha", "alpha:Adjusted R-squared": "r2a_alpha", "param:Sigma ETA sq.": "eta_var",
    "param:Ratio of sigma eta sq over MSE": "eta_ratio", "param:Variance of epsilon": "eps_var",
    "param:Sampling variance of Sigma eta sq.": "var_eta_var",
}

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?"


def display_tol(s: str) -> float:
    """Half a unit in the last digit Stata displayed (e.g. '.0308546' -> 5e-8)."""
    s = s.lower()
    man, _, ex = s.partition("e")
    dec = len(man.split(".")[1]) if "." in man else 0
    return 0.5 * 10 ** (-dec) * (10 ** int(ex) if ex else 1)


def parse_stata_log(path: Path) -> dict:
    """Coefficient tables, e() scalars, transform parameter and `list` blocks from a texdoc log."""
    raw = path.read_text(encoding="latin-1").splitlines()
    L = []
    for line in raw:                      # join Stata's '> ' continuation lines
        if line.startswith("> ") and L:
            L[-1] += line[2:]
        else:
            L.append(line)
    res = {"coef": [], "scalars": {}, "lists": [], "transform": None}
    model = sec = None
    coef_re = re.compile(rf"^\s*([\w~()]+)\s*\|\s*({_NUM})\s+({_NUM})\s+({_NUM})\s+({_NUM})\s+({_NUM})\s+({_NUM})\s*$")
    i = 0
    while i < len(L):
        line = L[i]
        m = re.match(r"^(OLS|Alpha|GLS) model:", line)
        if m:
            model = m.group(1).lower()
        if "Mixed-effects REML regression" in line:
            model = "reml"
        if "Random-effects parameters" in line:
            model = "re"
        for key, name in (("Beta model diagnostics", "beta"), ("Alpha model diagnostics", "alpha"),
                          ("Model parameters", "param")):
            if line.startswith(key):
                sec = name
        m = coef_re.match(line)
        if m and model in ("ols", "alpha", "gls", "reml"):
            res["coef"].append(dict(model=model, term=m.group(1).replace("__000001", ""),
                                    coef=m.group(2), se=m.group(3)))
        m = re.match(rf"^\s*(sd\(\w+\))\s*\|\s*({_NUM})\s+({_NUM})", line)
        if m and model == "re":
            k = sum(1 for c in res["coef"] if c["model"] == "re")
            res["coef"].append(dict(model="re", term=f"{m.group(1)}#{k}", coef=m.group(2), se=m.group(3)))
        m = re.match(rf"^([A-Za-z][\w .\-]+?)\s+=\s+({_NUM})\s*$", line)
        if m:
            res["scalars"][f"{sec}:{m.group(1).strip()}"] = m.group(2)
        m = re.match(rf"^\s+(\S.*?)\s*\|\s*({_NUM})\s+\(not calculated\)\s+({_NUM})", line)
        if m:
            res["transform"] = dict(form=m.group(1), value=m.group(2), skewness=m.group(3))
        if re.match(r"^\s*\+-+\+\s*$", line):   # one `list` record
            rows, j = [], i + 1
            while j < len(L) and not re.match(r"^\s*\+-+\+\s*$", L[j]):
                if not re.match(r"^\s*\|-", L[j]):
                    rows.append([c.strip() for c in L[j].strip().strip("|").split("|")])
                j += 1
            rec = {}
            for h, v in zip(rows[0::2], rows[1::2]):
                for a, b in zip(h, v):
                    try:
                        rec[a] = float(b)
                    except ValueError:
                        rec[a] = b
            res["lists"].append(rec)
            i = j
        i += 1
    return res


def stata_logs() -> dict:
    return {p.stem: parse_stata_log(p) for p in sorted(STATA_LOGS.glob("*.log"))}


def match_abbrev(abbr: str, cols) -> str | None:
    """Map a Stata-abbreviated column name (avg_fgt0~57419) to the full port name."""
    cols = list(cols)
    if abbr in cols:
        return abbr
    if "~" in abbr:
        a, b = abbr.split("~")
        c = [x for x in cols if x.startswith(a) and x.endswith(b)]
        if len(c) == 1:
            return c[0]
    c = [x for x in cols if x.lower() == abbr.lower()]
    return c[0] if c else None
