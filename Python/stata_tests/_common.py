"""Shared paths and output helpers for the Python ports of the Stata test do-files.

Input data (Stata's $saedata / $saebench), never written to:
    SAEDATA  (default <sae_new>/Stata/do/sae) : survey.dta, census.dta from 1.create_data.do
    SAEBENCH (default <sae_new>/Stata/bench)  : popX.dta from 1.dataprep.do
With Stata's files present every script fits and simulates on the SAME data as Stata.
Without them, do/1_create_data.py and bench/1_dataprep.py build the same designs with
numpy random numbers (written to the results folders).

Results: SAE_RESULTS (default <sae_new>/run_results/python), sub-folders do/ and bench/.
Intermediate census / ydump files go to a temporary folder (like Stata's tempfile).
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "Python"))
import wbsae  # noqa: E402

import tempfile  # noqa: E402

SAEDATA = Path(os.environ.get("SAEDATA", ROOT / "Stata" / "do" / "sae"))
SAEBENCH = Path(os.environ.get("SAEBENCH", ROOT / "Stata" / "bench"))
RESULTS = Path(os.environ.get("SAE_RESULTS", ROOT / "run_results" / "python"))
OUT = RESULTS / "do"
BENCH_OUT = RESULTS / "bench"
TMP = Path(tempfile.gettempdir()) / "wbsae_python"
for _d in (OUT, BENCH_OUT, TMP):
    _d.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 160)
pd.set_option("display.max_columns", 30)


class Log:
    """Tee stdout to OUT/<name>.log (the equivalent of the texdoc logs)."""

    def __init__(self, name: str, folder: Path = OUT):
        self.f = open(folder / f"{name}.log", "w", encoding="utf-8")
        self.stdout = sys.stdout
        sys.stdout = self
        self.t0 = time.time()
        print(f"== {name}  (wbsae {wbsae.__version__}, data folder: {SAEDATA})")

    def write(self, s):
        self.stdout.write(s)
        self.f.write(s)

    def flush(self):
        self.stdout.flush()
        self.f.flush()

    def close(self):
        print(f"== done in {time.time() - self.t0:.1f}s")
        sys.stdout = self.stdout
        self.f.close()


def read_dta(path) -> pd.DataFrame:
    return pd.read_stata(path, convert_categoricals=False)


def data_files():
    """(survey.dta, census.dta, source) - Stata's files when present."""
    s, c = SAEDATA / "survey.dta", SAEDATA / "census.dta"
    if s.exists() and c.exists():
        return s, c, "Stata-generated survey.dta / census.dta"
    s, c = OUT / "survey_py.dta", OUT / "census_py.dta"
    if not (s.exists() and c.exists()):
        raise FileNotFoundError(f"No survey.dta / census.dta in {SAEDATA} and no generated data: run "
                                "do/1_create_data.py first, or point SAEDATA to Stata's data folder")
    return s, c, "Python-generated survey_py.dta / census_py.dta"


def survey() -> pd.DataFrame:
    s, _, src = data_files()
    print(f"-- using {src}")
    return read_dta(s)


def import_census(name="census_mata") -> str:
    """sae data import, datain(census.dta) varlist(x1 x2 hhsize pvar) area(HID) uniqid(hhid)."""
    _, c, _ = data_files()
    out = str(TMP / f"{name}.wbsae")
    wbsae.data_import(str(c), ["x1", "x2", "hhsize", "pvar"], "HID", "hhid", out, verbose=False)
    return out


def save(df: pd.DataFrame, name: str, folder: Path = OUT) -> None:
    df.to_csv(folder / f"{name}.csv", index=False, float_format="%.10g")
    print(f"-- saved {name}.csv ({df.shape[0]} rows)")


def model_out(m, name: str) -> None:
    """Print a first-stage / REML fit like Stata and save coefficients + e() scalars."""
    print(m.summary())
    rows = []
    if hasattr(m, "coef_table") and hasattr(m, "varest"):
        for part in ("ols", "alpha", "gls"):
            if part == "alpha" and m.fit.alpha is None:
                continue
            t = m.coef_table(part)
            t.insert(0, "model", part)
            rows.append(t.rename_axis("term").reset_index())
        sc = pd.DataFrame([m.scalars()])
    else:
        t = m.coef_table()
        t.insert(0, "model", "reml")
        rows.append(t.rename_axis("term").reset_index())
        sc = m.variance_components().to_frame().T
        sc["loglik"] = m.fit.loglik
    save(pd.concat(rows, ignore_index=True), name + "_coef")
    save(sc, name + "_scalars")


def show(df: pd.DataFrame, n=10):
    print(df.head(n).to_string())
    num = df.select_dtypes("number")
    print("\nsummary:\n" + num.describe().T[["count", "mean", "std", "min", "max"]].to_string())


def popx_file() -> Path:
    """Stata's popX.dta when present, else the one written by bench/1_dataprep.py."""
    p = SAEBENCH / "popX.dta"
    if p.exists():
        return p
    p = BENCH_OUT / "popX_py.dta"
    if not p.exists():
        raise FileNotFoundError(f"No popX.dta in {SAEBENCH}: run bench/1_dataprep.py first")
    return p
