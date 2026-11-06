"""Access to the Stata-generated test fixtures (fixtures/stata, synced into tests/fixtures/stata).

Every dataset the tests use, and every reference number they compare against, comes from
Stata/fixtures/make_test_fixtures.do, so the Python and R suites run on identical data.
Set WBSAE_FIXTURES to use another copy of the folder.
"""
from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

FX = Path(os.environ.get("WBSAE_FIXTURES", Path(__file__).resolve().parent / "fixtures" / "stata"))

# Tolerances, in one place (documented in TESTING.md). rtol is relative, atol absolute.
TOL = {
    "lmm": dict(rtol=1e-8, atol=1e-12),        # OLS / Henderson III / ELL / GLS / alpha model
    "lmm_V": dict(rtol=1e-7, atol=1e-14),      # variance matrices
    "reml_beta": dict(rtol=1e-6, atol=1e-10),  # REML: optimiser tolerance (xtmixed vs ours)
    "reml_var": dict(rtol=1e-5, atol=1e-10),
    "reml_ll": dict(rtol=1e-9, atol=1e-8),
    "skew": dict(rtol=1e-8, atol=1e-10),       # skewness of a transform at Stata's parameter
    "transform_param": 5e-3,                   # |ours - Stata|: Stata stops at |skewness| < 0.001
    # indicators on Stata's own simulated vectors. `sae data export` stores the ydump in float
    # precision (relative error ~6e-8 per value), so smooth indicators (mean, FGT1/2, GE, Gini, SEs)
    # agree to ~1e-7; counts and FGT0 do not depend on the last digits and must agree exactly.
    "indicators": dict(rtol=5e-7, atol=1e-10),
    "indicators_exact": dict(rtol=1e-12, atol=1e-14),
}
EXACT_COLS = ("nHHLDs", "nIndividuals", "avg_fgt0_", "se_fgt0_")  # prefixes held to indicators_exact


class FixtureMissing(RuntimeError):
    pass


def path(name: str) -> Path:
    p = FX / name
    if not p.exists():
        raise FixtureMissing(
            f"{p} not found. Generate the fixtures in Stata (Stata/fixtures/make_test_fixtures.do), "
            "then run `python tools/sync_fixtures.py` from the repository root.")
    return p


@lru_cache(maxsize=None)
def _read(name: str) -> pd.DataFrame:
    d = pd.read_stata(path(name + ".dta"), convert_categoricals=False, preserve_dtypes=False)
    return d.reset_index(drop=True)


def read(name: str) -> pd.DataFrame:
    """A fresh copy of a Stata dataset (tests may modify it)."""
    return _read(name).copy()


@lru_cache(maxsize=None)
def cases() -> pd.DataFrame:
    return _read("cases").set_index("caseid")


class StataE:
    """e() of one Stata case: scalars and matrices with their row / column names."""

    def __init__(self, case: str):
        e = _read("expected_models")
        self.case = case
        self.e = e[e["caseid"] == case]
        if self.e.empty:
            raise KeyError(f"case {case!r} not in expected_models.dta")
        self.cmd = cases().loc[case, "cmd"]

    @property
    def scalars(self) -> dict:
        s = self.e[self.e["kind"] == "scalar"]
        return dict(zip(s["name"], s["value"].astype(float)))

    @property
    def matrices(self) -> list:
        return sorted(set(self.e.loc[self.e["kind"] == "matrix", "name"]))

    def matrix(self, name: str) -> np.ndarray:
        m = self.e[(self.e["kind"] == "matrix") & (self.e["name"] == name)]
        if m.empty:
            raise KeyError(f"e({name}) not stored for case {self.case}")
        r, c = int(m["row"].max()), int(m["col"].max())
        out = np.full((r, c), np.nan)
        out[m["row"].astype(int) - 1, m["col"].astype(int) - 1] = m["value"].astype(float)
        return out

    def colnames(self, name: str) -> list:
        m = self.e[(self.e["kind"] == "matrix") & (self.e["name"] == name) & (self.e["row"] == 1)]
        return list(m.sort_values("col")["colname"])

    def coef(self, eq: str, term: str) -> float:
        """Element of e(b) by Stata full name, e.g. coef('lns1_1_1', '_cons')."""
        names = self.colnames("b")
        key = f"{eq}:{term}"
        if key not in names:
            raise KeyError(f"{key} not in e(b) of {self.case}: {names}")
        return float(self.matrix("b")[0, names.index(key)])


@lru_cache(maxsize=None)
def transforms() -> dict:
    t = _read("expected_transforms")
    return dict(zip(t["name"], t["value"].astype(float)))


def bare(name: str) -> str:
    """'Y:x1' -> 'x1'."""
    return name.split(":")[-1]


def match_col(stata_name: str, cols) -> str | None:
    """Stata abbreviates long variable names (avg_fgt0~57419); find the full port name."""
    cols = list(cols)
    if stata_name in cols:
        return stata_name
    if "~" in stata_name:
        a, b = stata_name.split("~")
        hit = [c for c in cols if c.startswith(a) and c.endswith(b)]
        if len(hit) == 1:
            return hit[0]
    hit = [c for c in cols if c.lower() == stata_name.lower()]
    return hit[0] if hit else None


def compare_frames(stata: pd.DataFrame, ours: pd.DataFrame, key="Unit", skip=("nSim", "_level", "seed"),
                   **tol) -> pd.DataFrame:
    """Align two output tables on `key` and compare every common numeric column.

    Returns one row per compared column with the largest absolute and relative difference;
    raises AssertionError listing the columns outside tolerance."""
    s = stata.set_index(key)
    o = ours.set_index(key)
    units = s.index.intersection(o.index)
    assert len(units) == len(s.index), f"units missing in ours: {sorted(set(s.index) - set(o.index))[:10]}"
    rtol, atol = tol.get("rtol", 1e-9), tol.get("atol", 1e-12)
    rows, bad = [], []
    for c in s.columns:
        if c in skip:
            continue
        oc = match_col(c, o.columns)
        if oc is None:
            rows.append(dict(stata=c, ours=None, max_abs=np.nan, max_rel=np.nan, ok=None))
            continue
        a = s.loc[units, c].to_numpy(float)
        b = o.loc[units, oc].to_numpy(float)
        both_nan = np.isnan(a) & np.isnan(b)
        d = np.where(both_nan, 0.0, np.abs(a - b))
        rel = d / np.maximum(np.abs(a), 1e-300)
        ok = bool(np.all(d <= atol + rtol * np.abs(a)))
        rows.append(dict(stata=c, ours=oc, max_abs=float(np.nanmax(d)), max_rel=float(np.nanmax(rel)), ok=ok))
        if not ok:
            bad.append(f"{c}: max abs diff {np.nanmax(d):.3g}")
    rep = pd.DataFrame(rows)
    assert not bad, "outside tolerance:\n  " + "\n  ".join(bad) + "\n" + rep.to_string()
    return rep


def compare_indicator_tables(stata: pd.DataFrame, ours: pd.DataFrame) -> pd.DataFrame:
    """Loose tolerance for smooth indicators, exact for counts and FGT0 (see TOL['indicators'])."""
    rep = compare_frames(stata, ours, **TOL["indicators"])
    exact = ["Unit"] + [c for c in stata.columns if c.startswith(EXACT_COLS)]
    compare_frames(stata[exact], ours, **TOL["indicators_exact"])
    return rep


def write_wbsae_from_dta(d: pd.DataFrame, out: str, kind: str = "ydump") -> str:
    """Write a Stata-exported ydump (.dta) as a .wbsae ydump file the ports can process."""
    from wbsae._io import SaeWriter
    cols = list(d.columns)
    nsim = sum(c.upper().startswith("_YHAT") for c in cols)
    with SaeWriter(out, len(d), cols, kind=kind, meta={"nsim": nsim}) as w:
        for c in cols:
            w.write(d[c].to_numpy(float))
    return out
