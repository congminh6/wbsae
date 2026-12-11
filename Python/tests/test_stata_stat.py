"""Statistical comparison of the simulations with Stata.

Stata, R and Python use different random-number generators, so a simulated estimate can only
agree with Stata in distribution. make_test_fixtures.do ran each simulation with K seeds in
Stata; here we run it with K seeds in Python and test, for every area and statistic, whether
the two Monte Carlo means differ by more than their noise:

    z = (mean_ours - mean_stata) / sqrt(sd_ours^2 / K_ours + sd_stata^2 / K_stata)

With no systematic difference z is roughly N(0, 1) across areas. The test fails if the
average z is shifted, if more than 5% of |z| exceed 4, or if our run-to-run spread is far from
Stata's (which catches wrong variance components or a wrong bootstrap).

Marked slow (about a minute); run with  pytest -m slow.
"""
import numpy as np
import pandas as pd
import pytest

import wbsae

import stata_fx as fx

pytestmark = pytest.mark.slow

X = ["x1", "x2"]
PLINES = [16, 24]
K_OURS = 20
STATS = ["Mean", "avg_fgt0_16", "avg_fgt0_24"]


def _summary(runs: pd.DataFrame, stats):
    g = runs.groupby("Unit")
    return g[stats].mean(), g[stats].std(ddof=1), g.size()


def _align_names(stata_runs, our_runs, stats):
    """Rename Stata's columns to the port's names (Stata may abbreviate or change case)."""
    ren, keep = {}, []
    for c in stats:
        sc = fx.match_col(c, stata_runs.columns)
        if sc is not None and c in our_runs.columns:
            ren[sc] = c
            keep.append(c)
    assert "Mean" in keep and any(k.startswith("avg_fgt0") for k in keep), (
        f"cannot match statistics {stats} to Stata's columns {list(stata_runs.columns)}")
    return stata_runs.rename(columns=ren), keep


def _compare(stata_runs, our_runs, stats):
    stata_runs, stats = _align_names(stata_runs, our_runs, stats)
    ms, ss, ks = _summary(stata_runs, stats)
    mo, so, ko = _summary(our_runs, stats)
    u = ms.index.intersection(mo.index)
    assert len(u) == len(ms), "areas differ between Stata and the port"
    out = []
    for c in stats:
        se = np.sqrt(so.loc[u, c] ** 2 / ko[u] + ss.loc[u, c] ** 2 / ks[u])
        z = ((mo.loc[u, c] - ms.loc[u, c]) / se).replace([np.inf, -np.inf], np.nan).dropna()
        ratio = (so.loc[u, c] / ss.loc[u, c]).replace([np.inf, -np.inf], np.nan).dropna()
        out.append(dict(stat=c, n=len(z), mean_z=z.mean(), share_abs_z_gt4=(z.abs() > 4).mean(),
                        median_sd_ratio=ratio.median()))
    rep = pd.DataFrame(out)
    for r in rep.itertuples():
        assert abs(r.mean_z) < 4 / np.sqrt(r.n) + 0.25, rep.to_string()   # no systematic shift
        assert r.share_abs_z_gt4 <= 0.05, rep.to_string()     # t-like tails with K ~ 20
        assert 0.6 < r.median_sd_ratio < 1.6, rep.to_string()              # same noise level
    return rep


def _mse_cols(df):
    return [c for c in df.columns if c.startswith("mse_")]


def test_sim_h3_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_h3_seeds")
    runs = []
    for s in range(1, K_OURS + 1):
        r = wbsae.sim_h3(small_svy, "Y", X, "HID", matin=small_census, pwcensus="hhsize", uniqid="hhid",
                         mcrep=50, bsrep=50, aggids=[0, 2], indicators=["fgt0"], plines=PLINES, lny=True, seed=s)
        runs.append(r.estimates.assign(seed=s))
    ours = pd.concat(runs, ignore_index=True)
    stats = STATS + _mse_cols(ours)
    print(_compare(st, ours, stats).to_string())


def test_sim_ell_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_ell_seeds")
    runs = []
    for s in range(1, K_OURS + 1):
        r = wbsae.sim_ell(small_svy, "Y", X, "HID", weights="w", matin=small_census, pwcensus="hhsize",
                          uniqid="hhid", rep=50, aggids=[0, 2], indicators="fgt0", plines=PLINES, lny=True, seed=s)
        runs.append(r.estimates.assign(seed=s))
    ours = pd.concat(runs, ignore_index=True)
    stats = STATS + ["StdErr", "se_fgt0_16"]
    print(_compare(st, ours, stats).to_string())


# ---- the other simulation commands (same design: 20 Stata seeds vs 20 port seeds) ----------

EB_KW = dict(matin=None, pwcensus="hhsize", uniqid="hhid", mcrep=50, bsrep=50, aggids=[0, 2],
             indicators=["fgt0"], plines=PLINES, lny=True)


def _runs(fun, *args, **kw):
    return pd.concat([fun(*args, seed=s, **kw).estimates.assign(seed=s) for s in range(1, K_OURS + 1)],
                     ignore_index=True)


def test_sim_reml_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_reml_seeds")
    ours = _runs(wbsae.sim_reml, small_svy, "Y", X, "HID", **{**EB_KW, "matin": small_census})
    print(_compare(st, ours, STATS + _mse_cols(ours)).to_string())


def test_sim_reml2_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_reml2_seeds")
    ours = _runs(wbsae.sim_reml2, small_svy, "Y", X, "HID", 2, **{**EB_KW, "matin": small_census})
    print(_compare(st, ours, STATS + _mse_cols(ours)).to_string())


def test_sim_elleb_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_elleb_seeds")
    ours = _runs(wbsae.sim_elleb, small_svy, "Y", X, "HID", **{**EB_KW, "matin": small_census})
    print(_compare(st, ours, STATS + _mse_cols(ours)).to_string())


LMM_KW = dict(weights="w", pwcensus="hhsize", uniqid="hhid", rep=50, aggids=[0, 2], indicators="fgt0",
              plines=PLINES, lny=True)


def test_sim_lmm_h3_eb_alpha_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_lmm_eb_seeds")
    ours = _runs(wbsae.sim_lmm, small_svy, "Y", X, "HID", matin=small_census, varest="h3", ebest=True,
                 zvar=["z1"], **LMM_KW)
    print(_compare(st, ours, STATS + ["StdErr", "se_fgt0_16"]).to_string())


def test_sim_lmm_nonnormal_bootstrap_distribution_matches_stata(small_svy, small_census):
    st = fx.read("sim_lmm_np_seeds")
    ours = _runs(wbsae.sim_lmm, small_svy, "Y", X, "HID", matin=small_census, varest="ell", eta="nonnormal",
                 epsilon="nonnormal", bootstrap=True, **LMM_KW)
    print(_compare(st, ours, STATS + ["StdErr", "se_fgt0_16"]).to_string())
