"""Exact comparisons with Stata.

The reference numbers were produced by the Stata `sae` package itself
(Stata/fixtures/make_test_fixtures.do) on the same data the tests read, so these tests check
the port against Stata, not against an earlier version of the port. Only deterministic
quantities are compared here; simulations are in test_stata_stat.py.
"""
import numpy as np
import pytest

import wbsae
from wbsae.transforms import boxcox, wskew

import stata_fx as fx

X = ["x1", "x2"]

# case -> (function, keyword arguments). Must mirror the commands in make_test_fixtures.do;
# test_cases_cover_the_do_file checks that every Stata case is used here or in REML_CASES.
LMM_CASES = {
    "h3_basic": ("model_h3", {}),
    "h3_w_alpha": ("model_h3", dict(weights="w", zvar=["z1"], yhat=["x1"], yhat2=["x2"])),
    "ell_basic": ("model_ell", {}),
    "ell_w_alpha": ("model_ell", dict(weights="w", zvar=["z1"])),
    "h3_vce_none": ("model_h3", dict(weights="w", vce="none")),
    "h3_vce_robust": ("model_h3", dict(weights="w", vce="robust")),
    "h3_vce_cluster": ("model_h3", dict(weights="w", vce="cluster")),
    "h3_vce_ell": ("model_h3", dict(weights="w", vce="ell")),
    "main_h3": ("model_h3", {}),
    "main_ell": ("model_ell", {}),
    "main_h3_alpha": ("model_h3", dict(zvar=["x1"])),
}
REML_CASES = ("reml", "reml2")


def _fit(case):
    fun, kw = LMM_CASES[case]
    data = fx.read(fx.cases().loc[case, "data"])
    return getattr(wbsae, fun)(data, "Y", X, "HID", **kw)


def test_cases_cover_the_do_file():
    assert set(fx.cases().index) == set(LMM_CASES) | set(REML_CASES)


@pytest.mark.parametrize("case", sorted(LMM_CASES))
def test_first_stage_matches_stata(case):
    st = fx.StataE(case)
    m = _fit(case)
    f = m.fit
    t, tV = fx.TOL["lmm"], fx.TOL["lmm_V"]

    # coefficient vectors and their order (x1 x2 _cons)
    assert [fx.bare(c) for c in st.colnames("b_gls")] == X + ["_cons"], st.cmd
    np.testing.assert_allclose(f.b_gls, st.matrix("b_gls").ravel(), **t, err_msg=f"b_gls  {st.cmd}")
    np.testing.assert_allclose(f.V_gls, st.matrix("V_gls"), **tV, err_msg=f"V_gls  {st.cmd}")
    np.testing.assert_allclose(f.ols.b, st.matrix("b_beta").ravel(), **t, err_msg=f"b_beta  {st.cmd}")
    np.testing.assert_allclose(f.ols.V, st.matrix("V_beta"), **tV, err_msg=f"V_beta  {st.cmd}")
    if "b_alpha" in st.matrices:
        assert f.alpha is not None, f"Stata fitted an alpha model, the port did not: {st.cmd}"
        np.testing.assert_allclose(f.alpha.b, st.matrix("b_alpha").ravel(), **t, err_msg=f"b_alpha  {st.cmd}")
        np.testing.assert_allclose(f.alpha.V, st.matrix("V_alpha"), **tV, err_msg=f"V_alpha  {st.cmd}")
    else:
        assert f.alpha is None

    # every e() scalar the port reports under the same name
    ours = m.scalars()
    stata = st.scalars
    common = sorted(set(ours) & set(stata))
    assert {"eta_var", "eps_var", "r2_beta", "F_beta", "rmse_beta"} <= set(common), (common, st.cmd)
    for k in common:
        np.testing.assert_allclose(ours[k], stata[k], **t, err_msg=f"e({k})  {st.cmd}")


def _lns(st, eq):
    return float(np.exp(2 * st.coef(eq, "_cons")))


def test_reml_onefold_matches_xtmixed():
    st = fx.StataE("reml")
    r = wbsae.model_reml(fx.read("svy_small"), "Y", X, "HID")
    beta = [st.coef("Y", v) for v in X + ["_cons"]]
    np.testing.assert_allclose(r.fit.beta, beta, **fx.TOL["reml_beta"])
    np.testing.assert_allclose(r.fit.sigma2_u, _lns(st, "lns1_1_1"), **fx.TOL["reml_var"])
    np.testing.assert_allclose(r.fit.sigma2_e, _lns(st, "lnsig_e"), **fx.TOL["reml_var"])
    np.testing.assert_allclose(r.fit.loglik, st.scalars["ll"], **fx.TOL["reml_ll"])
    np.testing.assert_allclose(r.fit.V_beta, st.matrix("V")[:3, :3], rtol=1e-5)


def test_reml_twofold_matches_xtmixed():
    st = fx.StataE("reml2")
    r = wbsae.model_reml2(fx.read("svy_small"), "Y", X, "HID", 2)
    beta = [st.coef("Y", v) for v in X + ["_cons"]]
    np.testing.assert_allclose(r.fit.beta, beta, **fx.TOL["reml_beta"])
    # xtmixed: lns1_1_1 = outer level (AREA2 = int(HID/100)), lns2_1_1 = HID
    np.testing.assert_allclose(r.fit.sigma2_u, _lns(st, "lns1_1_1"), **fx.TOL["reml_var"])
    np.testing.assert_allclose(r.fit.sigma2_u2, _lns(st, "lns2_1_1"), **fx.TOL["reml_var"])
    np.testing.assert_allclose(r.fit.sigma2_e, _lns(st, "lnsig_e"), **fx.TOL["reml_var"])
    np.testing.assert_allclose(r.fit.loglik, st.scalars["ll"], **fx.TOL["reml_ll"])


@pytest.mark.parametrize("data", ["svy_small", "svy_main"])
def test_transforms_against_stata(data):
    t = fx.transforms()
    d = fx.read(data)
    y, w = d["E_Y"].to_numpy(float), d["w"].to_numpy(float)
    st = fx.TOL["skew"]

    # (a) exact: our transform + skewness at Stata's parameter = Stata's skewness
    lam = t[f"{data}:bcskew0_lambda"]
    np.testing.assert_allclose(wskew(boxcox(y, lam)), t[f"{data}:bcskew0_skewness"], **st)
    k = t[f"{data}:lnskew0_k"]
    np.testing.assert_allclose(wskew(np.log(y - k)), t[f"{data}:lnskew0_skewness"], **st)
    kw = t[f"{data}:lnskew0w_k"]
    np.testing.assert_allclose(wskew(np.log(y - kw), w), t[f"{data}:lnskew0w_skewness"], **st)

    # (b) Stata stopped inside its tolerance; we solve the root exactly, close to Stata's
    for s in ("bcskew0", "lnskew0", "lnskew0w"):
        assert abs(t[f"{data}:{s}_skewness"]) < 1e-3
    b, l, lw = wbsae.bcskew0(y), wbsae.lnskew0(y), wbsae.lnskew0(y, w)
    assert abs(b.skewness) < 1e-8 and abs(l.skewness) < 1e-8 and abs(lw.skewness) < 1e-8
    tol = fx.TOL["transform_param"]
    assert abs(b.lam - lam) < tol * max(1.0, abs(lam))
    assert abs(l.gamma - k) < tol * max(1.0, abs(k))
    assert abs(lw.gamma - kw) < tol * max(1.0, abs(kw))


@pytest.fixture(scope="module")
def stata_ydump(tmp_path_factory):
    d = fx.read("ydump_ell_small")
    return fx.write_wbsae_from_dta(d, str(tmp_path_factory.mktemp("yd") / "stata_ydump.wbsae"))


PLINES = [16, 24]


def test_proc_indicator_on_stata_ydump(stata_ydump):
    """sae proc indicator, on Stata's own simulated welfare: aggregation and every indicator."""
    ours = wbsae.proc_indicators(stata_ydump, aggids=[0, 2], indicators="fgt0 fgt1 fgt2 ge0 ge1 ge2 gini",
                                 plines=PLINES)
    rep = fx.compare_indicator_tables(fx.read("proc_ind_small"), ours)
    checked = set(rep.loc[rep.ok.notna(), "ours"])
    assert {"Mean", "avg_gini", "avg_ge0"} <= checked, rep.to_string()


def test_sim_output_reproduced_from_stata_ydump(stata_ydump):
    """Stata's `sae sim ell` table equals our indicator code applied to the same simulated vectors."""
    ours = wbsae.proc_indicators(stata_ydump, aggids=[0, 2], indicators="fgt0 fgt1 fgt2", plines=PLINES)
    st = fx.read("sim_ell_small")
    keep = [c for c in st.columns if fx.match_col(c, ours.columns) is not None or c == "Unit"]
    rep = fx.compare_indicator_tables(st[keep], ours)
    assert len(rep) >= 4, rep.to_string()
