import numpy as np
import pandas as pd
import pytest

import naive
import wbsae
from wbsae import lmm
from wbsae._utils import group_codes
from wbsae.ols import wols


@pytest.fixture(scope="module")
def sorted_svy(svy):
    # survey weights w come from Stata (svy_main.dta), as in the R suite
    return svy.sort_values(["HID", "hhid"]).reset_index(drop=True).copy()


def _arrays(d):
    X = np.column_stack([d[["x1", "x2"]].to_numpy(float), np.ones(len(d))])
    codes, ids, starts = group_codes(d["HID"].to_numpy(float))
    return d["Y"].to_numpy(float), X, d["w"].to_numpy(float), codes, ids, starts


# ------------------------------------------------------------ OLS

@pytest.mark.parametrize("vce", [0, 1, 2, 3])
def test_wols_vs_literal(sorted_svy, vce):
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    info = naive.panels(codes)
    o = wols(y, X, w, codes, vce)
    b, V, res, mse, R2 = naive.f_wols(y, X, w, info, vce)
    np.testing.assert_allclose(o.b, b, rtol=1e-10)
    np.testing.assert_allclose(o.V, V, rtol=1e-8)
    assert o.mse == pytest.approx(mse)
    assert o.r2 == pytest.approx(R2)


def test_wols_vs_statsmodels(sorted_svy):
    sm = pytest.importorskip("statsmodels.api")
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    m = sm.WLS(y, X, weights=w).fit(cov_type="HC1")
    o = wols(y, X, w, codes, 1)
    np.testing.assert_allclose(o.b, m.params, rtol=1e-10)
    np.testing.assert_allclose(o.V, m.cov_params(), rtol=1e-8)
    mc = sm.WLS(y, X, weights=w).fit(cov_type="cluster", cov_kwds={"groups": codes})
    np.testing.assert_allclose(wols(y, X, w, codes, 2).V, mc.cov_params(), rtol=1e-8)


# ------------------------------------------------------------ first-stage pieces vs literal Mata

def test_henderson_vs_literal(sorted_svy):
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    o = wols(y, X, w, codes, 1)
    H = lmm.henderson3(y, X, w, codes, starts, o.resid)
    s2e, s2u, epshat = naive.henderson_p1(y, X, w, o.resid, naive.panels(codes))
    assert H["sigma2eps"] == pytest.approx(s2e, rel=1e-10)
    assert H["sigma2eta"] == pytest.approx(s2u, rel=1e-10)
    np.testing.assert_allclose(H["epshat"], epshat, rtol=1e-8)


def test_gls_vs_literal(sorted_svy, aux):
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    sige = 0.03 + 0.06 * aux["unif"].to_numpy()[:len(y)]
    b, V, r = lmm.gls_hh(y, X, w, sige, 0.02, codes, starts)
    b0, V0, r0 = naive.hh_gls2(y, X, w, sige, 0.02, naive.panels(codes))
    np.testing.assert_allclose(b, b0, rtol=1e-9)
    np.testing.assert_allclose(V, V0, rtol=1e-7)
    bb, Vb, _ = lmm.gls_hh(y, X, w, sige, 0.02, codes, starts, bs=True)
    np.testing.assert_allclose(bb, b0, rtol=1e-9)
    assert Vb is None


def test_ebmatch_vs_literal(sorted_svy, aux):
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    sige = 0.03 + 0.06 * aux["unif"].to_numpy()[:len(y)]
    res = aux["norm_a"].to_numpy()[:len(y)]
    tab, r = lmm.eb_match(0.02, w, sige, codes, starts, ids, res)
    tab0, r0 = naive.ebmatch(0.02, w, sige, naive.panels(codes), ids[codes], res)
    np.testing.assert_allclose(tab, tab0, rtol=1e-10)
    np.testing.assert_allclose(r, r0, rtol=1e-10)


def test_ell_sigeta_vs_literal(sorted_svy):
    y, X, w, codes, ids, starts = _arrays(sorted_svy)
    o = wols(y, X, w, codes, 1)
    s2, v = lmm.ell_sigeta(o.resid, w, codes, starts)
    s20, v0 = naive.ell_sigeta(o.resid, w, naive.panels(codes))
    assert s2 == pytest.approx(s20, rel=1e-10)
    assert v == pytest.approx(v0, rel=1e-10)


# ------------------------------------------------------------ fit_lmm / model_*

def _onefold_pop(D=400, n=60, su=0.15, se=0.25, seed=21):
    rng = np.random.default_rng(seed)
    area = np.repeat(np.arange(1, D + 1), n).astype(float)
    x1 = (rng.uniform(size=area.size) < 0.4).astype(float)
    x2 = rng.normal(size=area.size)
    y = 3 + 0.03 * x1 - 0.04 * x2 + rng.normal(0, su, D)[area.astype(int) - 1] + rng.normal(0, se, area.size)
    return pd.DataFrame(dict(area=area, x1=x1, x2=x2, Y=y, w=rng.uniform(0.5, 2, area.size)))


def test_model_h3_recovers_parameters():
    pop = _onefold_pop()
    m = wbsae.model_h3(pop, "Y", ["x1", "x2"], "area", weights="w")
    assert m.fit.sigma_eta2 == pytest.approx(0.15 ** 2, rel=0.2)
    assert m.fit.sigma_eps2 == pytest.approx(0.25 ** 2, rel=0.03)
    b = m.b_gls
    assert b["x1"] == pytest.approx(0.03, abs=0.01)
    assert b["x2"] == pytest.approx(-0.04, abs=0.005)
    e = wbsae.model_ell(pop, "Y", ["x1", "x2"], "area", weights="w")
    assert e.fit.sigma_eta2 == pytest.approx(0.15 ** 2, rel=0.2)
    r = wbsae.model_reml(pop, "Y", ["x1", "x2"], "area")
    assert r.fit.sigma2_u == pytest.approx(0.15 ** 2, rel=0.2)
    assert r.fit.sigma2_e == pytest.approx(0.25 ** 2, rel=0.03)
    assert b["_cons"] == pytest.approx(3.0, abs=0.05)


def test_model_variants(svy):
    m = wbsae.model_h3(svy, "Y", ["x2", "x1"], "HID", zvar=["x1"], yhat=["x2"], yhat2=["x1"], alfatest="t")
    assert list(m.b_gls.index) == ["x1", "x2", "_cons"]             # sorted as in Stata
    assert list(m.b_alpha.index) == ["x1", "x2_yhat", "x1_yhat2", "_cons"]
    assert m.alfatest is not None and set(m.alfatest.columns) == {"t_alfa", "t_xb"}
    assert m.alfatest["t_alfa"].notna().sum() == m.fit.ols.N
    s = m.scalars()
    for k in ("rmse_alpha", "r2_alpha", "eta_var", "eps_var", "N_beta"):
        assert k in s
    e = wbsae.model_ell(svy, "Y", ["x1", "x2"], "HID")
    assert "var_eta_var" in e.scalars() and e.fit.var_sigma_eta2 > 0
    l = wbsae.model_lmm(svy, "Y", ["x1", "x2"], "HID", varest="ell")
    assert l.vce == "ell"
    np.testing.assert_allclose(l.fit.ols.b, e.fit.ols.b)
    assert not np.allclose(l.fit.ols.V, e.fit.ols.V)
    assert "GLS model" in m.summary()
    one = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", yhat="_one")
    assert list(one.b_alpha.index) == ["yhat", "_cons"]
    np.testing.assert_allclose(m.predict_xb(svy.iloc[:3]),
                               svy.iloc[:3][["x1", "x2"]].to_numpy() @ m.b_gls.values[:2] + m.b_gls["_cons"])


def test_model_checks(svy):
    d = svy.copy()
    d.loc[d.index[:2], "hhid"] = d["hhid"].iloc[0]
    d.loc[d.index[:2], "HID"] = d["HID"].iloc[0]
    with pytest.raises(ValueError):
        wbsae.model_h3(d, "Y", ["x1", "x2"], "HID", uniqid="hhid")
    with pytest.raises(ValueError):
        wbsae.model_lmm(svy, "Y", ["x1"], "HID", varest="foo")
    with pytest.raises(ValueError):
        wbsae.model_h3(svy, "Y", ["x1"], "HID", vce="bogus")
    with pytest.raises(ValueError):
        wbsae.model_h3(svy, "Y", ["x1"], "HID", method="qr")
    # collinear regressor dropped, small areas removed
    d2 = svy.assign(x3=svy["x1"] * 2.0)
    d2 = pd.concat([d2, d2.iloc[:2].assign(HID=99999.0)])
    m = wbsae.model_h3(d2, "Y", ["x1", "x3", "x2"], "HID", verbose=False)
    assert m.xvar == ["x1", "x2"]
    assert m.prep.n_dropped_small == 2


def test_bootstrap_fits(svy):
    m = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID")
    rng = np.random.default_rng(0)
    fits = lmm.bootstrap_fits(m.prep, "h3", 1, True, 4, rng)
    assert len(fits) == 4
    assert all(f.sigma_eta2 >= 0 for f in fits)
    assert not np.allclose(fits[0].b_gls, fits[1].b_gls)
    d = svy.copy()
    d["psu"] = np.trunc(d["HID"] / 100)
    m2 = wbsae.model_h3(d, "Y", ["x1", "x2"], "HID", psu="psu")
    with pytest.raises(ValueError):          # PSU above the cluster level
        lmm.bootstrap_fits(m2.prep, "h3", 1, True, 2, rng)


# ------------------------------------------------------------ REML

def test_reml_onefold_vs_dense_and_statsmodels(svy):
    m = wbsae.model_reml(svy, "Y", ["x1", "x2"], "HID")
    assert m.fit.converged
    d = svy.sort_values("HID")
    X = np.column_stack([d[["x1", "x2"]].to_numpy(float), np.ones(len(d))])
    sub = d.iloc[:400]
    Xs = np.column_stack([sub[["x1", "x2"]].to_numpy(float), np.ones(len(sub))])
    codes, _, _ = group_codes(sub["HID"].to_numpy(float))
    f = wbsae.reml.fit_nested(sub["Y"].to_numpy(float), Xs, codes)
    ll, b, _ = naive.dense_reml_loglik(sub["Y"].to_numpy(float), Xs, sub["HID"].to_numpy(), None,
                                       f.sigma2_e, f.sigma2_u, 0)
    assert f.loglik == pytest.approx(ll, rel=1e-9)
    np.testing.assert_allclose(f.beta, b, rtol=1e-8)
    smf = pytest.importorskip("statsmodels.formula.api")
    md = smf.mixedlm("Y ~ x1 + x2", svy, groups=svy["HID"]).fit(reml=True)
    assert m.fit.sigma2_u == pytest.approx(float(md.cov_re.iloc[0, 0]), rel=1e-3)
    assert m.fit.sigma2_e == pytest.approx(md.scale, rel=1e-4)
    assert m.fit.loglik >= md.llf - 1e-6
    np.testing.assert_allclose(m.beta[["x1", "x2", "_cons"]].values, md.params[["x1", "x2", "Intercept"]].values,
                               rtol=1e-4)


def test_reml_twofold_vs_dense():
    rng = np.random.default_rng(9)
    area = np.repeat(np.arange(8), 30)
    sub = area * 100 + np.tile(np.repeat(np.arange(5), 6), 8)
    x = rng.normal(size=area.size)
    y = 1 + 0.5 * x + rng.normal(0, 0.5, 8)[area] + rng.normal(0, 0.3, 40)[np.unique(sub, return_inverse=True)[1]] \
        + rng.normal(0, 0.4, area.size)
    X = np.column_stack([x, np.ones(area.size)])
    ac, _, _ = group_codes(area.astype(float))
    sc, _, _ = group_codes(sub.astype(float))
    f = wbsae.reml.fit_nested(y, X, ac, sc)
    ll, b, V = naive.dense_reml_loglik(y, X, area, sub, f.sigma2_e, f.sigma2_u, f.sigma2_u2)
    assert f.loglik == pytest.approx(ll, rel=1e-9)
    np.testing.assert_allclose(f.beta, b, rtol=1e-8)
    # optimum: perturbing any variance lowers the restricted likelihood
    for k in range(3):
        par = [f.sigma2_e, f.sigma2_u, f.sigma2_u2]
        par[k] *= 1.05
        assert naive.dense_reml_loglik(y, X, area, sub, *par)[0] < ll
    # BLUPs equal G Z' V^-1 (y - X b)
    Z1 = (area[:, None] == np.unique(area)[None, :]).astype(float)
    Z2 = (sub[:, None] == np.unique(sub)[None, :]).astype(float)
    r = np.linalg.solve(V, y - X @ b)
    u1d, u2d = f.sigma2_u * Z1.T @ r, f.sigma2_u2 * Z2.T @ r
    u1, u2, *_ = wbsae.reml.blups_twofold(y, X, f.beta, ac, sc, f.sigma2_u, f.sigma2_u2, f.sigma2_e)
    np.testing.assert_allclose(u1, u1d, rtol=1e-8, atol=1e-12)
    np.testing.assert_allclose(u2, u2d, rtol=1e-8, atol=1e-12)


def test_model_reml2(svy):
    m = wbsae.model_reml2(svy, "Y", ["x1", "x2"], "HID", 2)
    assert m.fit.twofold and m.n_areas == 40 and m.n_subareas == 400
    assert m.eta2.notna().all()
    assert set(m.variance_components().index) == {"var(area)", "var(subarea)", "var(Residual)"}
    with pytest.raises(ValueError):
        wbsae.model_reml2(svy, "Y", ["x1", "x2"], "HID", 9)


def test_parameter_draws_and_matbeta(svy, tmp_path):
    p = str(tmp_path / "mb.npz")
    m = wbsae.model_ell(svy, "Y", ["x1", "x2"], "HID", ebest=False, rep=6, matbeta=p, seed=1)
    d = np.load(p)
    assert d["bsim"].shape == (6, 3) and d["sigma"].shape == (6,)
    assert len(m.extra["params"]) == 6
    # parametric draws are centred on the GLS estimates
    assert np.allclose(d["bsim"].mean(axis=0), m.fit.b_gls, atol=5 * np.sqrt(np.diag(m.fit.V_gls)).max())
    h = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", zvar=["x1"], rep=3)   # H3 -> bootstrap draws
    assert len(h.extra["params"]) == 3 and h.extra["params"][0]["a"].shape == (2,)
    with pytest.raises(ValueError):            # parametric draws are not allowed with EB
        wbsae.model_ell(svy, "Y", ["x1", "x2"], "HID", ebest=True, rep=2)
