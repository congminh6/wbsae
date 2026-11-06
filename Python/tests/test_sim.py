import numpy as np
import pandas as pd
import pytest

import wbsae
from wbsae._io import SaeFile
from wbsae._utils import pline_name
from wbsae.indicators import direct_indicators

X = ["x1", "x2"]


def true_fgt0(pop, pline, level):
    u = np.trunc(pop["HID"] / 10 ** level)
    return (pop["E_Y"] <= pline).groupby(u).mean()


# ------------------------------------------------------------ ELL (sae sim ell / lmm)

def test_sim_ell_parametric(svy, census, pline):
    r = wbsae.sim_ell(svy, "Y", X, "HID", matin=census, pwcensus="hhsize", uniqid="hhid", rep=8,
                      aggids=[0, 4], indicators="fgt0 fgt1 ge0 gini", plines=[pline], lny=True, seed=1)
    e = r.estimates
    sfx = pline_name(pline)
    assert list(e.columns[:5]) == ["nSim", "Unit", "nHHLDs", "nIndividuals", "Mean"]
    for c in ("avg_fgt0" + sfx, "avg_fgt1" + sfx, "avg_ge0", "avg_gini", "StdErr", "se_fgt0" + sfx, "se_gini"):
        assert c in e.columns
    assert (e["nSim"] == 8).all()
    assert e.shape[0] == 400 + 1
    nat = e.loc[e["nHHLDs"] == 20000]
    assert nat.shape[0] == 1 and nat["nIndividuals"].iloc[0] == 20000
    assert (e["se_fgt0" + sfx] > 0).all()


@pytest.mark.parametrize("kw", [dict(bootstrap=True), dict(bootstrap=True, eta="nonnormal", epsilon="nonnormal"),
                                dict(bootstrap=False, eta="nonnormal", epsilon="nonnormal"),
                                dict(bootstrap=True, ebest=True, new=True),
                                dict(bootstrap=True, zvar=["x1"], yhat=["x2"], yhat2=["x1"]),
                                dict(bootstrap=False, zvar=["x1"])])
def test_sim_ell_options(small_svy, small_census, pline, kw):
    r = wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", matin=small_census, pwcensus="hhsize",
                      uniqid="hhid", rep=4, aggids=[0], plines=[pline], lny=True, seed=3, **kw)
    assert r.estimates.shape[0] == 80
    assert np.isfinite(r.estimates["avg_fgt0" + pline_name(pline)]).all()


def test_sim_lmm_rules(small_svy, small_census, pline):
    base = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", rep=2, aggids=[0], plines=[pline], lny=True)
    r = wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="h3", **base)      # parametric h3 -> bootstrap
    assert r.settings["bootstrap"] is True
    with pytest.raises(ValueError):                                          # parametric EB
        wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", ebest=True, new=True, **base)
    with pytest.raises(ValueError):                                          # old ELL EB + bootstrap
        wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", ebest=True, bootstrap=True, **base)
    with pytest.raises(ValueError):
        wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", eta="gamma", **base)
    with pytest.raises(ValueError):                                          # nothing to save
        wbsae.sim_lmm(small_svy, "Y", X, "HID", matin=small_census, pwcensus="hhsize", uniqid="hhid", rep=2)
    with pytest.raises(ValueError):
        wbsae.sim_lmm(small_svy, "Y", X, "HID", plinevar="pvar", **base)
    with pytest.raises(KeyError):                                            # variable missing in census
        wbsae.sim_lmm(small_svy.assign(x9=np.random.default_rng(0).normal(size=len(small_svy))), "Y", X + ["x9"],
                      "HID", **base)
    r = wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", rep=0, matin=small_census, pwcensus="hhsize",
                      uniqid="hhid", aggids=[0], plines=[pline])
    assert r.estimates is None


def test_ydump_and_proc(small_svy, small_census, pline, tmp_path):
    yd = str(tmp_path / "yd.wbsae")
    r = wbsae.sim_lmm(small_svy, "Y", X, "HID", varest="ell", matin=small_census, pwcensus="hhsize", uniqid="hhid",
                      rep=5, ydump=yd, addvars=["x1"], aggids=[0, 2], plinevar="pvar",
                      indicators="fgt0 fgt2 ge1 ge2 gini", lny=True, seed=7, ydumpdta=str(tmp_path / "yd.csv"))
    f = SaeFile(yd)
    assert f.columns == ["_ByID", "_ID", "_WEIGHT"] + [f"_YHAT{i}" for i in range(1, 6)] + ["x1", "pvar"]
    assert f.meta["nsim"] == 5 and f.nrow == 4000
    p = wbsae.proc_indicators(yd, aggids=[0, 2], indicators="fgt0 fgt2 ge1 ge2 gini", plinevar="pvar")
    pd.testing.assert_frame_equal(p, r.estimates, check_exact=False, rtol=1e-12)
    assert (tmp_path / "yd.csv").exists()
    # stats vs manual
    d = wbsae.data_export(yd)
    st = wbsae.proc_stats(yd, aggids=[4], plines=[pline], catvar="x1", contvar="x1")
    y1 = d["_YHAT1"].to_numpy()
    poor = y1 <= pline
    sh = np.array([np.mean(d["x1"][~poor] == 0), np.mean(d["x1"][poor] == 0)])
    vals = []
    for k in range(1, 6):
        yk = d[f"_YHAT{k}"].to_numpy()
        pk = yk <= pline
        vals.append([np.mean(d["x1"][~pk] == 0), np.mean(d["x1"][pk] == 0), d["x1"][~pk].mean(), d["x1"][pk].mean()])
    vals = np.array(vals)
    np.testing.assert_allclose(st[["avg_poor_0_x1_1_r", "avg_poor_1_x1_1_r", "avg_poor_0_x1", "avg_poor_1_x1"]]
                               .to_numpy()[0], vals.mean(axis=0))
    np.testing.assert_allclose(st["se_poor_1_x1"].iloc[0], vals[:, 3].std(ddof=1))
    assert sh.shape == (2,)
    st2 = wbsae.proc_stats(yd, aggids=[0], plinevar="pvar", contvar="x1")
    assert (st2["Povline"] == 1).all() and st2.attrs["Povline_labels"] == {1: "pvar"}


# ------------------------------------------------------------ CensusEB H3 / ELL-EB

def test_sim_h3_accuracy(svy, census, pop, pline):
    r = wbsae.sim_h3(svy, "Y", X, "HID", matin=census, pwcensus="hhsize", uniqid="hhid", mcrep=30, bsrep=0,
                     aggids=[0, 2, 5], indicators="fgt0", plines=[pline], lny=True, seed=5)
    e = r.estimates
    col = "avg_fgt0" + pline_name(pline)
    assert list(e.columns[:6]) == ["MC", "BS", "Unit", "nHHLDs", "nIndividuals", "Mean"]
    nat = e.loc[e["Unit"] == 0, col].iloc[0]
    assert nat == pytest.approx(true_fgt0(pop, pline, 5).iloc[0], abs=0.02)
    area = e.loc[e["nHHLDs"] == 50].set_index("Unit")[col]
    truth = true_fgt0(pop, pline, 0).loc[area.index]
    assert np.corrcoef(area, truth)[0, 1] > 0.6


def test_sim_h3_mse_and_seed(small_svy, small_census, pline):
    kw = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=10, bsrep=4, aggids=[0, 4],
              indicators="fgt0 fgt1 ge0 gini", plines=[pline], lny=True, seed=11)
    r1 = wbsae.sim_h3(small_svy, "Y", X, "HID", **kw)
    r2 = wbsae.sim_h3(small_svy, "Y", X, "HID", **kw)
    pd.testing.assert_frame_equal(r1.estimates, r2.estimates)
    e = r1.estimates
    sfx = pline_name(pline)
    for c in ("mse_Mean", "mse_avg_fgt0" + sfx, "mse_avg_fgt1" + sfx, "mse_avg_ge0", "mse_avg_gini"):
        assert c in e.columns and (e[c] >= 0).all() and (e[c] > 0).any()
    assert (e["MC"] == 10).all() and (e["BS"] == 4).all()
    assert r1.boot_beta.shape == (4, 3)
    r3 = wbsae.sim_elleb(small_svy, "Y", X, "HID", zvar=["x1"], yhat=["x2"], **kw)
    assert r3.model.varest == "ell" and r3.model.fit.alpha is not None


@pytest.mark.parametrize("opt", [dict(bcox=True, lny=False), dict(lnskew=True, lny=True), dict(lnskew_w=True),
                                 dict(lny=True, weights="weights")])
def test_sim_h3_transforms(small_svy, small_census, pline, opt):
    s = small_svy.copy()
    if not opt.get("lny", False) and ("bcox" in opt or "lnskew_w" in opt):
        s["Y"] = s["E_Y"]
    lny = opt.pop("lny", False)
    r = wbsae.sim_h3(s, "Y", X, "HID", matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=5, bsrep=1,
                     aggids=[0], plines=[pline], lny=lny, seed=2, **opt)
    col = "avg_fgt0" + pline_name(pline)
    assert r.estimates[col].between(0, 1).all()
    assert r.estimates["Mean"].between(5, 60).all()


def test_sim_h3_plinevar_and_errors(small_svy, small_census, small_pop):
    pline = float(small_pop["pvar"].iloc[0])
    base = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=4, bsrep=0, aggids=[0], lny=True)
    r = wbsae.sim_h3(small_svy, "Y", X, "HID", plinevar="pvar", **base)
    r2 = wbsae.sim_h3(small_svy, "Y", X, "HID", plines=[pline], **base)
    np.testing.assert_allclose(r.estimates["avg_fgt0_pvar"], r2.estimates["avg_fgt0" + pline_name(pline)])
    with pytest.raises(ValueError):
        wbsae.sim_h3(small_svy, "Y", X, "HID", plinevar="pvar", plines=[1], **base)
    with pytest.raises(ValueError):
        wbsae.sim_h3(small_svy, "Y", X, "HID", plines=[pline], bcox=True, lnskew=True, **base)
    with pytest.raises(ValueError):
        wbsae.sim_h3(small_svy, "Y", X, "HID", plines=[pline], benchmarklevel=2, **base)
    with pytest.raises(ValueError):
        wbsae.sim_h3(small_svy, "Y", X, "HID", plines=[pline], benchmarklevel=2, bmindicator="gini", wbm="hhsize",
                     **base)


def test_sim_h3_s2s(small_svy, small_census, pline):
    s = pd.concat([small_svy, small_svy.iloc[:6].assign(HID=99999.0, hhid=small_svy["hhid"].iloc[:6] + 1e6)])
    base = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=3, bsrep=1, aggids=[0],
                plines=[pline], lny=True)
    with pytest.raises(ValueError):
        wbsae.sim_h3(s, "Y", X, "HID", **base)
    r = wbsae.sim_h3(s, "Y", X, "HID", s2s_spec=True, **base)
    assert r.estimates.shape[0] == 80


def test_benchmarking_matches_direct(small_svy, small_census, pline):
    bml = 2
    r = wbsae.sim_h3(small_svy, "Y", X, "HID", matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=6,
                     bsrep=2, aggids=[0], plines=[pline], lny=True, seed=4, benchmarklevel=bml,
                     bmindicator="fgt0 mean", wbm="hhsize")
    e = r.estimates
    sfx = pline_name(pline)
    for c in ("bm_fgt0" + sfx, "bm_Mean", "mse_bm_fgt0" + sfx, "mse_bm_Mean"):
        assert c in e.columns
    g = np.trunc(e["Unit"] / 10 ** bml)
    agg = (e["bm_fgt0" + sfx] * e["nIndividuals"]).groupby(g).sum() / e["nIndividuals"].groupby(g).sum()
    aggm = (e["bm_Mean"] * e["nIndividuals"]).groupby(g).sum() / e["nIndividuals"].groupby(g).sum()
    sg = np.trunc(small_svy["HID"] / 10 ** bml)
    direct = (small_svy["E_Y"] < pline).groupby(sg).mean()
    directm = small_svy["E_Y"].groupby(sg).mean()
    np.testing.assert_allclose(agg.loc[direct.index], direct, rtol=1e-10)
    np.testing.assert_allclose(aggm.loc[directm.index], directm, rtol=1e-10)


# ------------------------------------------------------------ REML EB

def test_sim_reml(small_svy, small_census, pline, small_pop):
    kw = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=10, bsrep=3, aggids=[0, 4],
              indicators="fgt0 fgt1", plines=[pline], lny=True, seed=8)
    r = wbsae.sim_reml(small_svy, "Y", X, "HID", **kw)
    e = r.estimates
    sfx = pline_name(pline)
    assert list(e.columns[:6]) == ["MC", "BS", "Unit", "nIndividuals", "nHHLDs", "Mean"]
    assert "mse_avg_fgt1" + sfx in e.columns and (e["mse_avg_fgt0" + sfx] > 0).any()
    nat = e.loc[e["Unit"] == 0, "avg_fgt0" + sfx].iloc[0]
    assert nat == pytest.approx(np.mean(small_pop["E_Y"] <= pline), abs=0.04)
    rc = wbsae.sim_reml(small_svy, "Y", X, "HID", complex=True, pwsurvey="weights", **kw)
    assert not np.allclose(rc.estimates["avg_fgt0" + sfx], e["avg_fgt0" + sfx])
    with pytest.raises(ValueError):
        wbsae.sim_reml(small_svy, "Y", X, "HID", appendsvy=True, complex=True, **kw)
    with pytest.raises(ValueError):
        wbsae.sim_reml(small_svy, "Y", X, "HID", **{**kw, "indicators": "fgt0 gini"}, appendsvy=True)
    with pytest.raises(ValueError):
        wbsae.sim_reml(small_svy, "Y", X, "HID", **{**kw, "uniqid": None})
    with pytest.raises(ValueError):
        wbsae.sim_reml(small_svy, "Y", X, "HID", appendsvy=True, **{**kw, "plines": None}, plinevar="pvar")


def test_sim_reml_appendsvy_formula(small_svy, small_census, pline):
    kw = dict(matin=small_census, pwcensus="hhsize", uniqid="hhid", mcrep=6, bsrep=0, aggids=[0, 4],
              indicators="fgt0", plines=[pline], lny=True, seed=9)
    base = wbsae.sim_reml(small_svy, "Y", X, "HID", **kw).estimates
    app = wbsae.sim_reml(small_svy, "Y", X, "HID", appendsvy=True, **kw).estimates
    col = "avg_fgt0" + pline_name(pline)
    d = direct_indicators(small_svy.sort_values(["HID", "hhid"])["E_Y"].to_numpy(), np.ones(len(small_svy)),
                          small_svy.sort_values(["HID", "hhid"])["HID"].to_numpy(), [0, 4], "fgt0", [pline])
    m = base.merge(d, on="Unit", suffixes=("", "_s"))
    expect = (m[col] * m["nIndividuals"] + m[col + "_s"] * m["nIndividuals_s"]) / (m["nIndividuals"] + m["nIndividuals_s"])
    got = app.set_index("Unit").loc[m["Unit"], col].to_numpy()
    np.testing.assert_allclose(got, expect.to_numpy(), rtol=1e-12)
    assert (app.set_index("Unit").loc[m["Unit"], "nIndividuals"].to_numpy() ==
            (m["nIndividuals"] + m["nIndividuals_s"]).to_numpy()).all()


def test_sim_reml2(small_svy, small_census, pline):
    r = wbsae.sim_reml2(small_svy, "Y", X, "HID", 2, matin=small_census, pwcensus="hhsize", uniqid="hhid",
                        mcrep=8, bsrep=2, aggids=[0, 2], indicators="fgt0 fgt1 ge1", plines=[pline], lny=True,
                        seed=10)
    e = r.estimates
    assert e.shape[0] == 80 + 8
    assert r.model.fit.twofold
    assert (e["mse_avg_ge1"] >= 0).all()
    ra = wbsae.sim_reml2(small_svy, "Y", X, "HID", 2, matin=small_census, pwcensus="hhsize", uniqid="hhid",
                         mcrep=4, bsrep=1, aggids=[0], indicators="fgt0", plines=[pline], lny=True, appendsvy=True)
    assert (ra.estimates["nIndividuals"] > 50).all()


# ------------------------------------------------------------ auto + dispatcher

def test_stepvif_and_selection():
    rng = np.random.default_rng(0)
    n = 500
    a, b, c = rng.normal(size=(3, n))
    d = pd.DataFrame(dict(a=a, b=b, c=c, ab=a + b + rng.normal(0, 0.01, n)))
    keep = wbsae.stepvif(d, ["a", "b", "c", "ab"], np.ones(n), 5)
    assert "c" in keep and len(keep) == 3
    v = wbsae.vif(d[["a", "b", "c"]].to_numpy(), np.ones(n))
    assert np.all(v < 1.1)
    from wbsae.auto import select_forward_aic, select_stepwise
    d["y"] = 1 + 2 * d["a"] - d["c"] + rng.normal(0, 0.5, n)
    assert set(select_forward_aic(d, "y", ["a", "b", "c"], np.ones(n))) == {"a", "c"}
    assert set(select_stepwise(d, "y", ["a", "b", "c"], np.ones(n), 0.05)) == {"a", "c"}


def test_model_auto(svy):
    rng = np.random.default_rng(1)
    s = svy.assign(noise=rng.normal(size=len(svy)))
    for meth in ("vselect", "stepwise"):
        a = wbsae.model_auto(s, "Y", ["x1", "x2", "noise"], "HID", method=meth, verbose=False)
        assert "x2" in a.xvarlist
        assert (a.model.coef_table("gls").drop(index="_cons")["p_value"] <= 0.05).all()


def test_sim_auto(small_svy, small_census, pline):
    out = wbsae.sim_auto(small_svy, "Y", X, "HID", matin=small_census, pwcensus="hhsize", uniqid="hhid",
                         rep=2, aggids=[4], plines=[pline], zvar=["x1"])
    assert {"varest", "ebest", "eta", "epsilon", "bootstrap", "hetero", "group", "eta_var"} <= set(out.columns)
    assert out["group"].nunique() >= 10


def test_dispatcher(svy):
    m = wbsae.sae("model", "h3", svy, "Y", X, "HID")
    assert m.varest == "h3"
    with pytest.raises(ValueError):
        wbsae.sae("model", "nope")
