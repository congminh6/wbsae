import numpy as np
import pandas as pd
import pytest

from naive import gini_fast
from wbsae import indicators as I
from wbsae.transforms import (Transform, bcskew0, boxcox, inv_boxcox, inv_lnskew, lnskew0, wskew)
from wbsae._utils import pline_name, rmcoll, strofreal, strtoname


# ------------------------------------------------------------ transforms

def test_wskew_matches_formula():
    x = np.array([1.0, 2, 3, 10])
    m = x.mean()
    assert wskew(x) == pytest.approx(np.mean((x - m) ** 3) / np.mean((x - m) ** 2) ** 1.5)
    w = np.array([1.0, 1, 1, 2])
    xr = np.array([1.0, 2, 3, 10, 10])          # frequency-weight equivalent
    assert wskew(x, w) == pytest.approx(wskew(xr))


def test_bcskew0_zero_skew_and_inverse():
    rng = np.random.default_rng(0)
    x = rng.lognormal(1, 0.6, 2000)
    r = bcskew0(x)
    assert abs(wskew(r.values)) < 1e-8
    assert abs(r.lam) < 0.2                      # lognormal -> lambda near 0
    np.testing.assert_allclose(inv_boxcox(boxcox(x, r.lam), r.lam), x, rtol=1e-10)
    with pytest.raises(ValueError):
        bcskew0(np.array([-1.0, 2, 3]))


def test_lnskew0_positive_and_negative_skew():
    rng = np.random.default_rng(1)
    x = rng.lognormal(0, 0.8, 3000) + 5
    r = lnskew0(x)
    assert r.sign == 1 and r.gamma < x.min()
    assert abs(wskew(r.values)) < 1e-8
    np.testing.assert_allclose(inv_lnskew(r.values, r.gamma, r.sign), x, rtol=1e-10)
    xn = -x
    rn = lnskew0(xn)
    assert rn.sign == -1
    assert abs(wskew(rn.values)) < 1e-8
    np.testing.assert_allclose(inv_lnskew(rn.values, rn.gamma, rn.sign), xn, rtol=1e-10)


def test_lnskew0_weighted():
    rng = np.random.default_rng(2)
    x = rng.lognormal(0, 0.7, 2000)
    w = rng.uniform(0.5, 3, 2000)
    r = lnskew0(x, w)
    assert abs(wskew(r.values, w)) < 1e-8
    assert abs(wskew(r.values)) > 1e-6          # differs from unweighted


@pytest.mark.parametrize("opts", [dict(lny=True), dict(), dict(bcox=True), dict(lnskew=True),
                                  dict(lnskew=True, lny=True)])
def test_transform_roundtrip(opts):
    rng = np.random.default_rng(3)
    welfare = rng.lognormal(2, 0.5, 500)
    lhs = np.log(welfare) if opts.get("lny") else welfare
    tr, v = Transform.fit(lhs, **opts)
    np.testing.assert_allclose(tr.to_welfare(v), welfare, rtol=1e-8)
    np.testing.assert_allclose(tr.to_model(welfare), v, rtol=1e-8, atol=1e-10)


def test_transform_conflict():
    with pytest.raises(ValueError):
        Transform(bcox=True, lnskew=True)


# ------------------------------------------------------------ utils

def test_names():
    assert strofreal(100) == "100"
    assert strofreal(16.2) == "16.2"
    assert strtoname("16.2") == "_16_2"
    assert pline_name(16.2) == "_16_2"
    assert pline_name("pvar") == "_pvar"


def test_rmcoll_drops_collinear():
    rng = np.random.default_rng(0)
    a = rng.normal(size=50)
    b = rng.normal(size=50)
    X = np.column_stack([a, b, a + 2 * b, np.ones(50) * 3])
    kept, Xk = rmcoll(X, ["a", "b", "c", "k"])
    assert kept == ["a", "b"] and Xk.shape == (50, 2)


# ------------------------------------------------------------ indicators

def _naive_frame(y, w, area, aggids, pl):
    rows = []
    for a in aggids:
        u = np.trunc(area / 10 ** a)
        if np.unique(u).size < 2:
            u = np.zeros_like(u)
        for g in np.unique(u):
            m = u == g
            yy, ww = y[m], w[m]
            mean = np.sum(ww * yy) / ww.sum()
            poor = yy <= pl
            r = dict(Unit=g, nHHLDs=m.sum(), nIndividuals=ww.sum(), Mean=mean,
                     fgt0=np.sum(ww * poor) / ww.sum(),
                     fgt1=np.sum(ww * poor * (1 - yy / pl)) / ww.sum(),
                     fgt2=np.sum(ww * poor * (1 - yy / pl) ** 2) / ww.sum(),
                     ge0=np.log(mean) - np.sum(ww * np.log(yy)) / ww.sum(),
                     ge1=np.sum(ww * yy * np.log(yy)) / np.sum(ww * yy) - np.log(mean),
                     ge2=0.5 * (np.sum(ww * yy ** 2) / ww.sum() / mean ** 2 - 1),
                     gini=gini_fast(yy, ww))
            rows.append(r)
    return pd.DataFrame(rows)


def test_compute_block_vs_naive():
    rng = np.random.default_rng(5)
    area = np.sort(rng.choice([10101, 10102, 10201, 20101, 20102], 400))
    y = rng.lognormal(2, 0.7, 400)
    w = rng.uniform(1, 5, 400)
    pl = 7.0
    out = I.direct_indicators(y, w, area, [0, 2, 4], "fgt0 fgt1 fgt2 ge0 ge1 ge2 gini", plines=[pl])
    out5 = I.direct_indicators(y, w, area, [0, 5], "fgt0", plines=[pl])
    nv = _naive_frame(y, w, area.astype(float), [0, 2, 4], pl)
    sfx = pline_name(pl)
    np.testing.assert_allclose(out["Unit"], nv["Unit"])
    np.testing.assert_allclose(out["nHHLDs"], nv["nHHLDs"])
    np.testing.assert_allclose(out["nIndividuals"], nv["nIndividuals"])
    np.testing.assert_allclose(out["Mean"], nv["Mean"])
    for k in ("fgt0", "fgt1", "fgt2"):
        np.testing.assert_allclose(out["avg_" + k + sfx], nv[k], rtol=1e-12)
    for k in ("ge0", "ge1", "ge2", "gini"):
        np.testing.assert_allclose(out["avg_" + k], nv[k], rtol=1e-10)
    # national level labelled 0
    assert out5["Unit"].iloc[-1] == 0 and out5["nHHLDs"].iloc[-1] == 400


def test_scalar_helpers():
    y = np.array([1.0, 2, 3, 4])
    assert I.gini(y) == pytest.approx(0.25)
    assert I.fgt(y, 3) == pytest.approx(0.5)              # strict < in Mata _fFGT
    assert I.fgt(y, 3, alpha=1) == pytest.approx((2 / 3 + 1 / 3) / 4)
    m = y.mean()
    assert I.ge(y, alpha=0) == pytest.approx(-np.mean(np.log(y / m)))
    assert I.ge(y, alpha=1) == pytest.approx(np.mean(np.log(y / m) * y / m))
    assert I.ge(y, alpha=2) == pytest.approx(0.5 * np.mean((y / m) ** 2 - 1))
    assert I.gini(np.ones(10)) == pytest.approx(0.0, abs=1e-12)


def test_pline_vector_and_missing():
    area = np.array([1, 1, 2, 2.0])
    y = np.array([1.0, np.nan, 3, 5])
    w = np.ones(4)
    plan = I.AggPlan(area, [0])
    nind, vals = I.compute_block(y, w, plan, ["fgt0"], ["pv"], {"pv": np.array([2.0, 2, 4, 4])})
    np.testing.assert_allclose(nind, [1, 2])                  # missing y gets weight 0
    np.testing.assert_allclose(vals[:, 1], [1.0, 0.5])
    assert I.indicator_names(["fgt0"], ["pv", 3.5], ["ge1"], True) == \
        ["Mean", "avg_fgt0_pv", "avg_fgt0_3_5", "avg_ge1", "avg_gini"]


def test_parse_indicators():
    assert I.parse_indicators("FGT0 gini GE2") == (["fgt0"], ["ge2"], True)
    assert I.parse_indicators(None) == (["fgt0"], [], False)
    with pytest.raises(ValueError):
        I.parse_indicators("theil")


def test_accumulator_mean_se():
    plan = I.AggPlan(np.array([1, 1, 2, 2.0]), [0])
    acc = I.SimAccumulator(plan, ["Mean"])
    draws = [np.array([[1.0], [2.0]]), np.array([[3.0], [6.0]]), np.array([[5.0], [7.0]])]
    for d in draws:
        acc.add(np.array([2.0, 2.0]), d)
    fr = acc.frame()
    st = np.stack(draws)[:, :, 0]
    np.testing.assert_allclose(fr["Mean"], st.mean(axis=0))
    np.testing.assert_allclose(fr["StdErr"], st.std(axis=0, ddof=1))
    assert (fr["nSim"] == 3).all()


def test_stata_pctile_and_mean_indicator():
    assert I.stata_pctile(np.arange(1, 20001), 25) == 5000.5          # W_i == P -> average
    assert I.stata_pctile([3, 1, 2], 50) == 2
    assert I.stata_pctile([1, 2, 3, 4], 50, [1, 1, 1, 5]) == 4        # aweights
    assert I.stata_pctile([5.0], 10) == 5.0
    assert I.parse_indicators("mean fgt0") == (["fgt0"], [], False)
