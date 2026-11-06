"""Regression test on the cross-language fixture (the R suite checks the same numbers)."""
import json
import os

import numpy as np
import pandas as pd
import pytest

import wbsae
from wbsae.transforms import bcskew0, lnskew0

FX = os.path.join(os.path.dirname(__file__), "fixtures")


@pytest.fixture(scope="module")
def exp():
    with open(os.path.join(FX, "expected.json")) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def fsvy():
    return pd.read_csv(os.path.join(FX, "survey.csv"))


def test_fixture_models(exp, fsvy):
    m = wbsae.model_h3(fsvy, "Y", ["x1", "x2"], "HID", weights="w", zvar=["z1"], yhat=["x1"], yhat2=["x2"])
    np.testing.assert_allclose(m.fit.b_gls, exp["h3"]["b_gls"], rtol=1e-10)
    np.testing.assert_allclose(m.fit.V_gls.ravel(), exp["h3"]["V_gls"], rtol=1e-9)
    assert m.fit.sigma_eta2 == pytest.approx(exp["h3"]["s2u"], rel=1e-10)
    e = wbsae.model_ell(fsvy, "Y", ["x1", "x2"], "HID", weights="w", zvar=["z1"])
    np.testing.assert_allclose(e.fit.b_gls, exp["ell"]["b_gls"], rtol=1e-10)
    r = wbsae.model_reml(fsvy, "Y", ["x1", "x2"], "HID")
    assert r.fit.loglik == pytest.approx(exp["reml"]["ll"], rel=1e-10)
    assert bcskew0(fsvy["E_Y"].to_numpy()).lam == pytest.approx(exp["transforms"]["bc_lambda"], rel=1e-8)
    assert lnskew0(fsvy["E_Y"].to_numpy()).gamma == pytest.approx(exp["transforms"]["ln_gamma"], rel=1e-8)


def test_fixture_proc(exp):
    p = wbsae.proc_indicators(os.path.join(FX, "ydump.wbsae"), aggids=[0, 1, 4],
                              indicators="fgt0 fgt1 fgt2 ge0 ge1 ge2 gini", plines=[9.0])
    for c, v in exp["proc_ind"].items():
        np.testing.assert_allclose(p[c].to_numpy(), np.asarray(v, float), rtol=1e-12)
    f = wbsae._io.SaeFile(os.path.join(FX, "census.wbsae"))
    assert f.columns == ["HID", "hhid", "hhsize", "pvar", "x1", "x2", "z1"]
