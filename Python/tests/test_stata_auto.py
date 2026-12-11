"""`sae model auto`: its selection steps against Stata.

sae 2.2.4 does not ship sae_model_auto.ado and the GitHub version stops with a Mata error, so the
command as a whole has no Stata reference. make_test_fixtures.do records its two building blocks:
the VIFs of the Mata function _f_vif_mata and the variables kept by `stepwise, pr(): regress [aw=]`.
"""
import numpy as np
import pytest

from wbsae.auto import select_stepwise, vif

import stata_fx as fx

AUTOX = ["x1", "x2", "z1", "x9", "x1z", "x2z", "x12"]


@pytest.fixture(scope="module")
def auto_data(small_svy):
    d = small_svy.copy()
    d["x1z"] = d["x1"] * d["z1"]
    d["x2z"] = d["x2"] * d["z1"]
    d["x12"] = d["x1"] * d["x2"]
    return d


@pytest.fixture(scope="module")
def expected():
    return fx.read("expected_auto").set_index("name")


def test_vif_matches_stata(auto_data, expected):
    ours = vif(auto_data[AUTOX].to_numpy(float), auto_data["w"].to_numpy(float))
    st = np.array([expected.loc[f"vif:{v}", "value"] for v in AUTOX])
    np.testing.assert_allclose(ours, st, rtol=1e-9)


@pytest.mark.parametrize("pr", ["0.05", "0.3"])
def test_stepwise_selection_matches_stata(auto_data, expected, pr):
    kept = select_stepwise(auto_data, "Y", AUTOX, auto_data["w"].to_numpy(float), float(pr))
    stata = [v for v in expected.loc[f"stepwise:{pr}", "text"].split() if v != "_cons"]
    assert sorted(kept) == sorted(stata)
