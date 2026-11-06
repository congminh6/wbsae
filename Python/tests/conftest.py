import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

import wbsae  # noqa: E402
import stata_fx  # noqa: E402

# All test data come from Stata (Stata/fixtures/make_test_fixtures.do), so the R and Python
# suites run on the same households. Nothing below draws random numbers.
CENSUS_VARS = ["x1", "x2", "z1", "uno", "hhsize", "pvar", "weights"]


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: statistical comparison with Stata's Monte Carlo runs")


def pytest_report_header(config):
    m = stata_fx.FX / "manifest.txt"
    return "Stata fixtures: " + (m.read_text().splitlines()[2] if m.exists() else f"MISSING ({stata_fx.FX})")


@pytest.fixture(scope="session")
def pop():
    return stata_fx.read("pop_main")


@pytest.fixture(scope="session")
def svy():
    return stata_fx.read("svy_main")


@pytest.fixture(scope="session")
def pline(pop):
    return float(pop["pvar"].iloc[0])


@pytest.fixture(scope="session")
def census(pop, tmp_path_factory):
    path = str(tmp_path_factory.mktemp("cen") / "census.wbsae")
    wbsae.data_import(pop, CENSUS_VARS, "HID", "hhid", path, verbose=False)
    return path


@pytest.fixture(scope="session")
def small_pop():
    """Small population for the slower bootstrap tests."""
    return stata_fx.read("pop_small")


@pytest.fixture(scope="session")
def small_svy():
    return stata_fx.read("svy_small")


@pytest.fixture(scope="session")
def small_census(small_pop, tmp_path_factory):
    path = str(tmp_path_factory.mktemp("scen") / "census_small.wbsae")
    wbsae.data_import(small_pop, CENSUS_VARS, "HID", "hhid", path, verbose=False)
    return path


@pytest.fixture(scope="session")
def aux():
    """Plain random vectors from Stata for tests that need 'some numbers'."""
    return stata_fx.read("auxvec")
