"""Synthetic census / survey generator (the two-fold design of the package's example do-file).

Population of ``n_obs`` households in areas (states) of ``area_size`` and
subareas (PSUs) of ``psu_size``:  Y = 3 + 0.03 x1 - 0.04 x2 + u1 + u2 + e.
Hierarchical ids: HID = 100*(100+dom) + tdom  (dom = area, tdom = subarea within area).
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def make_population(n_obs: int = 20000, area_size: int = 500, psu_size: int = 50,
                    sigma_eta: float = 0.15, sigma_psu: float = 0.07, sigma_eps: float = 0.25,
                    beta=(3.0, 0.03, -0.04), seed: int = 734137) -> pd.DataFrame:
    r"""Simulate a population with a two-fold nested error structure.

    Generates the synthetic census of the Stata package's examples, following Molina and Rao (2010)
    with an additional cluster effect: :math:`Y = \beta_0 + \beta_1 x_1 + \beta_2 x_2 + u_1 + u_2 + e`.

    Parameters
    ----------
    n_obs : int, default 20000
        Number of households.
    area_size : int, default 500
        Households per domain (``dom``).
    psu_size : int, default 50
        Households per cluster; clusters are the small areas ``HID``.
    sigma_eta, sigma_psu, sigma_eps : float
        Standard deviations of the domain effect, cluster effect and household error.
    beta : tuple of float, default (3.0, 0.03, -0.04)
        Coefficients.
    seed : int, default 734137
        Seed of numpy's generator (draws differ from Stata's and R's).

    Returns
    -------
    pandas.DataFrame
        Columns ``dom``, ``tdom``, ``x1``, ``x2``, ``Y`` (log welfare), ``weights``, ``E_Y``
        (welfare), ``HID = 100 * (100 + dom) + tdom``, ``hhid``, ``hhsize`` (= 1), ``uno`` (= 1) and
        ``pvar`` (25th percentile of ``E_Y``).

    See Also
    --------
    make_survey

    Examples
    --------
    >>> from wbsae.simdata import make_population
    >>> pop = make_population(n_obs=5000)
    >>> pop["HID"].nunique()
    100
    """
    rng = np.random.default_rng(seed)
    i = np.arange(n_obs)
    dom = i // area_size + 1
    psu = i // psu_size + 1
    u1 = rng.normal(0, sigma_eta, dom.max())[dom - 1]
    u2 = rng.normal(0, sigma_psu, psu.max())[psu - 1]
    e = rng.normal(0, sigma_eps, n_obs)
    tdom = (psu - 1) % (area_size // psu_size) + 1
    x1 = (rng.uniform(size=n_obs) < (0.2 + 0.4 * dom / 40 + 0.4 * tdom / 10)).astype(float)
    x2 = (rng.uniform(size=n_obs) < 0.2).astype(float)
    Y = beta[0] + beta[1] * x1 + beta[2] * x2 + u1 + u2 + e
    df = pd.DataFrame(dict(dom=dom.astype(float), tdom=tdom.astype(float), x1=x1, x2=x2, Y=Y,
                           weights=rng.uniform(size=n_obs)))
    df["E_Y"] = np.exp(df["Y"])
    df["HID"] = 100 * (100 + df["dom"]) + df["tdom"]
    df["hhid"] = np.arange(1, n_obs + 1, dtype=float)
    df["hhsize"] = 1.0
    df["uno"] = 1.0
    df["pvar"] = float(np.quantile(df["E_Y"], 0.25))
    return df


def make_survey(pop: pd.DataFrame, frac: float = 0.2, by: str = "HID", seed: int = 1) -> pd.DataFrame:
    r"""Draw a stratified simple random sample from a population.

    Samples a fraction of the households of every group without replacement (``sample 20,
    by(HID)`` in the Stata examples), with at least three per group.

    Parameters
    ----------
    pop : pandas.DataFrame
        Population, e.g. from :func:`make_population`.
    frac : float, default 0.2
        Sampling fraction.
    by : str, default "HID"
        Grouping variable.
    seed : int, default 1
        Random seed.

    Returns
    -------
    pandas.DataFrame
        Sampled rows, ordered by ``hhid``.

    Examples
    --------
    >>> from wbsae.simdata import make_population, make_survey
    >>> svy = make_survey(make_population(n_obs=5000), frac=0.2)
    >>> len(svy)
    1000
    """
    rng = np.random.default_rng(seed)
    parts = []
    for _, g in pop.groupby(by, sort=True):
        k = max(int(round(frac * len(g))), 3)
        parts.append(g.iloc[np.sort(rng.choice(len(g), k, replace=False))])
    return pd.concat(parts).sort_values("hhid").reset_index(drop=True)
