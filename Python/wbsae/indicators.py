"""Poverty and inequality indicators by hierarchical aggregation level.

This replaces both the Mata on-the-fly indicator code (running sums by
panel) and the PovcPlugin DLL used by the Stata package.

Indicators (welfare y, weight w, poverty line z):
    fgt0, fgt1, fgt2 : sum w*1[y<=z]*(1-y/z)^a / sum w
    ge0  (MLD)       : ln(mean) - sum w ln y / sum w
    ge1  (Theil)     : sum w y ln y / sum w y - ln(mean)
    ge2              : 0.5*(sum w y^2 / sum w / mean^2 - 1)
    gini             : 'fastgini' formula on y sorted within the unit

Aggregation: for each value a in ``aggids`` the unit id is trunc(area/10^a).
When an aggregation level contains a single unit it is labelled Unit 0
(national), exactly like the Stata code.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from ._utils import pline_name, trunc_id

FGT_NAMES = ("fgt0", "fgt1", "fgt2")
GE_NAMES = ("ge0", "ge1", "ge2")
ALL_INDICATORS = FGT_NAMES + GE_NAMES + ("gini",)


def parse_indicators(indicators) -> tuple[list, list, bool]:
    """Split the indicators() option into fgt, ge and gini lists (Stata order kept)."""
    if indicators is None or (isinstance(indicators, (list, tuple)) and len(indicators) == 0):
        inds = ["fgt0"]
    elif isinstance(indicators, str):
        inds = indicators.split()
    else:
        inds = list(indicators)
    inds = [str(i).lower() for i in inds]
    inds = [i for i in inds if i != "mean"]          # Mean is always produced (Stata ignores "mean")
    if not inds:
        inds = []
    bad = [i for i in inds if i not in ALL_INDICATORS]
    if bad:
        raise ValueError(f"Unknown indicator(s): {bad}. Allowed: {ALL_INDICATORS}")
    fgt = [i for i in inds if i in FGT_NAMES]
    ge = [i for i in inds if i in GE_NAMES]
    gini = "gini" in inds
    return fgt, ge, gini


class AggPlan:
    """Pre-computed grouping of target-population rows for each aggregation level."""

    def __init__(self, area: np.ndarray, aggids: Sequence[float]):
        area = np.asarray(area, dtype=float)
        self.n = area.shape[0]
        self.aggids = sorted(float(a) for a in aggids)
        if not self.aggids:
            raise ValueError("aggids() must contain at least one value")
        self.codes: List[np.ndarray] = []
        self.units: List[np.ndarray] = []
        self.nhh: List[np.ndarray] = []
        self.G: List[int] = []
        for a in self.aggids:
            uniq, codes = np.unique(trunc_id(area, a), return_inverse=True)
            if uniq.shape[0] < 2:
                uniq = np.array([0.0])
                codes = np.zeros(self.n, dtype=int)
            self.codes.append(codes)
            self.units.append(uniq)
            self.nhh.append(np.bincount(codes, minlength=uniq.shape[0]).astype(float))
            self.G.append(uniq.shape[0])
        self.level = np.concatenate([np.full(g, i) for i, g in enumerate(self.G)])
        self.unit = np.concatenate(self.units)
        self.nHHLDs = np.concatenate(self.nhh)
        self.nrows = int(sum(self.G))


def indicator_names(fgt: Sequence[str], plines: Sequence, ge: Sequence[str], gini: bool) -> List[str]:
    names = ["Mean"]
    for pl in plines:
        for ind in fgt:
            names.append("avg_" + ind + pline_name(pl))
    for ind in ge:
        names.append("avg_" + ind)
    if gini:
        names.append("avg_gini")
    return names


def _gini_by(codes: np.ndarray, y: np.ndarray, w: np.ndarray, G: int) -> np.ndarray:
    order = np.lexsort((y, codes))
    c, ys, ws = codes[order], y[order], w[order]
    xw = ys * ws
    cs = np.cumsum(xw)
    starts = np.searchsorted(c, np.arange(G), side="left")
    offset = np.where(starts > 0, cs[np.maximum(starts - 1, 0)], 0.0)
    rxw = cs - offset[c] - xw / 2.0
    num = np.bincount(c, weights=rxw * ws, minlength=G)
    den = np.bincount(c, weights=xw, minlength=G)
    sw = np.bincount(c, weights=ws, minlength=G)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 1.0 - 2.0 * ((num / den) / sw)


def compute_block(y: np.ndarray, w: np.ndarray, plan: AggPlan, fgt: Sequence[str],
                  plines: Sequence, pline_values: Optional[Dict] = None,
                  ge: Sequence[str] = (), gini: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Indicators of one welfare vector for every unit of every aggregation level.

    Returns (nIndividuals[rows], values[rows, k]) where the k columns follow
    ``indicator_names``.  ``plines`` holds numbers (constant lines) or names of
    poverty-line vectors given in ``pline_values``."""
    y = np.asarray(y, dtype=float).copy()
    w = np.asarray(w, dtype=float).copy()
    bad = ~np.isfinite(y)
    if bad.any():          # missing welfare -> excluded (weight 0)
        y[bad] = 0.0
        w[bad] = 0.0
    wy = w * y
    nind, cols = [], []
    sums = []
    for li, codes in enumerate(plan.codes):
        G = plan.G[li]
        sw = np.bincount(codes, weights=w, minlength=G)
        swy = np.bincount(codes, weights=wy, minlength=G)
        sums.append((sw, swy))
        nind.append(sw)
    with np.errstate(invalid="ignore", divide="ignore"):
        cols.append(np.concatenate([swy / sw for sw, swy in sums]))
        for pl in plines:
            z = pline_values[pl] if isinstance(pl, str) else float(pl)
            poor = (y <= z) & ~bad
            rgap = 1.0 - y / z
            for ind in fgt:
                a = int(ind[-1])
                contrib = w * poor * (rgap ** a if a > 0 else 1.0)
                col = []
                for li, codes in enumerate(plan.codes):
                    col.append(np.bincount(codes, weights=contrib, minlength=plan.G[li]) / sums[li][0])
                cols.append(np.concatenate(col))
        if ge:
            lny = np.where(bad, 0.0, np.log(np.where(bad, 1.0, y)))
            for ind in ge:
                col = []
                for li, codes in enumerate(plan.codes):
                    G = plan.G[li]
                    sw, swy = sums[li]
                    mean = swy / sw
                    if ind == "ge0":
                        s = np.bincount(codes, weights=w * lny, minlength=G)
                        col.append(-(s / sw) + np.log(mean))
                    elif ind == "ge1":
                        s = np.bincount(codes, weights=wy * lny, minlength=G)
                        col.append(s / swy - np.log(mean))
                    else:
                        s = np.bincount(codes, weights=wy * y, minlength=G)
                        col.append(0.5 * ((mean ** -2.0) * (s / sw) - 1.0))
                cols.append(np.concatenate(col))
        if gini:
            col = [_gini_by(codes, y, w, plan.G[li]) for li, codes in enumerate(plan.codes)]
            cols.append(np.concatenate(col))
    return np.concatenate(nind), np.column_stack(cols)


class SimAccumulator:
    """Running mean / variance (Welford) of indicator blocks across simulations."""

    def __init__(self, plan: AggPlan, names: List[str]):
        self.plan = plan
        self.names = names
        self.n = 0
        self.nind = None
        self.mean = np.zeros((plan.nrows, len(names)))
        self.m2 = np.zeros((plan.nrows, len(names)))

    def add(self, nind: np.ndarray, vals: np.ndarray) -> None:
        self.n += 1
        if self.nind is None:
            self.nind = nind.copy()
        d = vals - self.mean
        self.mean += d / self.n
        self.m2 += d * (vals - self.mean)

    def frame(self, se: bool = True, se_prefix: str = "se_") -> pd.DataFrame:
        p = self.plan
        out = pd.DataFrame({"nSim": float(self.n), "Unit": p.unit, "nHHLDs": p.nHHLDs,
                            "nIndividuals": self.nind})
        for j, nm in enumerate(self.names):
            out[nm] = self.mean[:, j]
        if se:
            with np.errstate(invalid="ignore"):
                sd = np.sqrt(self.m2 / (self.n - 1)) if self.n > 1 else np.full_like(self.m2, np.nan)
            for j, nm in enumerate(self.names):
                out["StdErr" if nm == "Mean" else se_prefix + nm[4:]] = sd[:, j]
        out["_level"] = p.level
        out = out.sort_values(["Unit", "_level"], kind="stable").reset_index(drop=True)
        return out


def direct_indicators(y, w, area, aggids, indicators=("fgt0",), plines=(), pline_values=None) -> pd.DataFrame:
    r"""Indicators of one welfare vector at several aggregation levels.

    Computes the mean and the requested indicators of a single welfare vector, for example
    direct survey estimates.

    Parameters
    ----------
    y : array-like
        Welfare.
    w : array-like
        Weights.
    area : array-like
        Hierarchical numeric area identifier.
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : sequence of str, default ("fgt0",)
        Indicators.
    plines : sequence, default ()
        Numeric poverty lines, or names of entries of ``pline_values``.
    pline_values : dict, optional
        Poverty-line vectors keyed by name.

    Returns
    -------
    pandas.DataFrame
        ``Unit``, ``nHHLDs``, ``nIndividuals`` (sum of weights), ``Mean`` and ``avg_*``.

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> d = wbsae.direct_indicators(svy["E_Y"], svy["hhsize"], svy["HID"], aggids=[2],
    ...                             indicators=["fgt0", "gini"], plines=[16.5])
    >>> len(d)
    10
    """
    fgt, ge, gini = parse_indicators(indicators)
    plan = AggPlan(np.asarray(area, dtype=float), aggids)
    names = indicator_names(fgt, plines, ge, gini)
    nind, vals = compute_block(np.asarray(y, float), np.asarray(w, float), plan, fgt, plines,
                               pline_values, ge, gini)
    out = pd.DataFrame({"Unit": plan.unit, "nHHLDs": plan.nHHLDs, "nIndividuals": nind})
    for j, nm in enumerate(names):
        out[nm] = vals[:, j]
    return out


# ---- scalar helpers mirroring the Mata library (_fFGT, _fGE, _fGini) ----

def fgt(y, z, w=None, alpha: int = 0) -> float:
    r"""Foster-Greer-Thorbecke index of a welfare vector.

    Parameters
    ----------
    y : array-like
        Welfare.
    z : float or array-like
        Poverty line.
    w : array-like, optional
        Weights.
    alpha : int, default 0
        0 headcount, 1 poverty gap, 2 severity.

    Returns
    -------
    float
        :math:`\sum w\,1(y < z)((z-y)/z)^\alpha / \sum w` (Mata ``_fFGT``). The simulation
        functions count :math:`y \le z` as poor, as in Stata.

    See Also
    --------
    ge, gini, direct_indicators

    Examples
    --------
    >>> import wbsae
    >>> wbsae.fgt([5, 10, 20, 40], 15)
    0.5
    """
    y = np.asarray(y, float)
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    v = (y < z) * (((z - y) / z) ** alpha)
    return float(np.sum(w * v) / np.sum(w))


def ge(y, w=None, alpha: float = 0) -> float:
    r"""Generalized entropy index of a welfare vector.

    Parameters
    ----------
    y : array-like
        Welfare.
    w : array-like, optional
        Weights.
    alpha : float, default 0
        0 mean log deviation, 1 Theil index, 2 half the squared coefficient of variation.

    Returns
    -------
    float

    See Also
    --------
    fgt, gini

    Examples
    --------
    >>> import wbsae
    >>> round(wbsae.ge([1, 1, 1, 1], alpha=1), 12)
    0.0
    """
    y = np.asarray(y, float)
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    m = np.sum(w * y) / np.sum(w)
    r = y / m
    if alpha == 0:
        return float(-np.sum(w * np.log(r)) / np.sum(w))
    if alpha == 1:
        return float(np.sum(w * np.log(r) * r) / np.sum(w))
    return float((1 / (alpha * (alpha - 1))) * np.sum(w * (r ** alpha - 1)) / np.sum(w))


def stata_pctile(x, p, w=None) -> float:
    r"""Percentile as computed by Stata's ``summarize, detail`` and ``_pctile``.

    Use it to define poverty lines as percentiles exactly as in Stata.

    Parameters
    ----------
    x : array-like
        Values.
    p : float
        Percentile (0-100).
    w : array-like, optional
        Analytic weights.

    Returns
    -------
    float

    Notes
    -----
    With :math:`W_i` the cumulative weight of the sorted data and :math:`P = W_n p/100`: :math:`x_1`
    if :math:`W_1 > P`; :math:`(x_i + x_{i+1})/2` if :math:`W_i = P`; :math:`x_{i+1}` if
    :math:`W_i < P < W_{i+1}`.

    Examples
    --------
    >>> import wbsae
    >>> wbsae.stata_pctile([1, 2, 3, 4], 50)
    2.5
    """
    x = np.asarray(x, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w)
    x, w = x[ok], w[ok]
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    W = np.cumsum(w)
    P = W[-1] * p / 100.0
    i = int(np.searchsorted(W, P, side="left"))
    if i >= x.size - 1:
        return float(x[-1])
    if np.isclose(W[i], P, rtol=1e-12, atol=0):
        return float((x[i] + x[i + 1]) / 2)
    return float(x[i])


def gini(y, w=None) -> float:
    r"""Gini coefficient of a welfare vector.

    Parameters
    ----------
    y : array-like
        Welfare.
    w : array-like, optional
        Weights.

    Returns
    -------
    float

    See Also
    --------
    fgt, ge

    Examples
    --------
    >>> import wbsae
    >>> round(wbsae.gini([1, 1, 1, 1]), 12)
    0.0
    """
    y = np.asarray(y, float)
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    return float(_gini_by(np.zeros(y.shape[0], dtype=int), y, w, 1)[0])
