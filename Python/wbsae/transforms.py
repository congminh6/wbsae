"""Zero-skewness transformations of the dependent variable.

* ``bcskew0``  - Box-Cox transform (x^L - 1)/L with L chosen so skewness is 0
                 (Stata's ``bcskew0``).
* ``lnskew0``  - log-shift transform ln(+/-x - k) with k chosen so skewness is 0
                 (Stata's ``lnskew0``); ``weights`` gives the weighted version
                 shipped with the package as ``lnskew0w``.

Stata solves both with its own Newton iterations stopping when |skewness| <
0.001; here the root is found to machine precision, so the returned lambda / k
can differ from Stata's in the 3rd-4th decimal.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq


def wskew(x: np.ndarray, w: np.ndarray | None = None) -> float:
    """Skewness as reported by Stata's ``summarize, detail`` (aweights allowed)."""
    x = np.asarray(x, dtype=float)
    w = np.ones_like(x) if w is None else np.asarray(w, dtype=float)
    m = np.sum(w * x) / np.sum(w)
    d = x - m
    m2 = np.sum(w * d ** 2) / np.sum(w)
    m3 = np.sum(w * d ** 3) / np.sum(w)
    return m3 / m2 ** 1.5


def boxcox(x, lam: float) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if abs(lam) < 1e-12:
        return np.log(x)
    return (x ** lam - 1.0) / lam


def inv_boxcox(y, lam: float) -> np.ndarray:
    """Mata ``_unbcsk``: (y*L + 1)^(1/L)."""
    y = np.asarray(y, dtype=float)
    if abs(lam) < 1e-12:
        return np.exp(y)
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        return (y * lam + 1.0) ** (1.0 / lam)


@dataclass
class BCResult:
    values: np.ndarray
    lam: float
    skewness: float


def bcskew0(x, weights=None) -> BCResult:
    r"""Zero-skewness Box-Cox transformation (Stata ``bcskew0``).

    Finds :math:`\lambda` such that :math:`(x^\lambda - 1)/\lambda` has zero skewness. Used by the
    ``bcox`` option of the simulation functions.

    Parameters
    ----------
    x : array-like
        Strictly positive values (non-finite values are kept as NaN).
    weights : array-like, optional
        Weights for the skewness.

    Returns
    -------
    BCResult
        ``values`` (transformed array), ``lam`` (:math:`\lambda`) and ``skewness``.

    Notes
    -----
    The root is found to machine precision. Stata stops iterating when the absolute skewness is
    below 0.001, so its :math:`\lambda` may differ in the third or fourth significant digit.

    See Also
    --------
    lnskew0

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> b = wbsae.bcskew0(pop["E_Y"].to_numpy())
    >>> abs(b.skewness) < 1e-8
    True
    """
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(x)
    xo = x[ok]
    w = None if weights is None else np.asarray(weights, dtype=float)[ok]
    if np.any(xo <= 0):
        raise ValueError("bcskew0: the variable must be strictly positive. "
                         "I cannot transform the dependent variable. Please revise.")
    f = lambda L: wskew(boxcox(xo, L), w)
    lo, hi = -2.0, 2.0
    flo, fhi = f(lo), f(hi)
    it = 0
    while flo * fhi > 0 and it < 30:
        lo, hi = lo * 1.6, hi * 1.6
        flo, fhi = f(lo), f(hi)
        it += 1
    if flo * fhi > 0 or not np.isfinite(flo * fhi):
        raise ValueError("I cannot transform the dependent variable. Please revise.")
    lam = brentq(f, lo, hi, xtol=1e-12)
    out = np.full_like(x, np.nan)
    out[ok] = boxcox(xo, lam)
    return BCResult(out, float(lam), float(f(lam)))


@dataclass
class LnSkewResult:
    values: np.ndarray
    gamma: float       # k in ln(sign*x - k), Stata's r(gamma)
    sign: int          # +1: ln(x - k); -1: ln(-x - k)
    skewness: float


def lnskew0(x, weights=None) -> LnSkewResult:
    r"""Zero-skewness log-shift transformation (Stata ``lnskew0`` / ``lnskew0w``).

    Finds :math:`k` such that :math:`\ln(\pm x - k)` has zero (optionally weighted) skewness. Used by
    the ``lnskew`` and ``lnskew_w`` options. The sign is negative for negatively skewed data.

    Parameters
    ----------
    x : array-like
        Values (non-finite values are kept as NaN).
    weights : array-like, optional
        Weights (``lnskew0w``).

    Returns
    -------
    LnSkewResult
        ``values``, ``gamma`` (:math:`k`, Stata's ``r(gamma)``), ``sign`` and ``skewness``.

    Notes
    -----
    Solved to machine precision (Stata stops at \|skewness\| < 0.001).

    See Also
    --------
    bcskew0

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> l = wbsae.lnskew0(pop["E_Y"].to_numpy())
    >>> l.sign
    1
    """
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(x)
    xo = x[ok]
    if xo.size < 3:
        raise ValueError("lnskew0: insufficient observations")
    w = np.ones_like(xo) if weights is None else np.asarray(weights, dtype=float)[ok]
    mn, mx = xo.min(), xo.max()
    if mn == mx:
        raise ValueError("lnskew0: no variance")
    rng = mx - mn
    z = (xo - mn) / rng                 # standardized to [0, 1]
    sign = 1
    if wskew(xo, w) < 0:
        z = -z                          # [-1, 0], minimum is -1
        sign = -1
    zmin = z.min()
    # parametrize gamma = zmin - exp(t);  t -> -inf : gamma -> zmin (left skew)
    f = lambda t: wskew(np.log(z - (zmin - np.exp(t))), w)
    lo, hi = -25.0, 25.0
    flo, fhi = f(lo), f(hi)
    if not (flo < 0 < fhi or fhi < 0 < flo):
        raise ValueError("I cannot transform the dependent variable. Please revise.")
    t = brentq(f, lo, hi, xtol=1e-13)
    g_std = zmin - np.exp(t)
    gamma = sign * mn + g_std * rng      # Stata: m1*min0 + gamma*range
    out = np.full_like(x, np.nan)
    out[ok] = np.log(sign * xo - gamma)
    return LnSkewResult(out, float(gamma), sign, float(f(t)))


def inv_lnskew(y, gamma: float, sign: int = 1) -> np.ndarray:
    """Inverse of ln(sign*x - k): x = sign*(exp(y) + k)  (Mata ``_unlnsk`` for sign=+1)."""
    with np.errstate(over="ignore"):
        return sign * (np.exp(np.asarray(y, dtype=float)) + gamma)


class Transform:
    """Book-keeping of the dependent-variable transformation used by the EB routines.

    Mirrors the lny / bcox / lnskew logic of the Stata code:
      * lny only               : model y = ln(welfare)        -> welfare = exp(y)
      * bcox (+/- lny)          : model y = BC(lhs, L)          -> lhs = unBC(y); welfare = exp(lhs) if lny
      * lnskew (+/- lny)        : model y = ln(welfare - k)     -> welfare = exp(y) + k
    """

    def __init__(self, lny: bool = False, bcox: bool = False, lnskew: bool = False,
                 lam: float | None = None, sign: int = 1):
        if bcox and lnskew:
            raise ValueError("lnskew option can't be used with bcox option")
        self.lny, self.bcox, self.lnskew = bool(lny), bool(bcox), bool(lnskew)
        self.lam = lam
        self.sign = sign

    @classmethod
    def fit(cls, lhs: np.ndarray, lny=False, bcox=False, lnskew=False, weights=None):
        """Estimate the transformation on the survey dependent variable.

        Returns (Transform, transformed lhs)."""
        tr = cls(lny, bcox, lnskew)
        lhs = np.asarray(lhs, dtype=float)
        if bcox:
            r = bcskew0(lhs)
            tr.lam = r.lam
            return tr, r.values
        if lnskew:
            base = np.exp(lhs) if lny else lhs
            r = lnskew0(base, weights)
            tr.lam, tr.sign = r.gamma, r.sign
            return tr, r.values
        return tr, lhs

    def to_welfare(self, y: np.ndarray) -> np.ndarray:
        """Model scale -> welfare scale (used for indicators)."""
        y = np.asarray(y, dtype=float)
        with np.errstate(over="ignore", invalid="ignore"):
            if self.lnskew:
                return inv_lnskew(y, self.lam, self.sign)
            if self.bcox:
                v = inv_boxcox(y, self.lam)
                return np.exp(v) if self.lny else v
            return np.exp(y) if self.lny else y

    def to_model(self, welfare: np.ndarray) -> np.ndarray:
        """Welfare scale -> model scale (used to rebuild bootstrap survey y)."""
        welfare = np.asarray(welfare, dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            if self.lnskew:
                return np.log(self.sign * welfare - self.lam)
            if self.bcox:
                base = np.log(welfare) if self.lny else welfare
                return boxcox(base, self.lam)
            return np.log(welfare) if self.lny else welfare
