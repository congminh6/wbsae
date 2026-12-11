"""REML estimation of nested-error (random intercept) linear mixed models.

Replaces Stata's ``xtmixed y x || area:, reml`` (one-fold) and
``xtmixed y x || area: || subarea:, reml`` (two-fold) used by
``sae model/sim reml`` and ``sae model/sim reml2``.

Model:  y = X b + u1[area] + u2[subarea] + e,   u1~N(0,s1), u2~N(0,s2), e~N(0,se)
(one-fold: s2 = 0).  The covariance matrix is block diagonal by area and is
inverted in closed form (nested Sherman-Morrison), so the restricted
log-likelihood costs O(n) per evaluation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from ._utils import as_list, group_codes, rmcoll


@dataclass
class _Suff:
    """Sufficient statistics for the nested model."""
    XtX: np.ndarray
    Xty: np.ndarray
    yty: float
    nj: np.ndarray          # subarea sizes
    Sxj: np.ndarray         # subarea sums of X
    Syj: np.ndarray         # subarea sums of y
    area_of_j: np.ndarray   # area code of each subarea
    D: int
    n: int
    p: int


def _suff(y, X, area_codes, sub_codes) -> _Suff:
    J = int(sub_codes.max()) + 1
    nj = np.bincount(sub_codes, minlength=J).astype(float)
    Sxj = np.zeros((J, X.shape[1]))
    np.add.at(Sxj, sub_codes, X)
    Syj = np.bincount(sub_codes, weights=y, minlength=J)
    area_of_j = np.zeros(J, dtype=int)
    area_of_j[sub_codes] = area_codes
    return _Suff(X.T @ X, X.T @ y, float(y @ y), nj, Sxj, Syj, area_of_j, int(area_codes.max()) + 1,
                 y.shape[0], X.shape[1])


def _quad(s: _Suff, se, s1, s2):
    """X'V^-1X, X'V^-1y, y'V^-1y and log|V| for the nested model."""
    g = s2 * s.nj / (se + s2 * s.nj) if s2 > 0 else np.zeros_like(s.nj)
    # inner (subarea) part, B = blockdiag(V_j)^-1
    c = g / s.nj
    XBX = (s.XtX - (s.Sxj * c[:, None]).T @ s.Sxj) / se
    XBy = (s.Xty - (s.Sxj * c[:, None]).T @ s.Syj) / se
    yBy = (s.yty - np.sum(c * s.Syj ** 2)) / se
    logdet = s.n * np.log(se) + np.sum(np.log1p(s2 * s.nj / se)) if s2 > 0 else s.n * np.log(se)
    if s1 > 0:
        oneg = (1.0 - g) / se
        t = np.bincount(s.area_of_j, weights=s.nj * oneg, minlength=s.D)
        qx = np.zeros((s.D, s.p))
        np.add.at(qx, s.area_of_j, s.Sxj * oneg[:, None])
        qy = np.bincount(s.area_of_j, weights=s.Syj * oneg, minlength=s.D)
        k = s1 / (1.0 + s1 * t)
        XBX = XBX - (qx * k[:, None]).T @ qx
        XBy = XBy - (qx * k[:, None]).T @ qy
        yBy = yBy - np.sum(k * qy ** 2)
        logdet += np.sum(np.log1p(s1 * t))
    return XBX, XBy, yBy, logdet


def _neg_reml(theta, s: _Suff, twofold: bool):
    se = np.exp(theta[0])
    s1 = np.exp(theta[1])
    s2 = np.exp(theta[2]) if twofold else 0.0
    XVX, XVy, yVy, logdet = _quad(s, se, s1, s2)
    try:
        L = np.linalg.cholesky(XVX)
    except np.linalg.LinAlgError:
        return 1e300
    b = np.linalg.solve(XVX, XVy)
    rVr = yVy - XVy @ b
    ll = -0.5 * (logdet + 2 * np.sum(np.log(np.diag(L))) + rVr + (s.n - s.p) * np.log(2 * np.pi))
    return -ll


@dataclass
class REMLFit:
    beta: np.ndarray
    sigma2_e: float
    sigma2_u: float              # area (one-fold) / large area (two-fold)
    sigma2_u2: float             # subarea variance (two-fold, else 0)
    loglik: float
    converged: bool
    V_beta: np.ndarray
    twofold: bool


def _newton_polish(th, s: _Suff, twofold: bool, steps: int = 8) -> np.ndarray:
    """Newton steps on the REML criterion from the quasi-Newton solution.

    L-BFGS-B with a finite-difference gradient stops with |gradient| ~ 1e-4, i.e. variance
    components ~1e-7 (relative) short of the optimum. A few Newton steps with central-difference
    gradient and Hessian reach it to ~1e-10, the precision of R's nlminb(rel.tol = 1e-14).
    A step is kept only if it does not worsen the criterion."""
    th = np.asarray(th, float)
    if not np.all(np.isfinite(th)):
        return th
    f = lambda t: _neg_reml(t, s, twofold)
    k = th.size
    E = np.eye(k)
    best = f(th)
    for _ in range(steps):
        g = np.array([(f(th + 1e-5 * e) - f(th - 1e-5 * e)) / 2e-5 for e in E])
        H = np.empty((k, k))
        h = 1e-4
        for i in range(k):
            for j in range(i, k):
                a, b = E[i] * h, E[j] * h
                H[i, j] = H[j, i] = (f(th + a + b) - f(th + a - b) - f(th - a + b) + f(th - a - b)) / (4 * h * h)
        try:
            if np.any(np.linalg.eigvalsh(H) <= 0):
                break
            new = th - np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        fn = f(new)
        if not np.isfinite(fn) or fn > best + 1e-12:
            break
        done = np.max(np.abs(new - th)) < 1e-12
        th, best = new, fn
        if done:
            break
    return th


def fit_nested(y, X, area_codes, sub_codes=None, start=None, maxiter: int = 1000) -> REMLFit:
    """REML fit of the one-fold (sub_codes None) or two-fold nested error model."""
    twofold = sub_codes is not None
    if sub_codes is None:
        sub_codes = area_codes
    s_raw = _suff(y, X, area_codes, sub_codes)
    # centred copy for the optimisation: the REML criterion is invariant to
    # y -> y - c and to re-centring the covariates (the constant is in X),
    # and centring removes the cancellation error of the sufficient statistics
    ic = np.all(X == X[:1], axis=0)
    Xc = X - np.where(ic, 0.0, X.mean(axis=0))
    s = _suff(y - y.mean(), Xc, area_codes, sub_codes)
    b0 = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b0
    v = max(np.var(r), 1e-8)
    if start is None:
        start = [np.log(0.7 * v), np.log(0.2 * v)] + ([np.log(0.1 * v)] if twofold else [])
    best = None
    starts = [np.asarray(start, float),
              np.asarray(start, float) + np.array([0.0, -2.0] + ([-2.0] if twofold else []))]
    for st in starts:
        res = minimize(_neg_reml, st, args=(s, twofold), method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-10, eps=1e-7))
        if best is None or res.fun < best.fun:
            best = res
    if not np.isfinite(best.fun):
        best = minimize(_neg_reml, starts[0], args=(s, twofold), method="Nelder-Mead",
                        options=dict(maxiter=4000, xatol=1e-10, fatol=1e-12))
    th = _newton_polish(best.x, s, twofold)
    # convergence: small gradient of the restricted log-likelihood in log-variance scale
    h = 1e-4
    grad = np.array([(_neg_reml(th + h * e, s, twofold) - _neg_reml(th - h * e, s, twofold)) / (2 * h)
                     for e in np.eye(th.size)])
    se, s1 = np.exp(th[0]), np.exp(th[1])
    s2 = np.exp(th[2]) if twofold else 0.0
    XVX, XVy, _, _ = _quad(s_raw, se, s1, s2)
    beta = np.linalg.solve(XVX, XVy)
    # variance components shrunk to the boundary are reported as not converged (Stata flags them)
    conv = (np.isfinite(best.fun) and np.max(np.abs(grad)) < 1e-3 and s1 > 1e-8 * v
            and (not twofold or s2 > 1e-8 * v))
    return REMLFit(beta, float(se), float(s1), float(s2), float(-best.fun), bool(conv),
                   np.linalg.inv(XVX), twofold)


def blups_onefold(y, X, beta, area_codes, s2u, s2e):
    """BLUP of the area effects: gamma_d (ybar_d - xbar_d b)."""
    r = y - X @ beta
    D = int(area_codes.max()) + 1
    n = np.bincount(area_codes, minlength=D).astype(float)
    rbar = np.bincount(area_codes, weights=r, minlength=D) / n
    gam = s2u / (s2u + s2e / n)
    return gam * rbar, gam, n


def blups_twofold(y, X, beta, area_codes, sub_codes, s1, s2, se):
    """BLUPs of the area (u1) and subarea (u2) effects of the two-fold model."""
    r = y - X @ beta
    J = int(sub_codes.max()) + 1
    D = int(area_codes.max()) + 1
    nj = np.bincount(sub_codes, minlength=J).astype(float)
    rbar = np.bincount(sub_codes, weights=r, minlength=J) / nj
    area_of_j = np.zeros(J, dtype=int)
    area_of_j[sub_codes] = area_codes
    gam = s2 / (s2 + se / nj)
    gsum = np.bincount(area_of_j, weights=nj * (1 - gam), minlength=D)
    psi = s1 / (se + s1 * gsum)
    u1 = psi * np.bincount(area_of_j, weights=nj * (1 - gam) * rbar, minlength=D)
    u2 = gam * (rbar - u1[area_of_j])
    return u1, u2, gam, gsum, psi, rbar, area_of_j


@dataclass
class REMLResult:
    r"""REML fit returned by :func:`model_reml` and :func:`model_reml2`.

    Attributes
    ----------
    fit : REMLFit
        ``beta``, ``V_beta``, ``sigma2_u`` (area), ``sigma2_u2`` (subarea, two-fold), ``sigma2_e``,
        ``loglik`` and ``converged``.
    xvar : list of str
        Covariates kept.
    yvar : str
        Dependent variable.
    n, n_areas, n_subareas : int
        Observations, areas and subareas.
    eta, eta2 : pandas.Series or None
        BLUPs of the area and subarea effects for every observation.
    """
    fit: REMLFit
    xvar: List[str]
    yvar: str
    n: int
    n_areas: int
    n_subareas: Optional[int] = None
    eta: Optional[pd.Series] = None        # area BLUP per observation (one-fold) / u1 (two-fold)
    eta2: Optional[pd.Series] = None       # subarea BLUP per observation (two-fold)
    extra: Dict = field(default_factory=dict)

    @property
    def beta(self) -> pd.Series:
        return pd.Series(self.fit.beta, index=self.xvar + ["_cons"])

    def coef_table(self) -> pd.DataFrame:
        r"""Coefficient table (``coef``, ``std_err``, ``z``, ``p_value``).

        Returns
        -------
        pandas.DataFrame
        """
        from scipy.stats import norm
        se = np.sqrt(np.diag(self.fit.V_beta))
        zz = self.fit.beta / se
        return pd.DataFrame({"coef": self.fit.beta, "std_err": se, "z": zz, "p_value": 2 * norm.sf(np.abs(zz))},
                            index=self.xvar + ["_cons"])

    def variance_components(self) -> pd.Series:
        r"""Estimated variances.

        Returns
        -------
        pandas.Series
            ``var(area)``, ``var(subarea)`` (two-fold) and ``var(Residual)``.
        """
        if self.fit.twofold:
            return pd.Series({"var(area)": self.fit.sigma2_u, "var(subarea)": self.fit.sigma2_u2,
                              "var(Residual)": self.fit.sigma2_e})
        return pd.Series({"var(area)": self.fit.sigma2_u, "var(Residual)": self.fit.sigma2_e})

    def summary(self) -> str:
        r"""Display of the REML fit.

        Returns
        -------
        str
        """
        head = (f"Mixed-effects REML regression   Number of obs = {self.n}\n"
                f"Groups: {self.n_areas} areas" + (f", {self.n_subareas} subareas" if self.n_subareas else "") +
                f"\nRestricted log likelihood = {self.fit.loglik:.6f}   converged = {self.fit.converged}\n")
        return head + self.coef_table().to_string() + "\n\n" + self.variance_components().to_string()

    def __repr__(self):
        return self.summary()


def model_reml(data: pd.DataFrame, y: str, x: Sequence[str], area: str, verbose: bool = False) -> REMLResult:
    r"""Fit a one-fold nested error model by REML (``sae model reml``).

    Fits :math:`y_{dh} = x_{dh}'\beta + u_d + e_{dh}` with normal area effects and errors by
    restricted maximum likelihood, the model of the EB method of Molina and Rao (2010). It replaces
    Stata's ``xtmixed ..., reml``.

    Parameters
    ----------
    data : pandas.DataFrame
        Survey data.
    y : str
        Dependent variable.
    x : list of str
        Covariates (collinear ones are dropped).
    area : str
        Area variable.
    verbose : bool, default False
        Print the results.

    Returns
    -------
    REMLResult
        ``beta``, :meth:`~wbsae.REMLResult.coef_table`, :meth:`~wbsae.REMLResult.variance_components`,
        :meth:`~wbsae.REMLResult.summary`, ``eta`` (BLUP of the area effect for every observation) and
        ``fit`` (``sigma2_u``, ``sigma2_e``, ``loglik``, ``converged``, ``V_beta``).

    Notes
    -----
    Survey weights and heteroskedasticity are not part of this model. Estimates agree with Stata's
    ``xtmixed`` to the precision Stata displays; R and Python agree to about :math:`10^{-8}`.

    References
    ----------
    .. [1] Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty indicators.
       *Canadian Journal of Statistics*, 38(3), 369-385.

    See Also
    --------
    sim_reml, model_reml2

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> r = wbsae.model_reml(svy, "Y", ["x1", "x2"], "HID")
    >>> r.variance_components().index.tolist()
    ['var(area)', 'var(Residual)']
    """
    x = as_list(x)
    df = data.loc[data[[y] + x + [area]].notna().all(axis=1)]
    kept, _ = rmcoll(df[x].to_numpy(float), x)
    kept = sorted(kept)
    df = df.sort_values(area, kind="mergesort")
    X = np.column_stack([df[kept].to_numpy(float), np.ones(len(df))])
    yy = df[y].to_numpy(float)
    codes, ids, _ = group_codes(df[area].to_numpy(float))
    f = fit_nested(yy, X, codes)
    u, _, _ = blups_onefold(yy, X, f.beta, codes, f.sigma2_u, f.sigma2_e)
    res = REMLResult(f, kept, y, len(df), ids.size, eta=pd.Series(u[codes], index=df.index).reindex(data.index))
    if verbose:
        print(res.summary())
    return res


def model_reml2(data: pd.DataFrame, y: str, x: Sequence[str], subarea: str, area: int,
                verbose: bool = False) -> REMLResult:
    r"""Fit a two-fold nested error model by REML (``sae model reml2``).

    Fits :math:`y_{djh} = x_{djh}'\beta + u_{1d} + u_{2dj} + e_{djh}` with area and subarea
    random effects (Marhuenda et al. 2017), the model of :func:`sim_reml2`.

    Parameters
    ----------
    data : pandas.DataFrame
        Survey data.
    y : str
        Dependent variable.
    x : list of str
        Covariates.
    subarea : str
        Subarea variable (numeric hierarchical identifier).
    area : int
        Number of digits to drop from ``subarea`` to obtain the area:
        ``area_id = trunc(subarea / 10**area)``.
    verbose : bool, default False
        Print the results.

    Returns
    -------
    REMLResult
        As :func:`model_reml`, with variance components ``var(area)``, ``var(subarea)`` and
        ``var(Residual)`` and BLUPs ``eta`` (area) and ``eta2`` (subarea).

    References
    ----------
    .. [1] Marhuenda, Y., Molina, I., Morales, D. and Rao, J. N. K. (2017). Poverty mapping in small
       areas under a twofold nested error regression model. *Journal of the Royal Statistical
       Society A*, 180(4), 1111-1136.

    See Also
    --------
    sim_reml2, model_reml

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> r = wbsae.model_reml2(svy, "Y", ["x1", "x2"], "HID", 2)
    >>> r.variance_components().index.tolist()
    ['var(area)', 'var(subarea)', 'var(Residual)']
    """
    x = as_list(x)
    df = data.loc[data[[y] + x + [subarea]].notna().all(axis=1)].copy()
    first = df[subarea].iloc[0]
    if len(str(int(first))) < int(area):
        raise ValueError("The digit value for subarea should be less than the number of digits in area()")
    kept, _ = rmcoll(df[x].to_numpy(float), x)
    kept = sorted(kept)
    df["__A__"] = np.trunc(df[subarea].to_numpy(float) / 10.0 ** area)
    df = df.sort_values(["__A__", subarea], kind="mergesort")
    X = np.column_stack([df[kept].to_numpy(float), np.ones(len(df))])
    yy = df[y].to_numpy(float)
    acodes, aids, _ = group_codes(df["__A__"].to_numpy())
    scodes, sids, _ = group_codes(df[subarea].to_numpy(float))
    f = fit_nested(yy, X, acodes, scodes)
    if not f.converged:
        raise RuntimeError("xtmixed of your specified model failed to converge")
    u1, u2, *_ = blups_twofold(yy, X, f.beta, acodes, scodes, f.sigma2_u, f.sigma2_u2, f.sigma2_e)
    res = REMLResult(f, kept, y, len(df), aids.size, sids.size,
                     eta=pd.Series(u1[acodes], index=df.index).reindex(data.index),
                     eta2=pd.Series(u2[scodes], index=df.index).reindex(data.index))
    if verbose:
        print(res.summary())
    return res
