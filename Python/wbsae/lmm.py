"""First stage of the ELL / Henderson III (CensusEB) methodology.

Port of the Stata ``povmap`` first stage and the Mata functions
``_s2cs_base0``, ``_f_s2sc_estall_eb``, ``_f_henderson_p1``, ``_ell_sigeta``,
``_f_hh_gls2``, ``_f_ebmatch`` and ``_f_hhech``.

Steps
  1. Weighted OLS of y on X (beta model).
  2. Variance decomposition of the OLS residuals into a location effect
     (sigma_eta^2) and a household error (sigma_eps^2), either with
     Henderson's method III adapted to survey weights (``varest='h3'``) or
     with the ELL estimator (``varest='ell'``).
  3. Optional alpha model for heteroskedasticity (Harvey-type logistic model
     of the squared household residuals on Z, yhat*Z and yhat^2*Z).
  4. Feasible GLS of the beta model (Van der Weide, 2014).
  5. Empirical best predictors of the location effects (EB) or simple
     area means of the GLS residuals (no EB).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from ._utils import as_list, check_method, group_codes, invsym, rmcoll
from .ols import OLSResult, VCE_CODES, wols


# --------------------------------------------------------------------------
# core numerical pieces
# --------------------------------------------------------------------------

def _panel_sums(M: np.ndarray, starts: np.ndarray) -> np.ndarray:
    """Sum rows of M within contiguous panels starting at ``starts``."""
    return np.add.reduceat(M, starts, axis=0)


def henderson3(y, X, w, codes, starts, ehat):
    """Henderson method III with survey weights (Mata ``_f_henderson_p1``, EB=1).

    Returns dict with sigma2eps, sigma2eta, epshat (scaled household residuals)
    and uhat (scaled area effects)."""
    G = starts.shape[0]
    sumw = np.add.reduceat(w, starts)
    sumw2 = np.add.reduceat(w * w, starts)
    sw2 = np.sum(sumw2 / sumw)
    ybar = np.add.reduceat(w * y, starts) / sumw
    ydm = y - ybar[codes]
    xbar = _panel_sums(w[:, None] * X, starts) / sumw[:, None]
    xdm = X - xbar[codes]
    scale = np.maximum(np.abs(X).max(axis=0), 1.0)
    nonzero = ~np.all(np.abs(xdm) <= 1e-12 * scale, axis=0)
    xdm = xdm[:, nonzero]
    sxdmw = invsym(xdm.T @ (w[:, None] * xdm))
    sxdmw2 = xdm.T @ ((w ** 2)[:, None] * xdm)
    yxdmw = (w * ydm) @ xdm
    sxw = invsym(X.T @ (w[:, None] * X))
    sxw2 = X.T @ ((w ** 2)[:, None] * X)
    sse = np.sum(w * ydm ** 2) - yxdmw @ sxdmw @ yxdmw
    t2 = np.trace(sxdmw @ sxdmw2)
    t3 = np.trace(sxw @ sxw2)
    t4 = np.trace(sxw @ (xbar.T @ ((sumw ** 2)[:, None] * xbar)))
    W = np.sum(w)
    s2e = sse / (W - sw2 - t2)
    xwy = X.T @ (w * y)
    s2u = (np.sum(w * y ** 2) - xwy @ sxw @ xwy - (W - t3) * s2e) / (W - t4)
    gamma = s2u / (s2u + s2e * (sumw2 / sumw ** 2))
    ebar = np.add.reduceat(w * ehat, starts) / sumw
    ge = gamma * ebar
    utilde = ge - ge.mean()
    epst = ehat - utilde[codes]
    epst = epst - epst.mean()
    with np.errstate(invalid="ignore"):
        epshat = epst * (np.sqrt(s2e) / np.std(epst, ddof=1))
        uhat = utilde * (np.sqrt(s2u) / np.std(utilde, ddof=1)) if G > 1 else utilde
    return dict(sigma2eps=float(s2e), sigma2eta=float(s2u), epshat=epshat, uhat=uhat)


def ell_sigeta(res, w, codes, starts):
    """ELL estimator of sigma_eta^2 and its sampling variance (Mata ``_ell_sigeta``)."""
    nc = np.diff(np.append(starts, res.shape[0])).astype(float)
    sumw = np.add.reduceat(w, starts)
    wc = sumw / np.sum(w)
    ucdot = np.add.reduceat(w * res, starts) / sumw
    ech = res - ucdot[codes]
    mech = np.add.reduceat(ech, starts) / nc
    tau2c = np.add.reduceat((ech - mech[codes]) ** 2, starts) / (nc * (nc - 1))
    mu = np.sum(wc * ucdot) / np.sum(wc)
    num1 = np.sum(wc * (ucdot - mu) ** 2)
    num2 = np.sum(wc * tau2c * (1 - wc))
    den = np.sum(wc * (1 - wc))
    s2 = max((num1 - num2) / den, 0.0)
    v = np.sum(2 * (((wc / den) ** 2) * (s2 ** 2 + tau2c ** 2 + 2 * s2 * tau2c)
                    + (((wc * (1 - wc)) / den) ** 2) * ((tau2c ** 2) / (nc - 1))))
    return float(s2), float(v)


def alpha_sigma(zb_exp, maxA, var_r):
    """Household error variance implied by the alpha model (PovMap formula)."""
    B = zb_exp
    return maxA * (B / (1 + B)) + 0.5 * var_r * ((maxA * (B * (1 - B))) / ((1 + B) ** 3))


def gls_hh(y, X, w, sige2, s2u, codes, starts, bs=False):
    """Feasible GLS with survey weights (Mata ``_f_hh_gls2``).

    Per area: Omega = diag(sige2/w) + (sum w / sum w^2) * s2u * J, inverted in
    closed form (Sherman-Morrison)."""
    d = sige2 / w
    u = 1.0 / d
    sumw = np.add.reduceat(w, starts)
    sumw2 = np.add.reduceat(w * w, starts)
    c = s2u * sumw / sumw2
    su = np.add.reduceat(u, starts)
    g = c / (1.0 + c * su)
    SX = _panel_sums(u[:, None] * X, starts)
    Sy = np.add.reduceat(u * y, starts)
    CX = u[:, None] * X - (g[codes] * u)[:, None] * SX[codes]
    Cy = u * y - g[codes] * u * Sy[codes]
    xtwex = X.T @ CX
    xtwey = X.T @ Cy
    if bs:
        beta = invsym(xtwex) @ xtwey
        return beta, None, y - X @ beta
    SCX = _panel_sums(CX, starts)
    xtwewx = CX.T @ (sige2[:, None] * CX) + s2u * (SCX.T @ SCX)
    inv = invsym(xtwex)
    beta = inv @ xtwey
    V = inv @ xtwewx @ inv
    return beta, V, y - X @ beta


def eb_match(s2u, w, sige2, codes, starts, area_ids, res):
    """EB location effects (Mata ``_f_ebmatch``): returns (table[area, eta, var], res - eta)."""
    p = w / sige2
    P = np.add.reduceat(p, starts)
    alf = p / P[codes]
    sumw = np.add.reduceat(w, starts)
    sumw2 = np.add.reduceat(w * w, starts)
    gam = s2u / (s2u + sumw2 / (sumw * P))
    eta = gam * np.add.reduceat(res * alf, starts)
    var = s2u - gam ** 2 * (s2u + np.add.reduceat(sige2 * alf ** 2, starts))
    return np.column_stack([area_ids, eta, var]), res - eta[codes]


def hh_ech(res, w, codes, starts, area_ids):
    """Area means of residuals without EB (Mata ``_f_hhech``)."""
    eta = np.add.reduceat(w * res, starts) / np.add.reduceat(w, starts)
    return np.column_stack([area_ids, eta]), res - eta[codes]


@dataclass
class CoreFit:
    ols: OLSResult
    alpha: Optional[OLSResult]
    sigma_eta2: float
    sigma_eps2: float
    eta_ratio: float
    var_sigma_eta2: float
    maxA: float
    varr: float
    sige2: np.ndarray
    b_gls: np.ndarray
    V_gls: Optional[np.ndarray]
    loc: np.ndarray             # EB: [area, eta, var]  no EB: [area, eta]
    eps: np.ndarray             # household residuals after removing location effect
    alfa_dep: Optional[np.ndarray]
    yhat_ols: np.ndarray


def build_zn(yhs, z, yh, yh2):
    parts = []
    if z is not None and z.shape[1] > 0:
        parts.append(z)
    if yh is not None and yh.shape[1] > 0:
        parts.append(yhs[:, None] * yh)
    if yh2 is not None and yh2.shape[1] > 0:
        parts.append((yhs ** 2)[:, None] * yh2)
    if not parts:
        return None
    zn = np.column_stack(parts)
    return np.column_stack([zn, np.ones(zn.shape[0])])


def estimate_all(y, X, w, codes, starts, area_ids, z=None, yh=None, yh2=None,
                 varest="h3", vce=1, EB=True, bs=False) -> CoreFit:
    """One full first-stage fit on data sorted by area (Mata ``_f_s2sc_estall_eb``)."""
    o = wols(y, X, w, codes, vce, bs)
    yhs = X @ o.b
    zn = build_zn(yhs, z, yh, yh2)
    alpha = None
    maxA = varr = np.nan
    lhslog = None
    if varest == "h3":
        H = henderson3(y, X, w, codes, starts, o.resid)
        s2u, s2e = H["sigma2eta"], H["sigma2eps"]
        var_s2u = np.nan
        if zn is not None:
            ech = H["epshat"]
            maxA = 1.05 * np.max(ech ** 2)
            with np.errstate(divide="ignore"):
                lhslog = np.log((ech ** 2) / (maxA - ech ** 2))
            alpha = wols(lhslog, zn, w, codes, vce, bs)
            varr = alpha.mse
            sige2 = alpha_sigma(np.exp(zn @ alpha.b), maxA, varr)
            sige2 = s2e * (sige2 / np.mean(sige2))
        else:
            sige2 = np.full(y.shape[0], o.mse - s2u)
    elif varest == "ell":
        s2u, var_s2u = ell_sigeta(o.resid, w, codes, starts)
        s2e = o.mse - s2u
        if zn is not None:
            nc = np.diff(np.append(starts, y.shape[0])).astype(float)
            m = np.add.reduceat(o.resid, starts) / nc
            ech = o.resid - m[codes]
            ech = ech * (np.sqrt(s2e) / np.std(ech, ddof=1))
            maxA = 1.05 * np.max(ech ** 2)
            with np.errstate(divide="ignore"):
                lhslog = np.log((ech ** 2) / (maxA - ech ** 2))
            alpha = wols(lhslog, zn, w, codes, vce, bs)
            varr = alpha.mse
            sige2 = alpha_sigma(np.exp(zn @ alpha.b), maxA, varr)
        else:
            sige2 = np.full(y.shape[0], s2e)
    else:
        raise ValueError("Either H3 or ELL method must be specified (varest='h3' or 'ell')")
    b_gls, V_gls, gres = gls_hh(y, X, w, sige2, s2u, codes, starts, bs)
    if EB:
        loc, eps = eb_match(s2u, w, sige2, codes, starts, area_ids, gres)
    else:
        loc, eps = hh_ech(gres, w, codes, starts, area_ids)
    return CoreFit(o, alpha, float(s2u), float(s2e), float(s2u / o.mse), float(var_s2u),
                   float(maxA), float(varr), sige2, b_gls, V_gls, loc, eps, lhslog, yhs)


# --------------------------------------------------------------------------
# data preparation (povmap housekeeping)
# --------------------------------------------------------------------------

@dataclass
class Prepared:
    y: np.ndarray
    X: np.ndarray                  # with constant as last column
    w: np.ndarray
    z: Optional[np.ndarray]
    yh: Optional[np.ndarray]
    yh2: Optional[np.ndarray]
    area: np.ndarray
    codes: np.ndarray
    starts: np.ndarray
    area_ids: np.ndarray
    index: np.ndarray              # original row labels (sorted order)
    xvars: List[str]
    zvars: List[str]
    yhatvars: List[str]
    yhat2vars: List[str]
    psu: Optional[np.ndarray]
    uid: np.ndarray
    n_dropped_small: int = 0


def _cols(df, names):
    if not names:
        return None
    return np.column_stack([df[n].to_numpy(dtype=float) for n in names])


def prepare(data: pd.DataFrame, y: str, x: Sequence[str], area: str, weights=None,
            zvar=None, yhat=None, yhat2=None, uniqid=None, psu=None,
            min_obs: int = 3, verbose: bool = True) -> Prepared:
    x = as_list(x)
    zvar, yhat, yhat2 = sorted(as_list(zvar)), as_list(yhat), as_list(yhat2)
    one_yhat = yhat == ["_one"]
    one_yhat2 = yhat2 == ["_one"]
    yhat = [] if one_yhat else sorted(yhat)
    yhat2 = [] if one_yhat2 else sorted(yhat2)
    df = data.copy()
    if isinstance(weights, str):
        wcol = weights
    elif weights is None:
        df["__w__"] = 1.0
        wcol = "__w__"
    else:
        df["__w__"] = np.asarray(weights, dtype=float)
        wcol = "__w__"
    # areas with fewer than min_obs observations are removed (count over all rows passed)
    cnt = df.groupby(area, dropna=False)[area].transform("size")
    small = (cnt < min_obs).to_numpy()
    if verbose:
        print(f"WARNING: {int(small.sum())} observations removed due to less than "
              f"{min_obs} observations in the cluster.")
    df = df.loc[~small]
    needed = [y] + x + zvar + yhat + yhat2 + [area, wcol]
    if psu:
        needed.append(psu)
    touse = df[needed].notna().all(axis=1)
    df = df.loc[touse]
    if uniqid is None:
        df["__uid__"] = np.arange(df.shape[0], dtype=float)
        uid = "__uid__"
    else:
        uid = uniqid
        if df.duplicated([area, uid]).any():
            raise ValueError("Identifier not unique at cluster level, please provide unique identifier")
    df = df.sort_values([area, uid], kind="mergesort")
    X0 = _cols(df, x)
    if X0 is None:
        raise ValueError("At least one explanatory variable is required")
    kept, _ = rmcoll(X0, x)
    kept = sorted(kept)
    X = np.column_stack([_cols(df, kept), np.ones(df.shape[0])])
    w = df[wcol].to_numpy(dtype=float)
    areas = df[area].to_numpy(dtype=float)
    codes, area_ids, starts = group_codes(areas)
    z = _cols(df, zvar)
    yh = np.ones((df.shape[0], 1)) if one_yhat else _cols(df, yhat)
    yh2 = np.ones((df.shape[0], 1)) if one_yhat2 else _cols(df, yhat2)
    psuv = df[psu].to_numpy(dtype=float) if psu else None
    return Prepared(df[y].to_numpy(dtype=float), X, w, z, yh, yh2, areas, codes, starts,
                    area_ids, df.index.to_numpy(), kept, zvar,
                    ["_one"] if one_yhat else yhat, ["_one"] if one_yhat2 else yhat2,
                    psuv, df[uid].to_numpy(dtype=float), int(small.sum()))


# --------------------------------------------------------------------------
# user facing model result
# --------------------------------------------------------------------------

@dataclass
class LMMResult:
    r"""First-stage fit returned by :func:`fit_lmm`, :func:`model_h3` and :func:`model_ell`.

    Attributes
    ----------
    varest : str
        ``"h3"`` or ``"ell"``.
    xvar, zvar, yhat, yhat2 : list of str
        Model variables.
    fit : CoreFit
        Internal estimates: ``sigma_eta2``, ``sigma_eps2``, ``eta_ratio``, ``var_sigma_eta2``,
        household variances ``sige2``, location effects ``loc`` and residuals ``eps``.
    vce : str
        OLS variance estimator.
    ebest : bool
        Whether EB location effects were computed.
    alfatest : pandas.DataFrame or None
        ``<prefix>_alfa`` and ``<prefix>_xb`` when ``alfatest`` was given.
    b_gls, V_gls, b_beta, V_beta, b_alpha, V_alpha
        Coefficients and variance matrices of the GLS, OLS and alpha models (pandas objects).
    """
    varest: str
    xvar: List[str]
    zvar: List[str]
    yhat: List[str]
    yhat2: List[str]
    fit: CoreFit
    prep: Prepared
    vce: str
    ebest: bool
    alfatest: Optional[pd.DataFrame] = None
    extra: Dict = field(default_factory=dict)

    # ---- Stata e() style accessors ----
    @property
    def bnames(self):
        return self.xvar + ["_cons"]

    @property
    def anames(self):
        nm = list(self.zvar)
        nm += ["yhat"] if self.yhat == ["_one"] else [v + "_yhat" for v in self.yhat]
        nm += ["yhat2"] if self.yhat2 == ["_one"] else [v + "_yhat2" for v in self.yhat2]
        return nm + ["_cons"]

    @property
    def b_gls(self) -> pd.Series:
        return pd.Series(self.fit.b_gls, index=self.bnames)

    @property
    def V_gls(self) -> pd.DataFrame:
        return pd.DataFrame(self.fit.V_gls, index=self.bnames, columns=self.bnames)

    @property
    def b_beta(self) -> pd.Series:
        return pd.Series(self.fit.ols.b, index=self.bnames)

    @property
    def V_beta(self) -> pd.DataFrame:
        return pd.DataFrame(self.fit.ols.V, index=self.bnames, columns=self.bnames)

    @property
    def b_alpha(self) -> Optional[pd.Series]:
        return None if self.fit.alpha is None else pd.Series(self.fit.alpha.b, index=self.anames)

    @property
    def V_alpha(self) -> Optional[pd.DataFrame]:
        if self.fit.alpha is None:
            return None
        return pd.DataFrame(self.fit.alpha.V, index=self.anames, columns=self.anames)

    def scalars(self) -> Dict[str, float]:
        r"""Diagnostics and variance components (Stata ``e()`` scalars).

        Returns
        -------
        dict
            ``rmse_beta``, ``r2_beta``, ``F_beta``, ``r2a_beta``, ``N_beta``, ``dfm_beta``,
            ``eta_ratio``, ``eta_var``, ``eps_var``; ``var_eta_var`` (ELL); and ``rmse_alpha``,
            ``r2_alpha``, ``F_alpha``, ``r2a_alpha``, ``N_alpha``, ``dfm_alpha`` with an alpha model.
        """
        f = self.fit
        out = dict(rmse_beta=f.ols.rmse, r2_beta=f.ols.r2, F_beta=f.ols.F, r2a_beta=f.ols.r2_a,
                   N_beta=f.ols.N, dfm_beta=f.ols.df_m, eta_ratio=f.eta_ratio,
                   eta_var=f.sigma_eta2, eps_var=f.sigma_eps2)
        if self.varest == "ell":
            out["var_eta_var"] = f.var_sigma_eta2
        if f.alpha is not None:
            a = f.alpha
            out.update(rmse_alpha=a.rmse, r2_alpha=a.r2, F_alpha=a.F, r2a_alpha=a.r2_a,
                       N_alpha=a.N, dfm_alpha=a.df_m)
        return out

    def coef_table(self, which="gls") -> pd.DataFrame:
        r"""Coefficient table.

        Parameters
        ----------
        which : {"gls", "ols", "alpha"}, default "gls"
            Final GLS model, OLS beta model, or alpha model.

        Returns
        -------
        pandas.DataFrame
            ``coef``, ``std_err``, ``z``, ``p_value`` (normal approximation, as in Stata).
        """
        from scipy.stats import norm
        if which == "gls":
            b, V, nm = self.fit.b_gls, self.fit.V_gls, self.bnames
        elif which == "ols":
            b, V, nm = self.fit.ols.b, self.fit.ols.V, self.bnames
        else:
            if self.fit.alpha is None:
                raise ValueError("No alpha model was estimated")
            b, V, nm = self.fit.alpha.b, self.fit.alpha.V, self.anames
        se = np.sqrt(np.diag(V))
        zz = b / se
        return pd.DataFrame({"coef": b, "std_err": se, "z": zz, "p_value": 2 * norm.sf(np.abs(zz))},
                            index=nm)

    def predict_xb(self, data: pd.DataFrame) -> np.ndarray:
        r"""Linear prediction :math:`x'\hat\beta_{GLS}` for a data frame.

        Parameters
        ----------
        data : pandas.DataFrame
            Data containing the covariates.

        Returns
        -------
        numpy.ndarray
        """
        X = np.column_stack([data[v].to_numpy(dtype=float) for v in self.xvar] + [np.ones(len(data))])
        return X @ self.fit.b_gls

    def summary(self) -> str:
        r"""Stata-style display of the OLS, alpha and GLS models, diagnostics and variance components.

        Returns
        -------
        str
        """
        s = self.scalars()
        lines = ["OLS model:", self.coef_table("ols").to_string()]
        if self.fit.alpha is not None:
            lines += ["", "Alpha model:", self.coef_table("alpha").to_string()]
        lines += ["", "GLS model:", self.coef_table("gls").to_string(), "",
                  "Model settings", "-" * 61, f"Error decomposition{'':31}{self.varest.upper()}", "",
                  "Beta model diagnostics", "-" * 61,
                  f"Number of observations = {s['N_beta']}", f"Adjusted R-squared = {s['r2a_beta']:.6g}",
                  f"R-squared = {s['r2_beta']:.6g}", f"Root MSE = {s['rmse_beta']:.6g}",
                  f"F-stat = {s['F_beta']:.6g}"]
        if self.fit.alpha is not None:
            lines += ["", "Alpha model diagnostics", "-" * 61,
                      f"Number of observations = {s['N_alpha']}", f"Adjusted R-squared = {s['r2a_alpha']:.6g}",
                      f"R-squared = {s['r2_alpha']:.6g}", f"Root MSE = {s['rmse_alpha']:.6g}",
                      f"F-stat = {s['F_alpha']:.6g}"]
        lines += ["", "Model parameters", "-" * 61,
                  f"Sigma ETA sq.                               = {s['eta_var']:.6g}",
                  f"Ratio of sigma eta sq over MSE              = {s['eta_ratio']:.6g}",
                  f"Variance of epsilon                         = {s['eps_var']:.6g}"]
        if self.varest == "ell":
            lines.append(f"Sampling variance of Sigma eta sq.          = {s['var_eta_var']:.6g}")
        return "\n".join(lines)

    def __repr__(self):
        return self.summary()


def fit_lmm(data: pd.DataFrame, y: str, x: Sequence[str], area: str, weights=None,
            varest: str = "h3", zvar=None, yhat=None, yhat2=None, vce: Optional[str] = None,
            new: bool = True, ebest: bool = True, uniqid=None, psu=None, alfatest: Optional[str] = None,
            method: Optional[str] = None, rep: int = 0, bootstrap: bool = False,
            matbeta: Optional[str] = None, seed: Optional[int] = 123456789,
            verbose: bool = False) -> LMMResult:
    r"""Fit the first stage of ELL or Henderson III (``sae model lmm/h3/ell``).

    Runs OLS, decomposes the residuals into location effects and household errors, optionally fits
    an alpha model for heteroskedastic errors, and re-estimates the coefficients by feasible GLS.

    Parameters
    ----------
    data : pandas.DataFrame
        Survey data.
    y : str
        Name of the dependent variable.
    x : list of str
        Covariate names (a constant is always added).
    area : str
        Area (cluster) variable of the location effect.
    weights : str or array-like, optional
        Survey weights, as a column name or a vector (Stata analytic weights, ``[aw=]``).
    varest : {"h3", "ell"}
        Variance decomposition: Henderson method III (Van der Weide 2014) or ELL (Elbers,
        Lanjouw and Lanjouw 2003).
    zvar : list of str, optional
        Variables entering the alpha (heteroskedasticity) model directly.
    yhat : list of str, optional
        Alpha-model variables interacted with the OLS linear prediction; ``["_one"]`` adds the
        prediction itself.
    yhat2 : list of str, optional
        As ``yhat``, interacted with the squared linear prediction.
    vce : {"robust", "cluster", "ell", "none"}, optional
        Variance estimator of the OLS and alpha models. Default ``"robust"`` when ``new`` is true,
        ``"ell"`` otherwise.
    new : bool, default True
        Use the defaults of the current Stata commands (``new`` option).
    ebest : bool, default True
        Compute empirical-best location effects and their variances (needed by CensusEB).
    uniqid : str, optional
        Household identifier (orders the data reproducibly).
    psu : str, optional
        Primary sampling unit for bootstrap draws (nested in ``area``).
    alfatest : str, optional
        Prefix of two variables returned in ``result.alfatest``: the dependent variable of the
        alpha model (``<prefix>_alfa``) and the OLS prediction (``<prefix>_xb``), aligned with the
        rows of ``data``. Requires an alpha model.
    method : str, optional
        Stata's matrix inversion method (``"invsym"``, ``"cholinv"``, ``"cholinv_la"``,
        ``"luinv"``, ``"luinv_la"``). Checked but without effect: GLS matrices are inverted in
        closed form, which gives the same numbers.
    rep : int, default 0
        If positive, also draw ``rep`` sets of second-stage parameters.
    bootstrap : bool, default False
        Draw them by cluster bootstrap (forced for H3).
    matbeta : str, optional
        ``.npz`` path where the drawn parameters are saved (Stata ``matbeta()``).
    seed : int, default 123456789
        Random seed for the parameter draws.
    verbose : bool, default False
        Print the estimation results.
    Returns
    -------
    LMMResult
        Fitted model. ``b_gls``, ``V_gls`` (GLS), ``b_beta``, ``V_beta`` (OLS), ``b_alpha``,
        ``V_alpha`` (alpha model); methods :meth:`~wbsae.LMMResult.coef_table`,
        :meth:`~wbsae.LMMResult.scalars`, :meth:`~wbsae.LMMResult.summary` and
        :meth:`~wbsae.LMMResult.predict_xb`; ``fit`` holds the variance components, household
        variances, location effects and residuals.

    Notes
    -----
    The model is :math:`y_{ch} = x_{ch}'\beta + \eta_c + \varepsilon_{ch}`. OLS residuals are
    decomposed into location effects and household errors by Henderson III or ELL. With an alpha
    model, :math:`\ln(e^2/(A - e^2))`, :math:`A = 1.05 \max(e^2)`, is regressed on the alpha
    variables and household variances are obtained with the delta-method correction (rescaled to
    average :math:`\sigma^2_\varepsilon` under H3). :math:`\beta` is then re-estimated by
    feasible GLS with survey weights. A negative :math:`\sigma^2_\eta` raises an error. On the
    same data, the estimates equal Stata's to every displayed digit.

    References
    ----------
    .. [1] Elbers, C., Lanjouw, J. O. and Lanjouw, P. (2003). Micro-level estimation of poverty and
       inequality. *Econometrica*, 71(1), 355-364.
    .. [2] Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
       models with heteroskedasticity and sampling weights. *World Bank Policy Research Working
       Paper* 7028.
    .. [3] Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
       bootstraps. *Journal of Statistical Computation and Simulation*, 91(16), 3304-3357.

    See Also
    --------
    model_h3, model_ell, sim_h3, sim_ell

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> m = wbsae.fit_lmm(svy, "Y", ["x1", "x2"], "HID", varest="h3")
    >>> m.coef_table("gls").columns.tolist()
    ['coef', 'std_err', 'z', 'p_value']
    """
    varest = varest.lower()
    if varest not in ("h3", "ell"):
        raise ValueError("Either H3 or ELL method must be specified")
    check_method(method)
    vce = (vce or ("robust" if new else "ell")).lower()
    if vce not in VCE_CODES:
        raise ValueError("Either vce(robust), vce(cluster), vce(ell) or vce(none) can be specified")
    prep = prepare(data, y, x, area, weights, zvar, yhat, yhat2, uniqid, psu, verbose=verbose)
    fit = estimate_all(prep.y, prep.X, prep.w, prep.codes, prep.starts, prep.area_ids, prep.z,
                       prep.yh, prep.yh2, varest, VCE_CODES[vce], ebest, bs=False)
    if fit.sigma_eta2 < 0:
        raise ValueError("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
    if fit.sigma_eps2 < 0:
        raise ValueError("Your variance of epsilon value is negative, please revise the model")
    res = LMMResult(varest, prep.xvars, prep.zvars, prep.yhatvars, prep.yhat2vars, fit, prep, vce, ebest)
    if alfatest and fit.alfa_dep is not None:
        res.alfatest = pd.DataFrame({f"{alfatest}_alfa": fit.alfa_dep, f"{alfatest}_xb": fit.yhat_ols},
                                    index=prep.index).reindex(data.index)
    if rep > 0:
        # povmap stage(first) with rep() / matbeta(): draw the simulation parameters
        from .sim_ell import draw_parameters
        res.extra["params"] = draw_parameters(res, rep, bootstrap=bootstrap, seed=seed)
        if matbeta:
            save_parameters(res.extra["params"], matbeta)
    if verbose:
        print(res.summary())
    return res


def save_parameters(params, path: str) -> str:
    """Write drawn parameters (Stata matbeta(): asim, sigma, v_sigma, maxA, varr, bsim, sigma_eps) to .npz."""
    np.savez(path, bsim=np.vstack([p["b"] for p in params]),
             asim=np.vstack([p["a"] for p in params]) if params[0]["a"] is not None else np.empty((0, 0)),
             sigma=np.array([p["s2u"] for p in params], float), maxA=np.array([p["maxA"] for p in params], float),
             varr=np.array([p["varr"] for p in params], float), sigma_eps=np.array([p["s2e"] for p in params], float))
    return path


# --------------------------------------------------------------------------
# cluster bootstrap of the first stage (povmap boots==1)
# --------------------------------------------------------------------------

def bootstrap_fits(prep: Prepared, varest: str, vce: int, EB: bool, reps: int,
                   rng: np.random.Generator, max_retry: int = 100) -> List[CoreFit]:
    """Re-estimate the first stage on ``reps`` cluster bootstrap samples.

    Clusters are PSU x area groups when a PSU is supplied, otherwise areas
    (Stata: ``bsample, cluster(__hsyk0_0)``).  Resampled copies of the same
    area are pooled into one area when re-estimating, as in Stata."""
    if prep.psu is not None:
        o = np.lexsort((prep.psu, prep.area))
        runs = 1 + int(np.sum(prep.psu[o][1:] != prep.psu[o][:-1]))
        if runs < prep.area_ids.size:
            raise ValueError("Your specified PSU variable is at a higher level than your cluster variable")
        key = pd.MultiIndex.from_arrays([prep.psu, prep.area])
        cl_codes = pd.factorize(key)[0]
    else:
        cl_codes = prep.codes
    order = np.argsort(cl_codes, kind="stable")
    ccodes, _, cstarts = group_codes(cl_codes[order])
    cends = np.append(cstarts[1:], order.size)
    G = cstarts.size
    fits: List[CoreFit] = []
    tries = 0
    while len(fits) < reps:
        pick = rng.integers(0, G, G)
        rows = np.concatenate([order[cstarts[g]:cends[g]] for g in pick])
        rows = rows[np.argsort(prep.area[rows], kind="stable")]
        codes, ids, starts = group_codes(prep.area[rows])
        sub = lambda M: None if M is None else M[rows]
        f = estimate_all(prep.y[rows], prep.X[rows], prep.w[rows], codes, starts, ids,
                         sub(prep.z), sub(prep.yh), sub(prep.yh2), varest, vce, EB, bs=True)
        if f.sigma_eta2 < 0:
            tries += 1
            if tries > max_retry:
                raise RuntimeError("Please try a different PSU or select a different seed number.")
            continue
        fits.append(f)
    return fits
