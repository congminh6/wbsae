"""Automatic model selection and batch simulation.

* ``model_auto`` - port of ``sae_model_auto.ado`` (``sae model auto``): VIF
  screening, stepwise (backward, p-value) or forward-AIC selection of the beta
  model, selection of the alpha (heteroskedasticity) model, and iterative
  removal of insignificant GLS coefficients.
* ``sim_auto``   - port of ``sae_sim_auto.ado``: runs ``sim_lmm`` for every
  combination of variance estimator, EB, eta / epsilon drawing, bootstrap and
  heteroskedasticity and stacks the results.
"""
from __future__ import annotations

import itertools
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import as_list, rmcoll
from .lmm import fit_lmm
from .sim_ell import sim_lmm


# ---------------------------------------------------------------- regression helpers

def _wls(y, X, w):
    """aweighted OLS as Stata ``regress [aw=w]`` (weights normalised to sum to n)."""
    n = y.shape[0]
    wn = w * n / w.sum()
    Xc = np.column_stack([X, np.ones(n)]) if X.size else np.ones((n, 1))
    XtWX = Xc.T @ (wn[:, None] * Xc)
    b = np.linalg.solve(XtWX, Xc.T @ (wn * y))
    r = y - Xc @ b
    rss = float(np.sum(wn * r * r))
    k = Xc.shape[1]
    s2 = rss / (n - k)
    V = s2 * np.linalg.inv(XtWX)
    se = np.sqrt(np.diag(V))
    p = 2 * stats.t.sf(np.abs(b / se), n - k)
    ll = -0.5 * n * (np.log(2 * np.pi) + np.log(rss / n) + 1)
    return dict(b=b, p=p, rss=rss, ll=ll, k=k, fitted=Xc @ b)


def vif(X: np.ndarray, w: np.ndarray) -> np.ndarray:
    r"""Variance inflation factors.

    Parameters
    ----------
    X : numpy.ndarray
        Covariates, without the constant.
    w : numpy.ndarray
        Weights.

    Returns
    -------
    numpy.ndarray
        :math:`1/(1 - \bar R^2_j)` from the weighted regression of each column on the others
        (Mata ``_f_vif_mata``).

    See Also
    --------
    stepvif
    """
    n, k = X.shape
    out = np.empty(k)
    for i in range(k):
        others = np.delete(X, i, axis=1)
        Xo = np.column_stack([others, np.ones(n)])
        W = w[:, None]
        b = np.linalg.pinv(Xo.T @ (W * Xo)) @ (Xo.T @ (w * X[:, i]))
        r = X[:, i] - Xo @ b
        ybar = np.sum(w * X[:, i]) / w.sum()
        r2 = 1 - np.sum(w * r * r) / np.sum(w * (X[:, i] - ybar) ** 2)
        ar2 = 1 - ((n - 1) / (n - (k + 1))) * (1 - r2)
        out[i] = 1 / (1 - ar2)
    return out


def stepvif(df: pd.DataFrame, xvars: List[str], w: np.ndarray, threshold: float) -> List[str]:
    r"""Remove covariates with a high variance inflation factor.

    Drops, one at a time, the covariate with the largest VIF while that VIF exceeds
    ``threshold``.

    Parameters
    ----------
    df : pandas.DataFrame
        Data.
    xvars : list of str
        Covariate names.
    w : numpy.ndarray
        Weights.
    threshold : float
        VIF threshold.

    Returns
    -------
    list of str
        Covariates kept.

    Notes
    -----
    The Mata original always drops the largest-VIF covariate at least once, even when every VIF is
    below the threshold; this function keeps the intended behaviour.
    """
    keep = list(xvars)
    while len(keep) > 1:
        v = vif(df[keep].to_numpy(float), w)
        if v.max() <= threshold:
            break
        keep.pop(int(np.argmax(v)))
    return keep


def select_stepwise(df, y, xvars, w, pr):
    keep = list(xvars)
    while keep:
        r = _wls(df[y].to_numpy(float), df[keep].to_numpy(float), w)
        p = r["p"][:-1]
        j = int(np.argmax(p))
        if p[j] <= pr:
            break
        keep.pop(j)
    return keep


def select_forward_aic(df, y, xvars, w):
    yy = df[y].to_numpy(float)
    chosen: List[str] = []
    best = -2 * _wls(yy, np.empty((len(yy), 0)), w)["ll"] + 2
    remaining = list(xvars)
    while remaining:
        scores = []
        for v in remaining:
            r = _wls(yy, df[chosen + [v]].to_numpy(float), w)
            scores.append(-2 * r["ll"] + 2 * r["k"])
        j = int(np.argmin(scores))
        if scores[j] >= best:
            break
        best = scores[j]
        chosen.append(remaining.pop(j))
    return chosen


def _select(method, df, y, xvars, w, pr):
    m = method.lower()
    xvars, _ = rmcoll(df[list(xvars)].to_numpy(float), list(xvars))
    if m == "stepwise":
        return select_stepwise(df, y, xvars, w, pr)
    if m == "vselect":
        return select_forward_aic(df, y, xvars, w)
    raise ValueError("method must be 'vselect' (forward AIC) or 'stepwise' (backward, p-value)")


@dataclass
class AutoResult:
    model: object
    xvarlist: List[str]
    zvarlist: List[str]
    yhatlist: List[str]
    yhat2list: List[str]
    nrun: int
    log: List[str] = field(default_factory=list)

    def __repr__(self):
        return (f"Selected x: {self.xvarlist}\nzvar: {self.zvarlist}\nyhat: {self.yhatlist}\n"
                f"yhat2: {self.yhat2list}\nruns: {self.nrun}\n\n{self.model.summary()}")


def model_auto(data: pd.DataFrame, y: str, x: Sequence[str], area: str, weights=None, varest: str = "h3",
               uniqid=None, lny: bool = False, pr: float = 5, stepvif_threshold: float = 5,
               seed: int = 123456789, method: str = "vselect", verbose: bool = True) -> AutoResult:
    r"""Automatic model selection (``sae model auto``).

    Removes collinear and high-VIF covariates (:func:`stepvif`), selects the beta model by forward
    AIC or stepwise p-values, selects the alpha model among the selected covariates and their
    interactions with the linear prediction and its square, and then removes, one at a time, GLS
    coefficients with p-values above ``pr``.

    Parameters
    ----------
    data, y, x, area, weights
        As in :func:`fit_lmm`.
    varest : {"h3", "ell"}, default "h3"
        Variance decomposition.
    uniqid : str, optional
        Household identifier.
    lny : bool, default False
        Unused; kept for compatibility.
    pr : float, default 5
        Significance level in percent.
    stepvif_threshold : float, default 5
        Maximum variance inflation factor.
    seed : int, default 123456789
        Seed of the auxiliary random variable used for the alpha-model dependent variable.
    method : {"vselect", "stepwise"}, default "vselect"
        Forward selection by AIC, or stepwise selection by p-values.
    verbose : bool, default True
        Print the steps.

    Returns
    -------
    AutoResult
        ``model`` (final :class:`LMMResult`), ``xvarlist``, ``zvarlist``, ``yhatlist``,
        ``yhat2list``, ``nrun`` and ``log``.

    Notes
    -----
    Unlike the Stata version, the constant is never removed and :func:`stepvif` only drops
    variables while the largest VIF exceeds the threshold.

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> import numpy as np
    >>> svy["noise"] = np.random.default_rng(1).normal(size=len(svy))
    >>> a = wbsae.model_auto(svy, "Y", ["x1", "x2", "noise"], "HID", verbose=False)
    >>> "noise" in a.xvarlist
    False
    """
    rng = np.random.default_rng(seed)
    pr1 = pr / 100.0
    x = as_list(x)
    df = data.loc[data[[y] + x + [area]].notna().all(axis=1)].copy()
    if weights is None:
        df["__w__"] = 1.0
    elif isinstance(weights, str):
        df["__w__"] = df[weights].astype(float)
    else:
        df["__w__"] = np.asarray(weights, float)[data[[y] + x + [area]].notna().all(axis=1).to_numpy()]
    w = df["__w__"].to_numpy(float)
    ok, _ = rmcoll(df[x].to_numpy(float), x)
    okvarlist = sorted(ok)
    n, log = 1, []
    while True:
        ok, _ = rmcoll(df[okvarlist].to_numpy(float), okvarlist)
        okvarlist = sorted(ok)
        postvif = stepvif(df, okvarlist, w, stepvif_threshold)
        selected = _select(method, df, y, postvif, w, pr1)
        if not selected:
            raise RuntimeError("No variables were selected for the beta model")
        fitted = _wls(df[y].to_numpy(float), df[selected].to_numpy(float), w)["fitted"]
        vary, vary2 = [], []
        for v in selected:
            df[v + "_y_"] = df[v] * fitted
            df[v + "_y2_"] = df[v] * fitted * fitted
            vary.append(v + "_y_")
            vary2.append(v + "_y2_")
        df["__fake__"] = rng.uniform(size=len(df))
        m0 = fit_lmm(df, y, selected, area, "__w__", varest, zvar=["__fake__"], new=False, uniqid=uniqid,
                     alfatest="_res")
        df["_res_alfa"] = m0.alfatest["_res_alfa"]
        dfa = df.loc[df["_res_alfa"].notna() & np.isfinite(df["_res_alfa"])]
        alist = _select(method, dfa, "_res_alfa", selected + vary + vary2, dfa["__w__"].to_numpy(float), pr1)
        zv = [a for a in alist if not a.endswith("_y_") and not a.endswith("_y2_")]
        yh = [a[:-3] for a in alist if a.endswith("_y_")]
        yh2 = [a[:-4] for a in alist if a.endswith("_y2_")]
        mod = fit_lmm(df, y, selected, area, "__w__", varest, zvar=zv or None, yhat=yh or None,
                      yhat2=yh2 or None, new=False, uniqid=uniqid)
        tab = mod.coef_table("gls").drop(index="_cons")
        bad = tab.loc[tab["p_value"] > pr1]
        if len(bad):
            rm = bad["p_value"].idxmax()
            msg = f"p = {bad.loc[rm, 'p_value']:.4f} >= {pr1}  removing {rm}"
            log.append(msg)
            if verbose:
                print(msg)
            okvarlist = [v for v in okvarlist if v != rm]
            n += 1
            continue
        if verbose:
            print("Final model:")
            print(mod.summary())
        return AutoResult(mod, selected, zv, yh, yh2, n, log)


def sim_auto(data: pd.DataFrame, y: str, x: Sequence[str], area: str, *, matin: str, pwcensus: str,
             uniqid: str, rep: int, aggids, weights=None, psu=None, zvar=None, yhat=None, yhat2=None,
             lny: bool = True, plines=None, plinevar=None, seed: int = 123456789, vce: Optional[str] = None,
             indicators=("fgt0", "fgt1", "fgt2"), verbose: bool = False) -> pd.DataFrame:
    r"""Run every ELL simulation option and stack the results (``sae sim auto``).

    Runs :func:`sim_lmm` for every combination of variance decomposition (ELL, H3), EB or not,
    normal or non-normal location effects and errors, bootstrap or parametric drawing, and with or
    without the alpha model. The stacked results show how sensitive the estimates are to these
    choices. Options that fail are skipped with a warning.

    Parameters
    ----------
    data, y, x, area, matin, pwcensus, uniqid, rep, aggids, weights, psu, zvar, yhat, yhat2
        As in :func:`sim_lmm`.
    lny : bool, default True
        Log welfare.
    plines, plinevar, seed, vce
        As in :func:`sim_lmm`.
    indicators : sequence of str, default ("fgt0", "fgt1", "fgt2")
        Indicators.
    verbose : bool, default False
        Print each option.

    Returns
    -------
    pandas.DataFrame
        Estimates of each option, with columns identifying it (``varest``, ``ebest``, ``epsilon``,
        ``eta``, ``bootstrap``, ``hetero``, ``group``) and the first-stage scalars.

    See Also
    --------
    sim_lmm, model_auto
    """
    has_het = bool(as_list(zvar) or as_list(yhat) or as_list(yhat2))
    outs, counter = [], 1
    for vest in ("ell", "h3"):
        for best in (True, False):
            if best:
                combos = [("normal", "normal", True)]
            else:
                boots = [True] if vest == "h3" else [True, False]
                combos = [(e, t, b) for e in ("normal", "nonnormal") for t in ("normal", "nonnormal") for b in boots]
            for eps, eta, boot in combos:
                for het in (True, False):
                    if het and not has_het:
                        hz = dict()
                    elif het:
                        hz = dict(zvar=zvar, yhat=yhat, yhat2=yhat2)
                    else:
                        hz = dict()
                    label = (f"varest({vest}), epsilon({eps}), eta({eta}), "
                             f"{'bootstrap' if boot else ''}, {'ebest' if best else ''}, {'hetero' if het else ''}")
                    if verbose:
                        print(f"Running simulation option ({counter}): {label}")
                    try:
                        r = sim_lmm(data, y, x, area, matin=matin, pwcensus=pwcensus, uniqid=uniqid, rep=rep,
                                    varest=vest, weights=weights, eta=eta, epsilon=eps, psu=psu, lny=lny,
                                    plines=plines, plinevar=plinevar, bootstrap=boot, ebest=best, new=best, seed=seed,
                                    indicators=indicators, aggids=aggids, vce=vce, **hz)
                    except Exception as e:  # mirrors the Stata loop, which moves on
                        warnings.warn(f"option ({counter}) {label} failed: {e}")
                        counter += 1
                        continue
                    est = r.estimates.copy()
                    est["ebest"] = "ebest" if best else ""
                    est["varest"] = vest
                    est["epsilon"] = eps
                    est["eta"] = eta
                    est["bootstrap"] = "bootstrap" if boot else ""
                    est["hetero"] = "hetero" if (het and has_het) else ""
                    est["indeps"] = " ".join(as_list(x))
                    est["group"] = counter
                    for k, v in r.model.scalars().items():
                        est[k] = v
                    outs.append(est)
                    counter += 1
    return pd.concat(outs, ignore_index=True) if outs else pd.DataFrame()
