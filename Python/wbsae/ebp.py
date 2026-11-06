"""EB / CensusEB under REML-fitted nested error models with bootstrap MSE.

* ``sim_reml``  - port of ``sae_ebp.ado`` + Mata ``_s2sc_sim_ebp``
                 (Molina & Rao 2010, one-fold nested error model).
* ``sim_reml2`` - port of ``sae_ebp_two.ado`` + Mata ``_s2sc_sim_ebp2``
                 (Marhuenda, Molina, Morales & Rao 2017, two-fold model).

Options reproduced: lny / bcox / lnskew transformations, plines/plinevar,
``appendsvy`` (combine census simulations with the observed survey sample,
FGT indicators only), ``complex`` (Guadarrama et al. 2016 survey-weighted EB of
the area effects), parametric bootstrap MSE with re-runs on non-convergence.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np
import pandas as pd

from ._census import Census, match_area_effects
from ._utils import as_list, group_codes, rmcoll, trunc_id
from .censuseb import EBResult
from .indicators import AggPlan, SimAccumulator, compute_block, indicator_names, parse_indicators
from .reml import REMLResult, blups_onefold, blups_twofold, fit_nested
from .transforms import Transform


# ---------------------------------------------------------------- shared

def _svy_block(welfare, w, area_svy, aggids, fgt, plines, ge, gini, names):
    plan = AggPlan(area_svy, aggids)
    nind, vals = compute_block(welfare, w, plan, fgt, plines, None, ge, gini)
    df = pd.DataFrame(vals, columns=names)
    df.insert(0, "nIndividuals", nind)
    df.insert(0, "nHHLDs", plan.nHHLDs)
    df.insert(0, "Unit", plan.unit)
    df["_level"] = plan.level
    return df


def _combine_append(cen_df: pd.DataFrame, svy_df: pd.DataFrame, names: List[str]) -> pd.DataFrame:
    """groupfunction [aw=nIndividuals] of census simulations + appended survey rows."""
    key = ["_level", "Unit"]
    m = cen_df.merge(svy_df, on=key, how="outer", suffixes=("", "_s"))
    nc = m["nIndividuals"].fillna(0.0)
    ns = m["nIndividuals_s"].fillna(0.0)
    out = pd.DataFrame({"nSim": m["nSim"], "Unit": m["Unit"], "nIndividuals": nc + ns,
                        "nHHLDs": m["nHHLDs"].fillna(0.0) + m["nHHLDs_s"].fillna(0.0)})
    for v in names:
        a = m[v].fillna(0.0) * nc + m[v + "_s"].fillna(0.0) * ns
        out[v] = a / (nc + ns)
    out["nSim"] = out["nSim"].fillna(cen_df["nSim"].iloc[0])
    out["_level"] = m["_level"]
    return out.sort_values(["Unit", "_level"], kind="stable").reset_index(drop=True)


def _finish(est: pd.DataFrame, mse, names, mcrep, bsrep) -> pd.DataFrame:
    cols = ["nSim", "Unit", "nIndividuals", "nHHLDs"] + names
    out = est[cols].drop(columns="nSim").copy()
    out.insert(0, "BS", float(bsrep))
    out.insert(0, "MC", float(mcrep))
    if bsrep > 0:
        for j, v in enumerate(names):
            out["mse_" + v] = mse[:, j] / bsrep
    return out.reset_index(drop=True)


def _prep_common(data, y, x, pwsurvey, plines, plinevar, indicators, appendsvy, complex_, lny, bcox, lnskew):
    if bcox and lnskew:
        raise ValueError("lnskew option can't be used with bcox option")
    pl_list = [float(p) for p in sorted(as_list(plines))] if plines is not None else []
    if plinevar and pl_list:
        raise ValueError("You must specify only one option: plinevar or plines")
    if plinevar and appendsvy:
        raise ValueError("I'm sorry, the plinevar option is not compatible with appendsvy option. "
                         "If you want EB estimates please use plines()")
    if complex_ and appendsvy:
        raise ValueError("Only Census EB is possible with Guadarrama et al's (2016) SAE")
    fgt, ge, gini = parse_indicators(indicators)
    if appendsvy and (ge or gini):
        raise ValueError("appendsurvey option only works with FGT indicators")
    plines_used = [plinevar] if plinevar else pl_list
    if fgt and not plines_used:
        raise ValueError("FGT indicators require plines() or plinevar()")
    x = as_list(x)
    need = [y] + x + ([pwsurvey] if pwsurvey else [])
    return fgt, ge, gini, plines_used, x, need


# ---------------------------------------------------------------- one-fold

def _mc_ebp(cen, beta, s2u, s2e, svy, tr, rep, rng, plan, fgt, plines, plv, ge, gini, names,
            ysvy, doone=False, appendsvy=False, complex_=False, aggids=()):
    """Mata ``_s2sc_sim_ebp``.  ``svy`` holds sorted survey arrays (X, w, area codes/ids)."""
    xb = cen._Xc @ beta
    G = cen.area_ids.size
    X, w, codes, ids = svy["X"], svy["w"], svy["codes"], svy["ids"]
    n_d = np.bincount(codes).astype(float)
    if complex_:
        sw = np.bincount(codes, weights=w)
        sw2 = np.bincount(codes, weights=w * w)
        ybar = np.bincount(codes, weights=w * ysvy) / sw
        xbar = np.zeros((ids.size, X.shape[1]))
        np.add.at(xbar, codes, w[:, None] * X)
        xbar /= sw[:, None]
        gam = s2u / (s2u + s2e * sw2 / sw ** 2)
        eta_d = gam * (ybar - xbar @ beta)
        var_d = s2u * (1 - gam)
    else:
        eta_d, gam, _ = blups_onefold(ysvy, X, beta, codes, s2u, s2e)
        var_d = s2u * (1 - s2u / (s2u + s2e / n_d))
    m, v = match_area_effects(cen.area_ids, ids, eta_d, var_d, s2u)
    acc = SimAccumulator(plan, names)
    svy_welfare = None
    for s in range(rep):
        if doone:
            e_c = rng.normal(0.0, np.sqrt(s2u), G)
        else:
            e_c = rng.normal(m, np.sqrt(v))
        yc = xb + e_c[cen.codes] + rng.normal(0.0, np.sqrt(s2e), cen.n)
        welfare = tr.to_welfare(yc)
        nind, vals = compute_block(welfare, cen._wc, plan, fgt, plines, plv, ge, gini)
        acc.add(nind, vals)
        if doone and s == 0:
            pos = np.clip(np.searchsorted(cen.area_ids, ids), 0, G - 1)
            hit = cen.area_ids[pos] == ids
            eta_svy = np.where(hit, e_c[pos], 0.0)[codes]
            ystar = X @ beta + eta_svy + rng.normal(0.0, np.sqrt(s2e), X.shape[0])
            svy_welfare = tr.to_welfare(ystar)
    est = acc.frame(se=False)
    if appendsvy:
        wel = svy_welfare if doone else tr.to_welfare(ysvy)
        sdf = _svy_block(wel, w, svy["area"], aggids, fgt, plines, ge, gini, names)
        est = _combine_append(est, sdf, names)
    return est, svy_welfare


def sim_reml(data: pd.DataFrame, y: str, x: Sequence[str], area: str, *, matin: str, pwcensus: str,
             uniqid: Optional[str], mcrep: int, bsrep: int, aggids, indicators=None,
             pwsurvey: Optional[str] = None, lny: bool = False, bcox: bool = False, lnskew: bool = False,
             seed: Optional[int] = 12345, plines=None, plinevar: Optional[str] = None,
             appendsvy: bool = False, complex: bool = False, verbose: bool = False) -> EBResult:
    r"""EB and CensusEB under a one-fold REML model, with bootstrap MSE (``sae sim reml``).

    Empirical best estimates under the nested error model of Molina and Rao (2010), fitted by REML
    (:func:`model_reml`), with parametric bootstrap MSE. By default all census households are
    simulated (CensusEB); ``appendsvy=True`` combines the simulated non-sampled households with the
    observed sampled ones (EB).

    Parameters
    ----------
    data : pandas.DataFrame
        Survey data.
    y : str
        Dependent variable.
    x : list of str
        Covariates.
    area : str
        Area variable.
    matin : str
        Census file written by :func:`data_import`.
    pwcensus : str
        Census expansion factor (e.g. household size); results are per individual.
    uniqid : str
        Household identifier (required).
    mcrep : int
        Monte Carlo simulations.
    bsrep : int
        Bootstrap replications (0 for none).
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : str or list of str, optional
        Indicators (see :func:`sim_h3`); only FGT with ``appendsvy``.
    pwsurvey : str, optional
        Survey weights, used by ``appendsvy`` and ``complex``.
    lny, bcox, lnskew : bool, default False
        Transformation of the dependent variable (log, zero-skewness Box-Cox or log-shift).
    seed : int, default 12345
        Random seed (Stata's default).
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Census poverty-line variable (not with ``appendsvy``).
    appendsvy : bool, default False
        Combine census simulations with the observed survey households (EB rather than
        CensusEB). Survey weights must not exceed 20 times the number of observations.
    complex : bool, default False
        Survey-weighted EB of the area effects (Guadarrama, Molina and Rao 2016); CensusEB only.
    verbose : bool, default False
        Print the model and progress.

    Returns
    -------
    EBResult
        ``estimates`` (``MC``, ``BS``, ``Unit``, ``nIndividuals``, ``nHHLDs``, ``Mean``,
        ``avg_*``, ``mse_*``), ``model`` (:class:`REMLResult`), ``transform`` and ``settings``.

    Notes
    -----
    Area effects of sampled areas are drawn from :math:`N(\hat u_d, \sigma^2_u(1-\gamma_d))` with
    :math:`\gamma_d = \sigma^2_u/(\sigma^2_u + \sigma^2_e/n_d)`, and the others from
    :math:`N(0, \sigma^2_u)`. Non-converged bootstrap refits are re-run, at most 20 times.

    References
    ----------
    .. [1] Molina, I. and Rao, J. N. K. (2010). Small area estimation of poverty indicators.
       *Canadian Journal of Statistics*, 38(3), 369-385.
    .. [2] Guadarrama, M., Molina, I. and Rao, J. N. K. (2016). A comparison of small area estimation
       methods for poverty mapping. *Statistics in Transition new series*, 17(1), 41-66.

    See Also
    --------
    model_reml, sim_reml2, sim_h3

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> z = wbsae.stata_pctile(svy["E_Y"], 25)
    >>> r = wbsae.sim_reml(svy, "Y", ["x1", "x2"], "HID", lny=True, uniqid="hhid",
    ...                    pwcensus="hhsize", plines=[z], mcrep=20, bsrep=5,
    ...                    indicators="fgt0", aggids=[0], matin=cen, appendsvy=True)
    >>> int(r.estimates.nIndividuals.iloc[0])      # 50 census + 10 survey households
    60
    """
    if uniqid is None:
        raise ValueError("Option uniqid() required")
    fgt, ge, gini, plines_used, x, need = _prep_common(data, y, x, pwsurvey, plines, plinevar, indicators,
                                                       appendsvy, complex, lny, bcox, lnskew)
    aggids = sorted(float(a) for a in as_list(aggids))
    rng = np.random.default_rng(seed)
    df = data.loc[data[need + [area]].notna().all(axis=1)].copy()
    kept, _ = rmcoll(df[x].to_numpy(float), x)
    kept = sorted(kept)
    tr, lhs = Transform.fit(df[y].to_numpy(float), lny=lny, bcox=bcox, lnskew=lnskew)
    df["__lhs__"] = lhs
    df = df.loc[np.isfinite(df["__lhs__"])]
    df = df.sort_values([area, uniqid], kind="mergesort")
    X = np.column_stack([df[kept].to_numpy(float), np.ones(len(df))])
    ysvy = df["__lhs__"].to_numpy(float)
    codes, ids, _ = group_codes(df[area].to_numpy(float))
    w = df[pwsurvey].to_numpy(float) if pwsurvey else np.ones(len(df))
    if appendsvy and not complex and w.sum() > 20 * w.size:
        raise ValueError("Your weights are more than 20 times your number of observations, "
                         "this is inconsistent with appending")
    f = fit_nested(ysvy, X, codes)
    model = REMLResult(f, kept, y, len(df), ids.size)
    if verbose:
        print(model.summary())
    svy = dict(X=X, w=w, codes=codes, ids=ids, area=df[area].to_numpy(float))

    addv = [plinevar] if plinevar else []
    cen = Census(matin, kept + [pwcensus, area], area, addv)
    cen._Xc = np.column_stack([cen.mat(kept), np.ones(cen.n)])
    cen._wc = cen.col(pwcensus)
    plan = AggPlan(cen.area, aggids)
    names = indicator_names(fgt, plines_used, ge, gini)
    plv = {plinevar: cen.col(plinevar)} if plinevar else None
    common = dict(plan=plan, fgt=fgt, plines=plines_used, plv=plv, ge=ge, gini=gini, names=names,
                  appendsvy=appendsvy, complex_=complex, aggids=aggids)

    est, _ = _mc_ebp(cen, f.beta, f.sigma2_u, f.sigma2_e, svy, tr, mcrep, rng, ysvy=ysvy, **common)
    mse = None
    z = repitio = 0
    while z < bsrep:
        S_df, wel_svy = _mc_ebp(cen, f.beta, f.sigma2_u, f.sigma2_e, svy, tr, 1, rng, ysvy=ysvy, doone=True,
                                **common)
        S = S_df[names].to_numpy()
        ynew = tr.to_model(wel_svy)
        ok = np.isfinite(ynew)
        fb = None
        if ok.all():
            fb = fit_nested(ynew, X, codes)
        if fb is None or not fb.converged:
            repitio += 1
            print(f"Negative sigma eta Sq., I'm re-running this iteration...{z + 1}")
            if repitio > 20:
                raise RuntimeError("Reached a max. number of re-runs (20), I have not converged, revise model")
            continue
        Sb, _ = _mc_ebp(cen, fb.beta, fb.sigma2_u, fb.sigma2_e, svy, tr, mcrep, rng, ysvy=ynew, **common)
        d2 = (S - Sb[names].to_numpy()) ** 2
        mse = d2 if mse is None else mse + d2
        repitio = 0
        z += 1
        if verbose:
            print(".", end="" if z % 50 else f" {z}\n", flush=True)
    out = _finish(est, mse, names, mcrep, bsrep)
    return EBResult(out, model, tr, dict(method="EB-REML", mcrep=mcrep, bsrep=bsrep, appendsvy=appendsvy,
                                         complex=complex))


# ---------------------------------------------------------------- two-fold

def _match_double(cen_sub, cen_area_of_sub, svy_sub_ids, svy_area_of_sub, u1, u2, gam, psi_sub, s1, s2, se,
                  svy_area_ids):
    """Mata ``ebp_match_double``: conditional mean and s.d. per census subarea."""
    J = cen_sub.size
    mean = np.zeros(J)
    sd = np.full(J, np.sqrt(s2 + s1 + se))
    pos = np.clip(np.searchsorted(svy_sub_ids, cen_sub), 0, svy_sub_ids.size - 1)
    hit = svy_sub_ids[pos] == cen_sub
    p = pos[hit]
    mean[hit] = u2[p] + u1[svy_area_of_sub[p]]
    g = gam[p]
    sd[hit] = np.sqrt(se * (1 + psi_sub[p] * (1 + g * (g - 2))) + s2 * (1 - g))
    # subareas not in the survey but in a sampled area: area effect only
    apos = np.clip(np.searchsorted(svy_area_ids, cen_area_of_sub), 0, svy_area_ids.size - 1)
    ahit = (~hit) & (svy_area_ids[apos] == cen_area_of_sub)
    a = apos[ahit]
    mean[ahit] = u1[a]
    psi_area = np.zeros(svy_area_ids.size)
    psi_area[svy_area_of_sub] = psi_sub
    sd[ahit] = np.sqrt(se * (1 + psi_area[a]) + s2)
    return mean, sd


def _mc_ebp2(cen, beta, s1, s2, se, svy, tr, rep, rng, plan, fgt, plines, plv, ge, gini, names, ysvy,
             doone=False, appendsvy=False, aggids=(), digits=0):
    xb = cen._Xc @ beta
    X, w = svy["X"], svy["w"]
    acodes, scodes, aids, sids = svy["acodes"], svy["scodes"], svy["aids"], svy["sids"]
    u1, u2, gam, gsum, psi, rbar, area_of_j = blups_twofold(ysvy, X, beta, acodes, scodes, s1, s2, se)
    psi_sub = psi[area_of_j]
    cen_sub = cen.area_ids
    cen_area_of_sub = np.trunc(cen_sub / 10.0 ** digits)
    mean, sd = _match_double(cen_sub, cen_area_of_sub, sids, area_of_j, u1, u2, gam, psi_sub, s1, s2, se, aids)
    cen_aids, cen_acodes_sub = np.unique(cen_area_of_sub, return_inverse=True)
    acc = SimAccumulator(plan, names)
    svy_welfare = None
    for s in range(rep):
        if doone:
            e2 = rng.normal(0.0, np.sqrt(s2), cen_sub.size)
            e1 = rng.normal(0.0, np.sqrt(s1), cen_aids.size)
            yc = xb + e2[cen.codes] + e1[cen_acodes_sub][cen.codes] + rng.normal(0.0, np.sqrt(se), cen.n)
            if s == 0:
                p2 = np.clip(np.searchsorted(cen_sub, sids), 0, cen_sub.size - 1)
                h2 = cen_sub[p2] == sids
                eta2 = np.where(h2, e2[p2], 0.0)[scodes]
                p1 = np.clip(np.searchsorted(cen_aids, aids), 0, cen_aids.size - 1)
                h1 = cen_aids[p1] == aids
                eta1 = np.where(h1, e1[p1], 0.0)[acodes]
                ystar = X @ beta + eta2 + eta1 + rng.normal(0.0, np.sqrt(se), X.shape[0])
                svy_welfare = tr.to_welfare(ystar)
        else:
            # each unit ~ N(xb + mean_j, sd_j) independently (as in the Stata code)
            yc = xb + mean[cen.codes] + rng.normal(0.0, 1.0, cen.n) * sd[cen.codes]
        welfare = tr.to_welfare(yc)
        nind, vals = compute_block(welfare, cen._wc, plan, fgt, plines, plv, ge, gini)
        acc.add(nind, vals)
    est = acc.frame(se=False)
    if appendsvy:
        wel = svy_welfare if doone else tr.to_welfare(ysvy)
        sdf = _svy_block(wel, w, svy["sub"], aggids, fgt, plines, ge, gini, names)
        est = _combine_append(est, sdf, names)
    return est, svy_welfare


def sim_reml2(data: pd.DataFrame, y: str, x: Sequence[str], subarea: str, area: int, *, matin: str,
              pwcensus: str, uniqid: Optional[str], mcrep: int, bsrep: int, aggids, indicators=None,
              pwsurvey: Optional[str] = None, lny: bool = False, bcox: bool = False, lnskew: bool = False,
              seed: Optional[int] = 12345, plines=None, plinevar: Optional[str] = None,
              appendsvy: bool = False, complex: bool = False, verbose: bool = False) -> EBResult:
    r"""CensusEB under a two-fold REML model, with bootstrap MSE (``sae sim reml2``).

    CensusEB estimates under the two-fold nested error model of Marhuenda et al. (2017) with area
    and subarea effects fitted by REML (:func:`model_reml2`), at the subarea and area levels.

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
        Digits to drop from ``subarea`` to obtain the area.
    matin : str
        Census file written by :func:`data_import`.
    pwcensus : str
        Census expansion factor (e.g. household size); results are per individual.
    uniqid : str
        Household identifier (required).
    mcrep : int
        Monte Carlo simulations.
    bsrep : int
        Bootstrap replications (0 for none).
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : str or list of str, optional
        Indicators (see :func:`sim_h3`); only FGT with ``appendsvy``.
    pwsurvey : str, optional
        Survey weights, used by ``appendsvy`` and ``complex``.
    lny, bcox, lnskew : bool, default False
        Transformation of the dependent variable (log, zero-skewness Box-Cox or log-shift).
    seed : int, default 12345
        Random seed (Stata's default).
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Census poverty-line variable (not with ``appendsvy``).
    appendsvy : bool, default False
        Combine census simulations with the observed survey households (EB rather than
        CensusEB). Survey weights must not exceed 20 times the number of observations.
    complex : bool, default False
        Survey-weighted EB of the area effects (Guadarrama, Molina and Rao 2016); CensusEB only.
    verbose : bool, default False
        Print the model and progress.

    Returns
    -------
    EBResult
        As :func:`sim_reml`.

    Notes
    -----
    As in Stata (``_s2sc_sim_ebp2``), each simulated census household is drawn independently from
    its conditional distribution, which includes the conditional variance of the area and subarea
    effects. The expected value of the mean and of the FGT indicators is unaffected, but inequality
    indicators computed per simulation (Gini, GE) are larger than with effects shared by all
    households of a subarea.

    References
    ----------
    .. [1] Marhuenda, Y., Molina, I., Morales, D. and Rao, J. N. K. (2017). Poverty mapping in small
       areas under a twofold nested error regression model. *Journal of the Royal Statistical
       Society A*, 180(4), 1111-1136.

    See Also
    --------
    model_reml2, sim_reml

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> r = wbsae.sim_reml2(svy, "Y", ["x1", "x2"], "HID", 2, lny=True, uniqid="hhid",
    ...                     pwcensus="hhsize", plinevar="pvar", mcrep=20, bsrep=5,
    ...                     indicators="fgt0", aggids=[0, 2], matin=cen)
    >>> len(r.estimates)        # 100 subareas and 10 areas
    110
    """
    if uniqid is None:
        raise ValueError("Option uniqid() required")
    fgt, ge, gini, plines_used, x, need = _prep_common(data, y, x, pwsurvey, plines, plinevar, indicators,
                                                       appendsvy, complex, lny, bcox, lnskew)
    aggids = sorted(float(a) for a in as_list(aggids))
    rng = np.random.default_rng(seed)
    df = data.loc[data[need + [subarea]].notna().all(axis=1)].copy()
    if len(str(int(df[subarea].iloc[0]))) < int(area):
        raise ValueError("The digit value for subarea should be less than the number of digits in area()")
    kept, _ = rmcoll(df[x].to_numpy(float), x)
    kept = sorted(kept)
    tr, lhs = Transform.fit(df[y].to_numpy(float), lny=lny, bcox=bcox, lnskew=lnskew)
    df["__lhs__"] = lhs
    df = df.loc[np.isfinite(df["__lhs__"])]
    df["__A__"] = np.trunc(df[subarea].to_numpy(float) / 10.0 ** area)
    df = df.sort_values(["__A__", subarea, uniqid], kind="mergesort")
    X = np.column_stack([df[kept].to_numpy(float), np.ones(len(df))])
    ysvy = df["__lhs__"].to_numpy(float)
    acodes, aids, _ = group_codes(df["__A__"].to_numpy(float))
    scodes, sids, _ = group_codes(df[subarea].to_numpy(float))
    w = df[pwsurvey].to_numpy(float) if pwsurvey else np.ones(len(df))
    if appendsvy and w.sum() > 20 * w.size:
        raise ValueError("Your weights are more than 20 times your number of observations, "
                         "this is inconsistent with appending")
    f = fit_nested(ysvy, X, acodes, scodes)
    if not f.converged:
        raise RuntimeError("xtmixed of your specified model failed to converge")
    model = REMLResult(f, kept, y, len(df), aids.size, sids.size)
    if verbose:
        print(model.summary())
    svy = dict(X=X, w=w, acodes=acodes, scodes=scodes, aids=aids, sids=sids,
               sub=df[subarea].to_numpy(float))
    addv = [plinevar] if plinevar else []
    cen = Census(matin, kept + [pwcensus, subarea], subarea, addv)
    cen._Xc = np.column_stack([cen.mat(kept), np.ones(cen.n)])
    cen._wc = cen.col(pwcensus)
    plan = AggPlan(cen.area, aggids)
    names = indicator_names(fgt, plines_used, ge, gini)
    plv = {plinevar: cen.col(plinevar)} if plinevar else None
    common = dict(plan=plan, fgt=fgt, plines=plines_used, plv=plv, ge=ge, gini=gini, names=names,
                  appendsvy=appendsvy, aggids=aggids, digits=area)
    est, _ = _mc_ebp2(cen, f.beta, f.sigma2_u, f.sigma2_u2, f.sigma2_e, svy, tr, mcrep, rng, ysvy=ysvy, **common)
    mse = None
    z = repitio = 0
    while z < bsrep:
        S_df, wel_svy = _mc_ebp2(cen, f.beta, f.sigma2_u, f.sigma2_u2, f.sigma2_e, svy, tr, 1, rng, ysvy=ysvy,
                                 doone=True, **common)
        S = S_df[names].to_numpy()
        ynew = tr.to_model(wel_svy)
        fb = fit_nested(ynew, X, acodes, scodes) if np.isfinite(ynew).all() else None
        if fb is None or not fb.converged:
            repitio += 1
            print(f"Negative sigma eta Sq., I'm re-running this iteration...{z + 1}")
            if repitio > 20:
                raise RuntimeError("Reached a max. number of re-runs (20), I have not converged, revise model")
            continue
        Sb, _ = _mc_ebp2(cen, fb.beta, fb.sigma2_u, fb.sigma2_u2, fb.sigma2_e, svy, tr, mcrep, rng, ysvy=ynew,
                         **common)
        d2 = (S - Sb[names].to_numpy()) ** 2
        mse = d2 if mse is None else mse + d2
        repitio = 0
        z += 1
        if verbose:
            print(".", end="" if z % 50 else f" {z}\n", flush=True)
    out = _finish(est, mse, names, mcrep, bsrep)
    return EBResult(out, model, tr, dict(method="EB-REML-twofold", mcrep=mcrep, bsrep=bsrep,
                                         appendsvy=appendsvy))
