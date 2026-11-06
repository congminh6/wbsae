"""CensusEB under Henderson III / ELL fitted models with parametric bootstrap MSE.

Port of ``sae_mc_bs.ado`` (``sae sim h3`` and ``sae sim elleb``) and Mata
``_s2sc_sim_molina``.  Implements Corral, Molina & Nguyen (2021), "Pull your
small area estimates up by the bootstraps":

1. Fit the first stage with EB location effects (GLS + Henderson III or ELL),
   optionally with heteroskedasticity (alpha model) and survey weights.
2. Monte Carlo CensusEB: for each simulation draw eta_c from its EB
   conditional distribution (sampled areas) or N(0, sigma_eta^2) (others),
   draw household errors, back-transform and compute indicators; average over
   simulations.
3. Parametric bootstrap MSE (Gonzalez-Manteiga et al. 2008): generate a census
   population from the fitted model, compute its "true" indicators, generate
   the matching survey sample, re-fit, re-run the Monte Carlo and average the
   squared differences.
4. Optional benchmarking of FGT0 and/or the mean to direct survey estimates at
   a higher aggregation level (``benchmarklevel``).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from ._census import Census, YdumpWriter, match_area_effects
from ._utils import as_list, check_method, pline_name, trunc_id
from .indicators import AggPlan, SimAccumulator, compute_block, indicator_names, parse_indicators
from .lmm import CoreFit, LMMResult, estimate_all, prepare
from .ols import VCE_CODES
from .sim_ell import hetero_sigma
from .transforms import Transform


@dataclass
class EBResult:
    r"""Result of :func:`sim_h3`, :func:`sim_elleb`, :func:`sim_reml` and :func:`sim_reml2`.

    Attributes
    ----------
    estimates : pandas.DataFrame
        Point estimates and bootstrap MSEs by unit and aggregation level.
    model : LMMResult or REMLResult
        First-stage fit.
    transform : Transform
        Transformation of the dependent variable (``lam`` is :math:`\lambda` or :math:`k`).
    settings : dict
        Options used.
    boot_beta : numpy.ndarray or None
        GLS coefficients of the bootstrap refits (H3/ELL).
    """
    estimates: pd.DataFrame
    model: object
    transform: Transform
    settings: dict = field(default_factory=dict)
    boot_beta: Optional[np.ndarray] = None

    def __repr__(self):
        return f"{self.settings}\n{self.estimates.head(20).to_string()}"


# ---------------------------------------------------------------- helpers

def _mc_censuseb(cen: Census, model: LMMResult, fit: CoreFit, tr: Transform, rep: int, rng,
                 plan: AggPlan, fgt, plines, plv, ge, gini, names, doone: bool = False,
                 writer: Optional[YdumpWriter] = None):
    """Monte Carlo CensusEB (``_s2sc_sim_molina``).  Returns (frame, census etas when doone)."""
    hheff = fit.alpha is not None
    G = cen.area_ids.size
    xb = cen._Xc @ fit.b_gls
    if hheff:
        sig = np.sqrt(hetero_sigma(cen, model, xb, fit.alpha.b, fit.maxA, fit.varr))
    else:
        sig = np.sqrt(fit.sigma_eps2)
    wc = cen._wc
    acc = SimAccumulator(plan, names)
    if not doone:
        m, v = match_area_effects(cen.area_ids, fit.loc[:, 0], fit.loc[:, 1], fit.loc[:, 2], fit.sigma_eta2)
        sdv = np.sqrt(v)
    etas = None
    for s in range(rep):
        if doone:
            etas = rng.normal(0.0, np.sqrt(fit.sigma_eta2), G)
        else:
            etas = rng.normal(m, sdv)
        ysim = xb + rng.normal(0.0, 1.0, cen.n) * sig + etas[cen.codes]
        welfare = tr.to_welfare(ysim)
        if writer is not None:
            writer.add(welfare)
        nind, vals = compute_block(welfare, wc, plan, fgt, plines, plv, ge, gini)
        acc.add(nind, vals)
    out = acc.frame(se=False)
    return out, etas


def _bm_tocollapse(bmind: List[str], plines, plinevar) -> List[str]:
    out = []
    if "FGT0" in bmind:
        if plinevar:
            out.append("fgt0_" + plinevar)
        for pl in plines:
            if not isinstance(pl, str):
                out.append("fgt0" + pline_name(pl))
    if "MEAN" in bmind:
        out.append("theMean")
    return out


def _direct_bm(welfare: np.ndarray, area: np.ndarray, wbm: np.ndarray, bml: float, tocollapse,
               plines, plv_svy) -> pd.DataFrame:
    """Direct survey estimates at the benchmark level (strict '<' as in Stata)."""
    ok = np.isfinite(welfare) & np.isfinite(wbm)
    g = trunc_id(area, bml)
    d = {"Unit2": g[ok]}
    for name in tocollapse:
        if name == "theMean":
            d[name] = welfare[ok]
        else:
            suffix = name[4:]
            z = None
            for pl in plines:
                if isinstance(pl, str) and suffix == "_" + pl:
                    z = plv_svy[ok]
                elif not isinstance(pl, str) and suffix == pline_name(pl):
                    z = float(pl)
            d[name] = (welfare[ok] < z).astype(float)
    df = pd.DataFrame(d)
    w = wbm[ok]
    out = {}
    for name in tocollapse:
        out[name] = (df[name] * w).groupby(df["Unit2"]).sum() / pd.Series(w, index=df.index).groupby(df["Unit2"]).sum()
    return pd.DataFrame(out).reset_index()


def _apply_bm(est: pd.DataFrame, plan: AggPlan, bml: float, direct: pd.DataFrame, tocollapse) -> pd.DataFrame:
    """Ratio benchmarking of SAE estimates to the direct estimates.

    The ratio is computed with the finest aggregation level not above the
    benchmark level (weights nIndividuals) and applied to every row whose
    level is at most ``bml``.  (Stata truncates every row's Unit by
    10^bml regardless of its own level; both coincide for aggids(0).)"""
    est = est.copy()
    levels = np.asarray(plan.aggids)
    lvl = levels[est["_level"].to_numpy()]
    ok_levels = levels[levels <= bml]
    if ok_levels.size == 0:
        raise ValueError("benchmarklevel() must be at least as large as the smallest value in aggids()")
    base = ok_levels.min()
    unit2 = np.where(lvl <= bml, np.trunc(est["Unit"].to_numpy() / 10.0 ** (bml - lvl)), np.nan)
    est["Unit2"] = unit2
    fine = est.loc[lvl == base]
    fine = fine.merge(direct, on="Unit2", how="inner", suffixes=("", "_dir"))
    ratios = {}
    for name in tocollapse:
        col = "Mean" if name == "theMean" else "avg_" + name
        wsum = fine.groupby("Unit2")["nIndividuals"].sum()
        sae_agg = (fine[col] * fine["nIndividuals"]).groupby(fine["Unit2"]).sum() / wsum
        dcol = name + "_dir" if name in est.columns else name
        dval = fine.groupby("Unit2")[dcol].first()
        ratios[name] = dval / sae_agg
    for name in tocollapse:
        col = "Mean" if name == "theMean" else "avg_" + name
        r = est["Unit2"].map(ratios[name])
        est["bm_Mean" if name == "theMean" else "bm_" + name] = est[col] * r
    return est.drop(columns="Unit2")


def _bm_cols(tocollapse):
    return ["bm_Mean" if n == "theMean" else "bm_" + n for n in tocollapse]


# ---------------------------------------------------------------- main

def sim_censuseb(data: pd.DataFrame, y: str, x: Sequence[str], area: str, *, matin: str, pwcensus: str,
                 uniqid: str, mcrep: int, bsrep: int, aggids, indicators=None, weights=None,
                 varest: str = "h3", zvar=None, yhat=None, yhat2=None, lny: bool = False,
                 bcox: bool = False, lnskew: bool = False, lnskew_w: bool = False, s2s_spec: bool = False,
                 seed: Optional[int] = 3498743, plines=None, plinevar: Optional[str] = None,
                 ydump: Optional[str] = None, addvars=None, method: Optional[str] = None,
                 benchmarklevel: Optional[float] = None, bmindicator=None, wbm: Optional[str] = None,
                 verbose: bool = False) -> EBResult:
    r"""CensusEB estimates with parametric bootstrap MSE (``sae sim h3`` / ``sae sim elleb``).

    Common implementation of :func:`sim_h3` (Henderson III fit) and :func:`sim_elleb` (ELL fit),
    following Corral, Molina and Nguyen (2021).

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
    matin : str
        Census file written by :func:`data_import`.
    pwcensus : str
        Census expansion factor (e.g. household size); results are per individual.
    uniqid : str
        Household identifier.
    mcrep : int
        Monte Carlo simulations for the point estimates.
    bsrep : int
        Bootstrap replications for the MSE (0 for none).
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : str or list of str, optional
        Any of ``"fgt0"``, ``"fgt1"``, ``"fgt2"``, ``"ge0"``, ``"ge1"``, ``"ge2"``, ``"gini"``
        (list or space-separated string). Default ``"fgt0"``. The mean is always computed.
    weights : str or array-like, optional
        Survey weights, as a column name or a vector (Stata analytic weights, ``[aw=]``).
    varest : {"h3", "ell"}, default "h3"
        First-stage variance decomposition (``sim_censuseb`` only).
    zvar : list of str, optional
        Variables entering the alpha (heteroskedasticity) model directly.
    yhat : list of str, optional
        Alpha-model variables interacted with the OLS linear prediction; ``["_one"]`` adds the
        prediction itself.
    yhat2 : list of str, optional
        As ``yhat``, interacted with the squared linear prediction.
    lny : bool, default False
        The dependent variable is the log of welfare; simulated values are exponentiated.
    bcox : bool, default False
        Zero-skewness Box-Cox transformation of the dependent variable (:func:`bcskew0`).
    lnskew : bool, default False
        Zero-skewness log-shift transformation ``ln(y - k)`` (:func:`lnskew0`).
    lnskew_w : bool, default False
        As ``lnskew``, with the skewness weighted by the survey weights.
    s2s_spec : bool, default False
        Allow survey areas that are absent from the census.
    seed : int, default 3498743
        Random seed (Stata's default).
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Census variable holding a household-specific poverty line (instead of ``plines``).
    ydump : str, optional
        Path of a ``.wbsae`` file for the ``mcrep`` simulated welfare vectors.
    addvars : list of str, optional
        Census variables added to the ydump.
    method : str, optional
        Accepted for compatibility (see :func:`fit_lmm`).
    benchmarklevel : int, optional
        Digits truncated from the area identifier to obtain the benchmark level.
    bmindicator : str or list of str, optional
        ``"FGT0"`` and/or ``"MEAN"``: indicators benchmarked to direct survey estimates.
    wbm : str, optional
        Survey weight variable for the direct estimates used in benchmarking.
    verbose : bool, default False
        Print the model and progress.
    Returns
    -------
    EBResult
        ``estimates``: DataFrame with ``MC``, ``BS``, ``Unit``, ``nHHLDs``, ``nIndividuals``,
        ``Mean``, ``avg_<indicator><line>``, ``bm_*`` if benchmarking, and ``mse_<column>`` for
        each estimate. Also ``model`` (:class:`LMMResult`), ``transform`` (``transform.lam`` is
        :math:`\lambda` or :math:`k`), ``settings`` and ``boot_beta`` (GLS coefficients of the
        bootstrap refits).

    Notes
    -----
    *Point estimates.* In each of ``mcrep`` simulations, the location effect of every census area
    is drawn from its EB conditional distribution given the survey (sampled areas) or from
    :math:`N(0, \sigma^2_\eta)`, and household errors from :math:`N(0, \sigma^2_{\varepsilon,ch})`.
    Welfare is back-transformed and the indicators are averaged over simulations.

    *MSE.* Each bootstrap replication generates a census population and a matching survey from the
    fitted model, refits the model on the bootstrap survey and repeats the Monte Carlo step. The MSE
    is the average squared difference from the population values (Gonzalez-Manteiga et al. 2008).

    *Comparison with Stata.* Transformation parameters are solved exactly (Stata stops at
    \|skewness\| < 0.001), and numpy's random numbers differ from Stata's. With
    ``mcrep = bsrep = 100``, an area's point estimate varies by about 1% and its MSE by about 15%
    from run to run.

    References
    ----------
    .. [1] Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
       bootstraps. *Journal of Statistical Computation and Simulation*, 91(16), 3304-3357.
    .. [2] Gonzalez-Manteiga, W., Lombardia, M. J., Molina, I., Morales, D. and Santamaria, L. (2008).
       Bootstrap mean squared error of a small-area EBLUP. *Journal of Statistical Computation and
       Simulation*, 78(5), 443-462.
    .. [3] Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
       models with heteroskedasticity and sampling weights. *World Bank Policy Research Working
       Paper* 7028.

    See Also
    --------
    sim_h3, sim_elleb, model_h3
    """
    varest = varest.lower()
    check_method(method)
    if (lnskew or lnskew_w) and bcox:
        raise ValueError("lnskew option can't be used with bcox option")
    pl_list = [float(p) for p in sorted(as_list(plines))] if plines is not None else []
    if plinevar and pl_list:
        raise ValueError("You must specify only one option: plinevar or plines")
    plines_used = [plinevar] if plinevar else pl_list
    fgt, ge, gini = parse_indicators(indicators)
    if fgt and not plines_used:
        raise ValueError("FGT indicators require plines() or plinevar()")
    aggids = sorted(float(a) for a in as_list(aggids))
    bmind = [b.upper() for b in as_list(bmindicator)]
    if (benchmarklevel is None) != (not bmind):
        raise ValueError("benchmarklevel() and bmindicator() must be used together")
    if bmind:
        bad = [b for b in bmind if b not in ("MEAN", "FGT0")]
        if bad:
            raise ValueError(f"{bad} are not supported for benchmarking")
        if wbm is None:
            raise ValueError("wbm() is required when benchmarking")
    rng = np.random.default_rng(seed)

    # ---- transformation of the dependent variable ----
    df = data.copy()
    wvec = None
    if isinstance(weights, str):
        wvec = df[weights].to_numpy(float)
    elif weights is not None:
        wvec = np.asarray(weights, float)
        df["__w__"] = wvec
        weights = "__w__"
    original_y = df[y].to_numpy(float)
    touse23 = df[[y] + as_list(x)].notna().all(axis=1).to_numpy()
    lhs_t = np.full(df.shape[0], np.nan)
    tw = None
    if lnskew_w:
        tw = wvec[touse23] if wvec is not None else None
    tr, vals = Transform.fit(original_y[touse23], lny=lny, bcox=bcox, lnskew=lnskew or lnskew_w,
                             weights=tw)
    lhs_t[touse23] = vals
    df["__lhs__"] = lhs_t

    # ---- first stage ----
    vce_code = VCE_CODES["robust"]
    prep = prepare(df, "__lhs__", x, area, weights, zvar, yhat, yhat2, uniqid, None, verbose=verbose)
    fit = estimate_all(prep.y, prep.X, prep.w, prep.codes, prep.starts, prep.area_ids, prep.z, prep.yh,
                       prep.yh2, varest, vce_code, True, bs=False)
    if fit.sigma_eta2 < 0:
        raise ValueError("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
    model = LMMResult(varest, prep.xvars, prep.zvars, prep.yhatvars, prep.yhat2vars, fit, prep, "robust", True)
    if verbose:
        print(model.summary())

    # ---- census ----
    addv = list(dict.fromkeys(as_list(addvars) + ([plinevar] if plinevar else [])))
    varinmodel = model.xvar + [pwcensus, area]
    extra = model.zvar + [v for v in model.yhat + model.yhat2 if v != "_one"] + addv
    cen = Census(matin, varinmodel, area, extra)
    cen._Xc = np.column_stack([cen.mat(model.xvar), np.ones(cen.n)])
    cen._wc = cen.col(pwcensus)
    plan = AggPlan(cen.area, aggids)
    names = indicator_names(fgt, plines_used, ge, gini)
    plv = {plinevar: cen.col(plinevar)} if plinevar else None

    # ---- benchmark direct estimates ----
    tocollapse = _bm_tocollapse(bmind, plines_used, plinevar) if bmind else []
    if bmind:
        wb = df[wbm].to_numpy(float)
        welfare_svy = np.exp(original_y) if lny else original_y
        plv_svy = df[plinevar].to_numpy(float) if plinevar else None
        direct = _direct_bm(welfare_svy, df[area].to_numpy(float), wb, float(benchmarklevel), tocollapse,
                            plines_used, plv_svy)
        # survey-side vectors (estimation sample order) used in the bootstrap
        wb_prep = pd.Series(wb, index=df.index).loc[prep.index].to_numpy()
        plv_prep = None if plinevar is None else pd.Series(plv_svy, index=df.index).loc[prep.index].to_numpy()

    # ---- Monte Carlo CensusEB ----
    writer = YdumpWriter(ydump, cen, pwcensus, mcrep, addv) if ydump else None
    est, _ = _mc_censuseb(cen, model, fit, tr, mcrep, rng, plan, fgt, plines_used, plv, ge, gini, names,
                          writer=writer)
    if writer:
        writer.close()
    finvars = list(names)
    if bmind:
        est = _apply_bm(est, plan, float(benchmarklevel), direct, tocollapse)
        finvars += _bm_cols(tocollapse)

    # ---- parametric bootstrap MSE ----
    sige_svy = np.sqrt(fit.sige2)
    xb_svy = prep.X @ fit.b_gls
    svy_area = prep.area
    mse = None
    all_beta = []
    z, repitio = 0, 0
    if verbose and bsrep:
        print(f"Number of bootstraps: {bsrep}")
    while z < bsrep:
        S_df, Emat = _mc_censuseb(cen, model, fit, tr, 1, rng, plan, fgt, plines_used, plv, ge, gini, names,
                                  doone=True)
        if bmind:
            for name in tocollapse:
                S_df["bm_Mean" if name == "theMean" else "bm_" + name] = \
                    S_df["Mean" if name == "theMean" else "avg_" + name]
        S = S_df[finvars].to_numpy()
        # survey bootstrap sample
        pos = np.searchsorted(cen.area_ids, svy_area)
        pos = np.clip(pos, 0, cen.area_ids.size - 1)
        hit = cen.area_ids[pos] == svy_area
        if not hit.all() and not s2s_spec:
            raise ValueError("ERROR: All areas within the survey should be present within the census data "
                             "(use s2s_spec=True when the survey is not a subset of the census)")
        eta_s = np.where(hit, Emat[pos], 0.0)
        if not hit.all():
            miss_ids, inv = np.unique(svy_area[~hit], return_inverse=True)
            eta_s[~hit] = rng.normal(0.0, np.sqrt(fit.sigma_eta2), miss_ids.size)[inv]
        ystar = xb_svy + eta_s + rng.normal(0.0, 1.0, svy_area.size) * sige_svy
        if bmind:
            direct_b = _direct_bm(tr.to_welfare(ystar), svy_area, wb_prep, float(benchmarklevel), tocollapse,
                                  plines_used, plv_prep)
        fb = estimate_all(ystar, prep.X, prep.w, prep.codes, prep.starts, prep.area_ids, prep.z, prep.yh,
                          prep.yh2, varest, vce_code, True, bs=False)
        if fb.sigma_eta2 < 0:
            repitio += 1
            print(f"Negative sigma eta Sq., I'm re-running this iteration...{z + 1}")
            if repitio > 20:
                raise RuntimeError("Reached a max. number of re-runs (20), sigma eta sq is still negative, "
                                   "fix the model")
            continue
        all_beta.append(fb.b_gls)
        Sb, _ = _mc_censuseb(cen, model, fb, tr, mcrep, rng, plan, fgt, plines_used, plv, ge, gini, names)
        if bmind:
            Sb = _apply_bm(Sb, plan, float(benchmarklevel), direct_b, tocollapse)
        d2 = (S - Sb[finvars].to_numpy()) ** 2
        mse = d2 if mse is None else mse + d2
        repitio = 0
        z += 1
        if verbose:
            print(".", end="" if z % 50 else f" {z}\n", flush=True)

    out = est.drop(columns=["nSim", "_level"])
    out.insert(0, "BS", float(bsrep))
    out.insert(0, "MC", float(mcrep))
    if bsrep > 0:
        mse = mse / bsrep
        for j, v in enumerate(finvars):
            out["mse_" + v] = mse[:, j]
    settings = dict(method="CensusEB", varest=varest, mcrep=mcrep, bsrep=bsrep, lny=lny, bcox=bcox,
                    lnskew=lnskew or lnskew_w)
    return EBResult(out, model, tr, settings, np.array(all_beta) if all_beta else None)


def sim_h3(data, y, x, area, **kw) -> EBResult:
    r"""``sae sim h3``: CensusEB under a Henderson III fit, with bootstrap MSE.

    Computes CensusEB estimates of welfare indicators and their parametric bootstrap MSE for every
    unit of every aggregation level. Same as :func:`sim_censuseb` with ``varest="h3"``.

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
    matin : str
        Census file written by :func:`data_import`.
    pwcensus : str
        Census expansion factor (e.g. household size); results are per individual.
    uniqid : str
        Household identifier.
    mcrep : int
        Monte Carlo simulations for the point estimates.
    bsrep : int
        Bootstrap replications for the MSE (0 for none).
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : str or list of str, optional
        Any of ``"fgt0"``, ``"fgt1"``, ``"fgt2"``, ``"ge0"``, ``"ge1"``, ``"ge2"``, ``"gini"``
        (list or space-separated string). Default ``"fgt0"``. The mean is always computed.
    weights : str or array-like, optional
        Survey weights, as a column name or a vector (Stata analytic weights, ``[aw=]``).
    zvar : list of str, optional
        Variables entering the alpha (heteroskedasticity) model directly.
    yhat : list of str, optional
        Alpha-model variables interacted with the OLS linear prediction; ``["_one"]`` adds the
        prediction itself.
    yhat2 : list of str, optional
        As ``yhat``, interacted with the squared linear prediction.
    lny : bool, default False
        The dependent variable is the log of welfare; simulated values are exponentiated.
    bcox : bool, default False
        Zero-skewness Box-Cox transformation of the dependent variable (:func:`bcskew0`).
    lnskew : bool, default False
        Zero-skewness log-shift transformation ``ln(y - k)`` (:func:`lnskew0`).
    lnskew_w : bool, default False
        As ``lnskew``, with the skewness weighted by the survey weights.
    s2s_spec : bool, default False
        Allow survey areas that are absent from the census.
    seed : int, default 3498743
        Random seed (Stata's default).
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Census variable holding a household-specific poverty line (instead of ``plines``).
    ydump : str, optional
        Path of a ``.wbsae`` file for the ``mcrep`` simulated welfare vectors.
    addvars : list of str, optional
        Census variables added to the ydump.
    method : str, optional
        Accepted for compatibility (see :func:`fit_lmm`).
    benchmarklevel : int, optional
        Digits truncated from the area identifier to obtain the benchmark level.
    bmindicator : str or list of str, optional
        ``"FGT0"`` and/or ``"MEAN"``: indicators benchmarked to direct survey estimates.
    wbm : str, optional
        Survey weight variable for the direct estimates used in benchmarking.
    verbose : bool, default False
        Print the model and progress.
    Returns
    -------
    EBResult
        ``estimates``: DataFrame with ``MC``, ``BS``, ``Unit``, ``nHHLDs``, ``nIndividuals``,
        ``Mean``, ``avg_<indicator><line>``, ``bm_*`` if benchmarking, and ``mse_<column>`` for
        each estimate. Also ``model`` (:class:`LMMResult`), ``transform`` (``transform.lam`` is
        :math:`\lambda` or :math:`k`), ``settings`` and ``boot_beta`` (GLS coefficients of the
        bootstrap refits).

    Notes
    -----
    *Point estimates.* In each of ``mcrep`` simulations, the location effect of every census area
    is drawn from its EB conditional distribution given the survey (sampled areas) or from
    :math:`N(0, \sigma^2_\eta)`, and household errors from :math:`N(0, \sigma^2_{\varepsilon,ch})`.
    Welfare is back-transformed and the indicators are averaged over simulations.

    *MSE.* Each bootstrap replication generates a census population and a matching survey from the
    fitted model, refits the model on the bootstrap survey and repeats the Monte Carlo step. The MSE
    is the average squared difference from the population values (Gonzalez-Manteiga et al. 2008).

    *Comparison with Stata.* Transformation parameters are solved exactly (Stata stops at
    \|skewness\| < 0.001), and numpy's random numbers differ from Stata's. With
    ``mcrep = bsrep = 100``, an area's point estimate varies by about 1% and its MSE by about 15%
    from run to run.

    References
    ----------
    .. [1] Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the
       bootstraps. *Journal of Statistical Computation and Simulation*, 91(16), 3304-3357.
    .. [2] Gonzalez-Manteiga, W., Lombardia, M. J., Molina, I., Morales, D. and Santamaria, L. (2008).
       Bootstrap mean squared error of a small-area EBLUP. *Journal of Statistical Computation and
       Simulation*, 78(5), 443-462.
    .. [3] Van der Weide, R. (2014). GLS estimation and empirical Bayes prediction for linear mixed
       models with heteroskedasticity and sampling weights. *World Bank Policy Research Working
       Paper* 7028.

    See Also
    --------
    model_h3, sim_reml, sim_reml2, data_import

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> # sae sim h3 Y x1 x2, area(HID) lny uniqid(hhid) pwcensus(hhsize) plinevar(pvar) ///
    >>> #     mcrep(20) bsrep(10) indicators(fgt0) aggids(0 2) matin(census)
    >>> r = wbsae.sim_h3(svy, "Y", ["x1", "x2"], "HID", lny=True, uniqid="hhid",
    ...                  pwcensus="hhsize", plinevar="pvar", mcrep=20, bsrep=10,
    ...                  indicators="fgt0", aggids=[0, 2], matin=cen)
    >>> r.estimates.columns.tolist()
    ['MC', 'BS', 'Unit', 'nHHLDs', 'nIndividuals', 'Mean', 'avg_fgt0_pvar', 'mse_Mean', 'mse_avg_fgt0_pvar']
    >>> e = r.estimates
    >>> cv = e.mse_avg_fgt0_pvar ** 0.5 / e.avg_fgt0_pvar      # coefficient of variation

    Box-Cox transformation, alpha model and benchmarking of FGT0 to domains:

    >>> r2 = wbsae.sim_h3(svy, "E_Y", ["x1", "x2"], "HID", bcox=True, zvar=["x2"],
    ...                   uniqid="hhid", pwcensus="hhsize", plinevar="pvar", mcrep=20,
    ...                   bsrep=10, indicators="fgt0", aggids=[0, 2], matin=cen,
    ...                   benchmarklevel=2, bmindicator="FGT0", wbm="weights")
    >>> "bm_fgt0_pvar" in r2.estimates.columns
    True
    """
    return sim_censuseb(data, y, x, area, varest="h3", **kw)


def sim_elleb(data, y, x, area, **kw) -> EBResult:
    r"""``sae sim elleb``: CensusEB under an ELL fit, with bootstrap MSE.

    Same as :func:`sim_h3` but with the ELL variance decomposition in the first stage
    (:func:`sim_censuseb` with ``varest="ell"``). All keyword arguments of :func:`sim_censuseb`
    are accepted.

    Returns
    -------
    EBResult

    See Also
    --------
    sim_h3, sim_censuseb
    """
    return sim_censuseb(data, y, x, area, varest="ell", **kw)
