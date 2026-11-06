"""Second stage of the traditional ELL / PovMap approach (``sae sim ell`` / ``sae sim lmm``).

Port of the second stage of ``povmap.ado`` and Mata ``_s2sc_sim_cols2``.  For
each of ``rep`` simulations a full welfare vector is generated for the target
population:

    y*_ch = x_ch' beta_r + eta_c,r + eps_ch,r

Parameters (beta_r, alpha_r, sigma's) are drawn either parametrically
(beta ~ N(b_GLS, V_GLS), sigma_eta^2 ~ Gamma) or from a cluster bootstrap of
the first stage.  Location effects / household errors are drawn from normal
distributions or, semi-parametrically, from the empirical first-stage
residuals.  With ``ebest=True`` the location effects of sampled areas are drawn
from their empirical-best conditional distribution.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Sequence

import numpy as np
import pandas as pd

from ._census import Census, YdumpWriter, match_area_effects
from ._utils import as_list, check_method, chol_draw
from .data import data_export
from .indicators import AggPlan, SimAccumulator, compute_block, indicator_names, parse_indicators
from .lmm import LMMResult, alpha_sigma, bootstrap_fits, estimate_all, prepare
from .ols import VCE_CODES


@dataclass
class SimResult:
    r"""Result of :func:`sim_lmm` and :func:`sim_ell`.

    Attributes
    ----------
    model : LMMResult
        First-stage fit.
    estimates : pandas.DataFrame or None
        Means (``Mean``, ``avg_*``) and standard deviations over simulations (``StdErr``,
        ``se_*``) by unit and aggregation level.
    ydump : str or None
        Path of the ydump file.
    settings : dict
        Options used.
    """
    model: LMMResult
    estimates: Optional[pd.DataFrame]
    ydump: Optional[str]
    settings: dict

    def __repr__(self):
        s = f"ELL simulation ({self.settings})\n"
        if self.estimates is not None:
            s += self.estimates.head(20).to_string()
        return s


def _sim_params(model: LMMResult, rep: int, bootstrap: bool, etanorm: bool, epsnorm: bool,
                EB: bool, rng, vce_code: int):
    """Per-simulation parameter sets (Mata ``_s2cs_base0`` second half)."""
    f = model.fit
    hheff = f.alpha is not None
    P = []
    if not bootstrap:
        if model.varest == "h3":
            raise ValueError("Parametric drawing with H3 option is not allowed")
        if EB:
            raise ValueError("Parametric drawing with EB option is not allowed")
        bsim = chol_draw(rng, rep, f.b_gls, f.V_gls)
        s2 = f.sigma_eta2
        v = f.var_sigma_eta2
        if etanorm:
            locerr = rng.gamma(shape=s2 ** 2 / v, scale=v / s2, size=rep)
        asim = chol_draw(rng, rep, f.alpha.b, f.alpha.V) if hheff else None
        for r in range(rep):
            P.append(dict(b=bsim[r], a=None if asim is None else asim[r], maxA=f.maxA, varr=f.varr,
                          s2u=locerr[r] if etanorm else s2,
                          eta_vec=f.loc[:, 1], eps_vec=f.eps, loc=None,
                          s2e=f.ols.mse - f.sigma_eta2))
    else:
        fits = bootstrap_fits(model.prep, model.varest, vce_code, EB, rep, rng)
        for bf in fits:
            P.append(dict(b=bf.b_gls, a=None if bf.alpha is None else bf.alpha.b, maxA=bf.maxA,
                          varr=bf.varr, s2u=bf.sigma_eta2, eta_vec=bf.loc[:, 1], eps_vec=bf.eps,
                          loc=bf.loc if EB else None, s2e=bf.ols.mse - bf.sigma_eta2))
    return P


def draw_parameters(model: LMMResult, rep: int, bootstrap: bool = False, eta: str = "normal",
                    epsilon: str = "normal", ebest: Optional[bool] = None, seed: Optional[int] = 123456789,
                    vce: Optional[str] = None) -> list:
    """Draw ``rep`` parameter sets (beta, alpha, sigma's) as the second stage would use them."""
    rng = np.random.default_rng(seed)
    eb = model.ebest if ebest is None else ebest
    if model.varest == "h3":
        bootstrap = True
    return _sim_params(model, rep, bootstrap, eta == "normal", epsilon == "normal", eb, rng,
                       VCE_CODES[vce or model.vce])


def hetero_sigma(census: Census, model: LMMResult, xb: np.ndarray, a: np.ndarray, maxA: float,
                 varr: float) -> np.ndarray:
    """Household error variance in the census from the alpha model (zcond cases)."""
    parts = []
    z = census.mat(model.zvar)
    if z is not None:
        parts.append(z)
    if model.yhat:
        yh = np.ones((census.n, 1)) if model.yhat == ["_one"] else census.mat(model.yhat)
        parts.append(yh * xb[:, None])
    if model.yhat2:
        yh2 = np.ones((census.n, 1)) if model.yhat2 == ["_one"] else census.mat(model.yhat2)
        parts.append(yh2 * (xb ** 2)[:, None])
    zb = np.column_stack(parts + [np.ones(census.n)]) @ a
    with np.errstate(over="ignore"):
        return alpha_sigma(np.exp(zb), maxA, varr)


def sim_lmm(data: pd.DataFrame, y: str, x: Sequence[str], area: str, *, matin: str, pwcensus: str,
            uniqid: str, rep: int, varest: str = "ell", weights=None, eta: str = "normal",
            epsilon: str = "normal", zvar=None, yhat=None, yhat2=None, psu: Optional[str] = None,
            lny: bool = False, plines=None, plinevar: Optional[str] = None, bootstrap: bool = False,
            ebest: bool = False, seed: Optional[int] = 123456789, ydump: Optional[str] = None,
            ydumpdta: Optional[str] = None, numfiles: int = 1, prefix: Optional[str] = None,
            saveold: bool = False, results: Optional[str] = None, addvars=None, indicators=None,
            aggids=None, vce: Optional[str] = None, new: bool = False, method: Optional[str] = None,
            allmata: bool = True, colprocess: int = 1, verbose: bool = False) -> SimResult:
    r"""ELL simulation of welfare in the census (``sae sim lmm``).

    Second stage of the ELL (PovMap) method: fits the first stage, draws ``rep`` parameter sets,
    simulates welfare for every census household and computes the indicators at each aggregation
    level.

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
    rep : int
        Number of simulations.
    varest : {"ell", "h3"}, default "ell"
        Variance decomposition of the first stage.
    weights : str or array-like, optional
        Survey weights, as a column name or a vector (Stata analytic weights, ``[aw=]``).
    eta, epsilon : {"normal", "nonnormal"}
        Drawing of location effects and household errors: normal, or resampled from the empirical
        first-stage effects and residuals. Forced to normal with ``ebest``.
    zvar : list of str, optional
        Variables entering the alpha (heteroskedasticity) model directly.
    yhat : list of str, optional
        Alpha-model variables interacted with the OLS linear prediction; ``["_one"]`` adds the
        prediction itself.
    yhat2 : list of str, optional
        As ``yhat``, interacted with the squared linear prediction.
    psu : str, optional
        Primary sampling unit for the bootstrap.
    lny : bool, default False
        The dependent variable is the log of welfare; simulated values are exponentiated.
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Census variable holding a household-specific poverty line (instead of ``plines``).
    bootstrap : bool, default False
        Draw the parameters by cluster bootstrap instead of parametrically (forced for H3).
    ebest : bool, default False
        Draw the location effects of sampled areas from their empirical-best distribution
        (requires ``bootstrap`` and ``new``). Not recommended: use :func:`sim_h3` for CensusEB.
    seed : int, default 123456789
        Random seed.
    ydump : str, optional
        Path of a ``.wbsae`` file in which every simulated welfare vector is saved (columns
        ``_ByID _ID _WEIGHT _YHAT1 ...`` and ``addvars``); see :func:`data_export` and
        :func:`proc_indicators`.
    ydumpdta : str, optional
        Also export the ydump to this path (``.dta``, ``.csv``, ``.parquet``).
    numfiles, prefix, saveold
        Export options, as in :func:`data_export`.
    results : str, optional
        ``.csv`` path for the estimates.
    addvars : list of str, optional
        Census variables added to the ydump.
    indicators : str or list of str, optional
        Any of ``"fgt0"``, ``"fgt1"``, ``"fgt2"``, ``"ge0"``, ``"ge1"``, ``"ge2"``, ``"gini"``
        (list or space-separated string). Default ``"fgt0"``. The mean is always computed.
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    vce : str, optional
        OLS variance estimator (see :func:`fit_lmm`).
    new : bool, default False
        Current Stata defaults (``sim_ell`` sets it to True).
    method : str, optional
        Accepted for compatibility (see :func:`fit_lmm`).
    allmata, colprocess
        Accepted for compatibility; no effect.
    verbose : bool, default False
        Print the model and progress.
    Returns
    -------
    SimResult
        ``estimates`` (DataFrame with ``nSim``, ``Unit``, ``nHHLDs``, ``nIndividuals``, ``Mean``,
        ``avg_<indicator><line>``, ``StdErr`` and ``se_<indicator><line>``; ``<line>`` is
        ``_<plinevar>`` or the line value with ``.`` replaced by ``_``), ``model`` (first-stage
        :class:`LMMResult`), ``ydump`` (path) and ``settings``.

    Notes
    -----
    For each simulation, a parameter set is drawn (parametric: :math:`\beta^* \sim N(\hat\beta,
    \hat V)`, :math:`\sigma^{2*}_\eta` from a gamma distribution; or cluster bootstrap). Welfare is then
    simulated for every census household as :math:`x'\beta^* + \eta^*_c + \varepsilon^*_{ch}`.
    Estimates are means over simulations and ``StdErr``/``se_*`` their standard deviations. A
    household is poor when :math:`y \le z`. Results differ from Stata's by Monte Carlo error only,
    because numpy and Stata use different random-number generators.

    References
    ----------
    .. [1] Elbers, C., Lanjouw, J. O. and Lanjouw, P. (2003). Micro-level estimation of poverty and
       inequality. *Econometrica*, 71(1), 355-364.

    See Also
    --------
    sim_ell, sim_h3, proc_indicators

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> r = wbsae.sim_lmm(svy, "Y", ["x1", "x2"], "HID", matin=cen, pwcensus="hhsize",
    ...                   uniqid="hhid", rep=20, varest="ell", lny=True, plinevar="pvar",
    ...                   indicators="fgt0", aggids=[0, 2])
    >>> r.estimates.columns.tolist()
    ['nSim', 'Unit', 'nHHLDs', 'nIndividuals', 'Mean', 'avg_fgt0_pvar', 'StdErr', 'se_fgt0_pvar']
    """
    varest = varest.lower()
    eta, epsilon = eta.lower(), epsilon.lower()
    check_method(method)
    if eta not in ("normal", "nonnormal") or epsilon not in ("normal", "nonnormal"):
        raise ValueError("You must specify drawing method for eta and epsilon as normal or nonnormal")
    if plinevar and plines is not None and len(as_list(plines)):
        raise ValueError("You must specify only one option: plinevar or plines")
    if varest not in ("h3", "ell"):
        raise ValueError("Either H3 or ELL method must be specified")
    if varest == "h3" and not bootstrap:
        bootstrap = True
        print("You chose H3, parameters must be obtained via bootstrap I changed it for you.")
    if varest == "h3" and verbose:
        print("Please note that we do not recommend authors use this method of H3, please see "
              "Corral, Molina, Nguyen (2020) for the reasons.")
    if varest == "ell" and ebest:
        msg = ("Please note that we do not recommend authors use this method of ELL, please see "
               "Corral, Molina, Nguyen (2020) for the reasons. This is only provided for replication of old results.")
        if not new and bootstrap:
            raise ValueError(msg)
        print(msg)
    pl_list = [float(p) for p in sorted(as_list(plines))] if plines is not None else []
    plines_used: List = [plinevar] if plinevar else pl_list
    fgt, ge, gini = parse_indicators(indicators)
    aggids = sorted(float(a) for a in as_list(aggids)) if aggids is not None else []
    if fgt and aggids and not plines_used and indicators is not None:
        raise ValueError("FGT indicators require plines() or plinevar()")
    do_inds = bool(aggids) and (bool(plines_used) or (indicators is not None and not fgt))
    if not do_inds and not ydump:
        raise ValueError("You have requested the second stage to run, but forgot to specify where to save your "
                         "ydump, or options for processing: indicators(), aggids(), and plinevar() or plines()")
    etanorm, epsnorm = eta == "normal", epsilon == "normal"
    if ebest and (not etanorm or not epsnorm):
        print("I've changed your selection from semi-parametric to normal. When EB is chosen, only normal "
              "eta and epsilon drawings are allowed")
        etanorm = epsnorm = True
    vce = (vce or ("robust" if new else "ell")).lower()
    rng = np.random.default_rng(seed)

    # ---- first stage ----
    prep = prepare(data, y, x, area, weights, zvar, yhat, yhat2, uniqid, psu, verbose=verbose)
    fit = estimate_all(prep.y, prep.X, prep.w, prep.codes, prep.starts, prep.area_ids, prep.z, prep.yh,
                       prep.yh2, varest, VCE_CODES[vce], ebest, bs=False)
    if fit.sigma_eta2 < 0:
        raise ValueError("Your Sigma ETA sq. value is negative, please revise the model or cluster level")
    if fit.sigma_eps2 < 0:
        raise ValueError("Your variance of epsilon value is negative, please revise the model")
    model = LMMResult(varest, prep.xvars, prep.zvars, prep.yhatvars, prep.yhat2vars, fit, prep, vce, ebest)
    if verbose:
        print(model.summary())
    if rep <= 0:
        return SimResult(model, None, None, {})
    hheff = fit.alpha is not None
    params = _sim_params(model, rep, bootstrap, etanorm, epsnorm, ebest, rng, VCE_CODES[vce])

    # ---- census ----
    addv = list(dict.fromkeys(as_list(addvars) + ([plinevar] if plinevar else [])))
    varinmodel = model.xvar + [pwcensus, area]
    extra = [v for v in model.zvar + [v for v in model.yhat + model.yhat2 if v != "_one"] + addv]
    cen = Census(matin, varinmodel, area, extra)
    if verbose:
        print(f"Number of observations in target dataset: {cen.n}\nNumber of clusters in target dataset: "
              f"{cen.area_ids.size}")
    Xc = np.column_stack([cen.mat(model.xvar), np.ones(cen.n)])
    wc = cen.col(pwcensus)
    G = cen.area_ids.size
    writer = YdumpWriter(ydump, cen, pwcensus, rep, addv, {"lny": bool(lny)}) if ydump else None
    acc = None
    if do_inds:
        plan = AggPlan(cen.area, aggids)
        names = indicator_names(fgt, plines_used, ge, gini)
        acc = SimAccumulator(plan, names)
        plv = {plinevar: cen.col(plinevar)} if plinevar else None
    for s, p in enumerate(params):
        # location effects
        if ebest:
            m, v = match_area_effects(cen.area_ids, p["loc"][:, 0], p["loc"][:, 1], p["loc"][:, 2], p["s2u"])
            etas = rng.normal(m, np.sqrt(v))
        elif etanorm:
            etas = rng.normal(0.0, np.sqrt(p["s2u"]), G)
        else:
            ev = p["eta_vec"]
            etas = ev[rng.integers(0, ev.size, G)]
        xb = Xc @ p["b"]
        if epsnorm:
            if hheff:
                sig = hetero_sigma(cen, model, xb, p["a"], p["maxA"], p["varr"])
                eps = rng.normal(0.0, np.sqrt(sig))
            else:
                eps = rng.normal(0.0, np.sqrt(p["s2e"]), cen.n)
        else:
            ev = p["eps_vec"]
            eps = ev[rng.integers(0, ev.size, cen.n)]
        ysim = xb + eps + etas[cen.codes]
        if lny:
            with np.errstate(over="ignore"):
                ysim = np.exp(ysim)
        if writer:
            writer.add(ysim)
        if acc is not None:
            nind, vals = compute_block(ysim, wc, plan, fgt, plines_used, plv, ge, gini)
            acc.add(nind, vals)
        if verbose:
            print(".", end="" if (s + 1) % 50 else f" {s + 1}\n", flush=True)
    if writer:
        writer.close()
    est = None
    if acc is not None:
        est = acc.frame(se=True).drop(columns="_level")
        if results:
            est.to_csv(results, index=False)
    if ydumpdta and ydump:
        data_export(ydump, numfiles=numfiles, prefix=prefix, datasave=ydumpdta, saveold=saveold)
    settings = dict(varest=varest, bootstrap=bootstrap, eta="normal" if etanorm else "nonnormal",
                    epsilon="normal" if epsnorm else "nonnormal", ebest=ebest, rep=rep)
    return SimResult(model, est, ydump, settings)


def sim_ell(data, y, x, area, **kw) -> SimResult:
    r"""``sae sim ell``: ELL simulation with the ELL variance decomposition.

    Same as :func:`sim_lmm` with ``varest="ell"`` and ``new=True`` (robust OLS variance); all
    keyword arguments of :func:`sim_lmm` are accepted.

    Returns
    -------
    SimResult

    See Also
    --------
    sim_lmm, sim_h3

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> # sae sim ell Y x1 x2 [aw=weights], area(HID) eta(normal) eps(normal) lny ///
    >>> #     uniqid(hhid) pwcensus(hhsize) plinevar(pvar) rep(20) indicators(fgt0) aggids(0)
    >>> r = wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", weights="weights", matin=cen,
    ...                   pwcensus="hhsize", uniqid="hhid", eta="normal", epsilon="normal",
    ...                   lny=True, plinevar="pvar", rep=20, indicators="fgt0", aggids=[0])
    >>> len(r.estimates)
    100
    """
    kw.setdefault("new", True)
    return sim_lmm(data, y, x, area, varest="ell", **kw)
