"""Processing of simulated welfare vectors stored in a ydump file.

* ``proc_indicators`` - ``sae proc indicator`` (Mata ``_s2sc_inds``)
* ``proc_stats``      - ``sae proc stats``     (Mata ``_s2sc_stats``)
"""
from __future__ import annotations

from typing import List, Optional

import numpy as np
import pandas as pd

from ._io import SaeFile
from ._utils import as_list, trunc_id
from .indicators import AggPlan, SimAccumulator, compute_block, indicator_names, parse_indicators


def _sim_names(f: SaeFile) -> List[str]:
    return [c for c in f.columns if c.startswith("_YHAT")]


def _sorted_view(f: SaeFile, area: str):
    a = f.col(area)
    order = np.argsort(a, kind="stable")
    return a[order], order


def proc_indicators(matasource: str, aggids, indicators=None, plines=None, plinevar: Optional[str] = None,
                    area: Optional[str] = None, weight: Optional[str] = None) -> pd.DataFrame:
    r"""Indicators from saved simulations (``sae proc indicator``).

    Computes indicators, averaged over simulations, from a ydump file written with the ``ydump``
    option of :func:`sim_lmm` or :func:`sim_h3`, for any poverty lines, indicators or levels.

    Parameters
    ----------
    matasource : str
        Path of the ydump file.
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    indicators : str or list of str, optional
        Any of ``"fgt0"``, ``"fgt1"``, ``"fgt2"``, ``"ge0"``, ``"ge1"``, ``"ge2"``, ``"gini"``
        (list or space-separated string). Default ``"fgt0"``. The mean is always computed.
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Poverty-line variable stored in the ydump (pass it with ``addvars``).
    area : str, optional
        Area variable (default ``_ID``).
    weight : str, optional
        Weight variable (default ``_WEIGHT``).

    Returns
    -------
    pandas.DataFrame
        ``nSim``, ``Unit``, ``nHHLDs``, ``nIndividuals``, ``Mean``, ``avg_*``, ``StdErr``, ``se_*``.

    See Also
    --------
    proc_stats, data_export

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> _ = wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", matin=cen, pwcensus="hhsize",
    ...                   uniqid="hhid", rep=10, lny=True, ydump="ydump.wbsae")
    >>> t = wbsae.proc_indicators("ydump.wbsae", aggids=[2], indicators=["fgt0", "gini"],
    ...                           plines=[15, 20])
    >>> t.columns.tolist()[4:]
    ['Mean', 'avg_fgt0_15', 'avg_fgt0_20', 'avg_gini', 'StdErr', 'se_fgt0_15', 'se_fgt0_20', 'se_gini']
    """
    pl_list = [float(p) for p in sorted(as_list(plines))] if plines is not None else []
    if plinevar and pl_list:
        raise ValueError("You must specify only one option: plinevar or plines")
    if area is not None and len(as_list(area)) > 1:
        raise ValueError("You must specify only one variable for the area() option")
    if weight is not None and len(as_list(weight)) > 1:
        raise ValueError("You must specify only one variable for the weight() option")
    plines_used = [plinevar] if plinevar else pl_list
    fgt, ge, gini = parse_indicators(indicators)
    if fgt and not plines_used:
        raise ValueError("FGT indicators require plines() or plinevar()")
    f = SaeFile(matasource)
    area = area or "_ID"
    weight = weight or "_WEIGHT"
    a, order = _sorted_view(f, area)
    w = f.col(weight)[order]
    plan = AggPlan(a, sorted(float(v) for v in as_list(aggids)))
    names = indicator_names(fgt, plines_used, ge, gini)
    plv = {plinevar: f.col(plinevar)[order]} if plinevar else None
    acc = SimAccumulator(plan, names)
    for s in _sim_names(f):
        nind, vals = compute_block(f.col(s)[order], w, plan, fgt, plines_used, plv, ge, gini)
        acc.add(nind, vals)
    return acc.frame(se=True).drop(columns="_level")


def proc_stats(matasource: str, aggids, plines=None, plinevar=None, catvar=None, contvar=None,
               area: Optional[str] = None, weight: Optional[str] = None) -> pd.DataFrame:
    r"""Profiles of the poor from saved simulations (``sae proc stats``).

    For the poor (:math:`y \le z`) and the non-poor, computes the distribution of categorical
    variables and the mean of continuous variables by unit and poverty line, averaged over
    simulations.

    Parameters
    ----------
    matasource : str
        Path of the ydump file.
    aggids : list of int
        Aggregation levels: the number of trailing digits truncated from the census area
        identifier, e.g. ``[0, 2]`` for areas and for ``trunc(area / 100)``. A level with at least as
        many digits as the identifier gives the national total (``Unit = 0``).
    plines : list of float, optional
        Poverty lines.
    plinevar : str, optional
        Poverty-line variable stored in the ydump.
    catvar : list of str, optional
        Categorical variables stored in the ydump (``addvars``).
    contvar : list of str, optional
        Continuous variables stored in the ydump.
    area, weight : str, optional
        Area and weight variables (defaults ``_ID`` and ``_WEIGHT``).

    Returns
    -------
    pandas.DataFrame
        ``nSim``, ``Unit``, ``Povline`` and, for a categorical variable ``v`` with sorted levels
        1..K, ``avg_poor_1_v_k_r`` (share of level k among the poor) and ``avg_poor_0_v_k_r``
        (among the non-poor); for a continuous variable, ``avg_poor_1_v`` and ``avg_poor_0_v``;
        with standard deviations over simulations ``se_poor_*``.

    See Also
    --------
    proc_indicators

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> _ = wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", matin=cen, pwcensus="hhsize",
    ...                   uniqid="hhid", rep=10, lny=True, ydump="ydump.wbsae",
    ...                   addvars=["x1", "x2"])
    >>> s = wbsae.proc_stats("ydump.wbsae", aggids=[4], plines=[18], catvar=["x1"],
    ...                      contvar=["x2"])
    >>> len(s)
    1
    """
    plv_names = as_list(plinevar)
    pl_list = [float(p) for p in sorted(as_list(plines))] if plines is not None else []
    if plv_names and pl_list:
        raise ValueError("You must specify only one option: plinevar or plines")
    lines = plv_names or pl_list
    if not lines:
        raise ValueError("plines() or plinevar() is required")
    catvar, contvar = as_list(catvar), as_list(contvar)
    f = SaeFile(matasource)
    area = area or "_ID"
    weight = weight or "_WEIGHT"
    a, order = _sorted_view(f, area)
    w0 = f.col(weight)[order]
    plan = AggPlan(a, sorted(float(v) for v in as_list(aggids)))
    cats = {v: f.col(v)[order] for v in catvar}
    levels = {v: np.unique(cats[v][np.isfinite(cats[v])]) for v in catvar}
    conts = {v: f.col(v)[order] for v in contvar}
    linevals = {l: f.col(l)[order] for l in plv_names}
    names: List[str] = []
    for v in catvar:
        for k in range(1, levels[v].size + 1):
            for c in (0, 1):
                names.append(f"avg_poor_{c}_{v}_{k}_r")
    for v in contvar:
        for c in (0, 1):
            names.append(f"avg_poor_{c}_{v}")
    rows_unit = plan.unit
    nrows = plan.nrows
    sims = _sim_names(f)
    store = np.zeros((len(sims), len(lines) * nrows, len(names)))
    for si, s in enumerate(sims):
        y = f.col(s)[order]
        w = w0.copy()
        bad = ~np.isfinite(y)
        w[bad] = 0.0
        for li, l in enumerate(lines):
            z = linevals[l] if isinstance(l, str) else l
            poor = (y <= z) & ~bad
            cols = []
            for v in catvar:
                for lev in levels[v]:
                    isc = cats[v] == lev
                    for c in (0, 1):
                        grp = poor if c == 1 else ~poor
                        num = np.concatenate([np.bincount(cd, weights=w * grp * isc, minlength=g)
                                              for cd, g in zip(plan.codes, plan.G)])
                        den = np.concatenate([np.bincount(cd, weights=w * grp, minlength=g)
                                              for cd, g in zip(plan.codes, plan.G)])
                        with np.errstate(invalid="ignore", divide="ignore"):
                            cols.append(num / den)
            for v in contvar:
                for c in (0, 1):
                    grp = poor if c == 1 else ~poor
                    num = np.concatenate([np.bincount(cd, weights=w * grp * conts[v], minlength=g)
                                          for cd, g in zip(plan.codes, plan.G)])
                    den = np.concatenate([np.bincount(cd, weights=w * grp, minlength=g)
                                          for cd, g in zip(plan.codes, plan.G)])
                    with np.errstate(invalid="ignore", divide="ignore"):
                        cols.append(num / den)
            store[si, li * nrows:(li + 1) * nrows, :] = np.column_stack(cols) if cols else 0.0
    mean = store.mean(axis=0)
    se = store.std(axis=0, ddof=1) if len(sims) > 1 else np.full_like(mean, np.nan)
    pov = np.concatenate([np.full(nrows, (li + 1) if isinstance(l, str) else l) for li, l in enumerate(lines)])
    out = pd.DataFrame({"nSim": float(len(sims)), "Unit": np.tile(rows_unit, len(lines)), "Povline": pov})
    for j, nm in enumerate(names):
        out[nm] = mean[:, j]
    for j, nm in enumerate(names):
        out["se_" + nm[4:]] = se[:, j]
    out["_lvl"] = np.tile(plan.level, len(lines))
    out = out.sort_values(["Povline", "Unit", "_lvl"], kind="stable").drop(columns="_lvl").reset_index(drop=True)
    if plv_names:
        out.attrs["Povline_labels"] = {i + 1: n for i, n in enumerate(plv_names)}
    return out
