"""wbsae - Python port of the World Bank ``sae`` Stata package.

Unit-level small area estimation of poverty and inequality:
ELL, Henderson III CensusEB, REML EB (one- and two-fold nested errors),
parametric bootstrap MSE, benchmarking, and indicator processing.

Stata command                  ->  Python function
-----------------------------------------------------------------
sae data import                ->  data_import
sae data export                ->  data_export
sae model lmm / h3 / ell       ->  model_lmm / model_h3 / model_ell
sae model reml / reml2         ->  model_reml / model_reml2
sae model auto                 ->  model_auto
sae sim lmm / ell              ->  sim_lmm / sim_ell
sae sim h3 / elleb             ->  sim_h3 / sim_elleb
sae sim reml / reml2           ->  sim_reml / sim_reml2
sae sim auto                   ->  sim_auto
sae proc indicator / stats     ->  proc_indicators / proc_stats
"""
from .auto import model_auto, sim_auto, stepvif, vif
from .censuseb import EBResult, sim_censuseb, sim_elleb, sim_h3
from .data import data_export, data_import, read_census
from .ebp import sim_reml, sim_reml2
from .indicators import direct_indicators, fgt, ge, gini, stata_pctile
from .lmm import LMMResult, fit_lmm
from .proc import proc_indicators, proc_stats
from .reml import REMLResult, model_reml, model_reml2
from .sim_ell import SimResult, sim_ell, sim_lmm
from .simdata import make_population, make_survey
from .transforms import bcskew0, lnskew0

__version__ = "1.0.0"


def model_lmm(data, y, x, area, varest, **kw):
    r"""``sae model lmm``: first stage with a chosen variance decomposition.

    Same as :func:`fit_lmm` with ``new=False`` by default (ELL/PovMap OLS variance).

    Parameters
    ----------
    data, y, x, area
        As in :func:`fit_lmm`.
    varest : {"h3", "ell"}
        Variance decomposition.
    **kw
        Other arguments of :func:`fit_lmm`.

    Returns
    -------
    LMMResult

    See Also
    --------
    fit_lmm
    """
    kw.setdefault("new", False)
    return fit_lmm(data, y, x, area, varest=varest, **kw)


def model_h3(data, y, x, area, **kw):
    r"""``sae model h3``: first stage with Henderson III variance components.

    Same as :func:`fit_lmm` with ``varest="h3"`` and ``new=True`` (robust OLS variance). All
    keyword arguments of :func:`fit_lmm` are accepted.

    Returns
    -------
    LMMResult

    See Also
    --------
    fit_lmm, model_ell, sim_h3

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> m = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", zvar=["x1"])
    >>> print(m.summary())  # doctest: +ELLIPSIS
    OLS model:
    ...
    """
    kw.setdefault("new", True)
    return fit_lmm(data, y, x, area, varest="h3", **kw)


def model_ell(data, y, x, area, **kw):
    r"""``sae model ell``: first stage with ELL variance components.

    Same as :func:`fit_lmm` with ``varest="ell"`` and ``new=True``. The results include the
    sampling variance of :math:`\sigma^2_\eta` (``scalars()["var_eta_var"]``). All keyword
    arguments of :func:`fit_lmm` are accepted.

    Returns
    -------
    LMMResult

    See Also
    --------
    fit_lmm, model_h3, sim_ell

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> m = wbsae.model_ell(svy, "Y", ["x1", "x2"], "HID")
    >>> print(m.summary())  # doctest: +ELLIPSIS
    OLS model:
    ...
    """
    kw.setdefault("new", True)
    return fit_lmm(data, y, x, area, varest="ell", **kw)


_DISPATCH = {
    ("data", "import"): data_import, ("data", "export"): data_export,
    ("model", "lmm"): model_lmm, ("model", "h3"): model_h3, ("model", "ell"): model_ell,
    ("model", "reml"): model_reml, ("model", "reml2"): model_reml2, ("model", "auto"): model_auto,
    ("sim", "lmm"): sim_lmm, ("sim", "ell"): sim_ell, ("sim", "h3"): sim_h3, ("sim", "elleb"): sim_elleb,
    ("sim", "reml"): sim_reml, ("sim", "reml2"): sim_reml2, ("sim", "auto"): sim_auto,
    ("proc", "indicator"): proc_indicators, ("proc", "ind"): proc_indicators, ("proc", "stats"): proc_stats,
}


def sae(cmd: str, subcmd: str, *args, **kwargs):
    r"""Stata-style dispatcher for the ``sae`` commands.

    ``sae("sim", "h3", ...)`` calls :func:`sim_h3`, ``sae("model", "reml2", ...)`` calls
    :func:`model_reml2`, and so on.

    Parameters
    ----------
    cmd : {"data", "model", "sim", "proc"}
        Command (``"simulate"``, ``"simulation"`` and ``"process"`` are accepted).
    subcmd : str
        Subcommand: ``import``, ``export``; ``lmm``, ``h3``, ``ell``, ``reml``, ``reml2``, ``auto``;
        ``elleb``; ``indicator`` (or ``ind``), ``stats``.
    *args, **kwargs
        Arguments of the target function.

    Returns
    -------
    object
        The value of the target function.

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> m = wbsae.sae("model", "h3", svy, "Y", ["x1", "x2"], "HID")
    >>> type(m).__name__
    'LMMResult'
    """
    cmd = {"simulation": "sim", "simulate": "sim", "process": "proc"}.get(cmd, cmd)
    f = _DISPATCH.get((cmd, subcmd))
    if f is None:
        raise ValueError(f"unrecognized subcommand: sae {cmd} {subcmd}")
    return f(*args, **kwargs)


__all__ = [n for n in dir() if not n.startswith("_")]
