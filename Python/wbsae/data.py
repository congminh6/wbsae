"""``sae data import`` / ``sae data export`` equivalents."""
from __future__ import annotations

import os
import warnings
from typing import List, Optional, Sequence, Union

import numpy as np
import pandas as pd

from ._io import SaeFile, SaeWriter
from ._utils import as_list


def _read_any(datain) -> pd.DataFrame:
    if isinstance(datain, pd.DataFrame):
        return datain
    path = str(datain)
    ext = os.path.splitext(path)[1].lower()
    if ext == ".dta":
        return pd.read_stata(path, convert_categoricals=False)
    if ext == ".parquet":
        return pd.read_parquet(path)
    if ext in (".csv", ".txt"):
        return pd.read_csv(path)
    if ext in (".pkl", ".pickle"):
        return pd.read_pickle(path)
    raise ValueError(f"Unsupported input format: {path}")


def _write_any(df: pd.DataFrame, path: str, saveold: bool = False) -> None:
    ext = os.path.splitext(path)[1].lower()
    if ext == "":
        path, ext = path + ".dta", ".dta"
    if ext == ".dta":
        df.to_stata(path, write_index=False, version=114 if saveold else 118)
    elif ext == ".parquet":
        df.to_parquet(path, index=False)
    elif ext == ".csv":
        df.to_csv(path, index=False)
    elif ext in (".pkl", ".pickle"):
        df.to_pickle(path)
    else:
        raise ValueError(f"Unsupported output format: {path}")


def data_import(datain, varlist: Sequence[str], area: str, uniqid: str, dataout: str,
                verbose: bool = True) -> str:
    r"""Import target (census) data (``sae data import``).

    Writes the census variables that the simulations need to a column file in the portable
    ``.wbsae`` format, shared with the R package ``wbsae``.

    Parameters
    ----------
    datain : pandas.DataFrame or str
        Data frame, or path of a ``.dta``, ``.csv`` or ``.parquet`` file.
    varlist : list of str
        Variables to store: covariates, expansion factor, poverty-line variable, alpha-model
        variables and any variables to be passed with ``addvars``.
    area : str
        Numeric area identifier, hierarchical if estimates are wanted at several levels.
    uniqid : str
        Numeric household identifier. ``area`` and ``uniqid`` must identify rows uniquely.
    dataout : str
        Path of the file to write.
    verbose : bool, default True
        Warn about missing values in the stored variables.

    Returns
    -------
    str
        ``dataout``.

    Notes
    -----
    Rows are sorted by ``area`` and ``uniqid``, and columns are stored in alphabetical order, as in
    Stata. Missing values are kept; the simulation functions exclude census households with a
    missing model variable. Stata's Mata files cannot be read; re-import the census from the
    original data.

    See Also
    --------
    read_census, data_export, sim_h3

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                   dataout="census.wbsae")
    'census.wbsae'
    >>> wbsae.read_census("census.wbsae").shape
    (5000, 6)
    """
    df = _read_any(datain)
    sortvar = [area, uniqid]
    cols = sorted(set(as_list(varlist)) | set(sortvar))
    miss = [c for c in cols if c not in df.columns]
    if miss:
        raise KeyError(f"Variable(s) {miss} not in the datain, please check.")
    for v in sortvar:
        if not pd.api.types.is_numeric_dtype(df[v]):
            raise TypeError(f"Your variable ({v}) in the target data set is not numeric, "
                            "please provide numeric IDs.")
    if df.duplicated(sortvar).any():
        raise ValueError(f"Identifiers ({area} {uniqid}) not unique, please provide unique identifier")
    df = df.sort_values(sortvar, kind="mergesort")
    with SaeWriter(dataout, df.shape[0], cols, kind="census",
                   meta={"area": area, "uniqid": uniqid}) as wr:
        for c in cols:
            v = pd.to_numeric(df[c], errors="coerce").to_numpy(dtype=float)
            nmiss = int(np.isnan(v).sum())
            if nmiss and verbose:
                warnings.warn(f"Caution, {nmiss} observations are missing for {c}")
            wr.write(v)
    return dataout


def data_export(matasource: str, numfiles: int = 1, prefix: Optional[str] = None,
                datasave: Optional[str] = None, saveold: bool = False
                ) -> Union[pd.DataFrame, List[pd.DataFrame]]:
    r"""Export a ydump or census file (``sae data export``).

    Reads a ``.wbsae`` file, typically the simulated welfare vectors saved with the ``ydump``
    option, into one or more data frames, and optionally saves them.

    Parameters
    ----------
    matasource : str
        Path of the ``.wbsae`` file.
    numfiles : int, default 1
        Split the columns into this many data frames; the last one takes the remainder.
    prefix : str, optional
        Rename ``_YHAT1, _YHAT2, ...`` to ``prefix1, prefix2, ...``.
    datasave : str, optional
        Output path (``.dta``, ``.csv`` or ``.parquet``; no extension means ``.dta``). With
        ``numfiles > 1``, ``_1``, ``_2``, ... are added to the name.
    saveold : bool, default False
        Write ``.dta`` files in Stata 13 format.

    Returns
    -------
    pandas.DataFrame or list of pandas.DataFrame

    See Also
    --------
    proc_indicators, read_census

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> r = wbsae.sim_ell(svy, "Y", ["x1", "x2"], "HID", matin=cen, pwcensus="hhsize",
    ...                   uniqid="hhid", rep=5, lny=True, ydump="ydump.wbsae")
    >>> wbsae.data_export("ydump.wbsae").columns.tolist()[:5]
    Your output will not be saved, please use the datasave() option
    ['_ByID', '_ID', '_WEIGHT', '_YHAT1', '_YHAT2']
    """
    f = SaeFile(matasource)
    names = list(f.columns)
    c = len(names)
    if numfiles > c:
        raise ValueError("You have requested more files than variables in the ydump data")
    if datasave is None:
        print("Your output will not be saved, please use the datasave() option")

    def frame(sel):
        d = pd.DataFrame({n: f.col(n) for n in sel})
        if prefix:
            d = d.rename(columns={n: prefix + n[len("_YHAT"):] for n in sel if n.startswith("_YHAT")})
        return d

    if numfiles == 1:
        d = frame(names)
        if datasave:
            _write_any(d, datasave, saveold)
        return d
    per = c // numfiles
    bounds = list(np.cumsum([per] * numfiles))
    bounds[-1] += c % numfiles
    out, start = [], 0
    for k, end in enumerate(bounds, 1):
        d = frame(names[start:end])
        if datasave:
            root, ext = os.path.splitext(datasave)
            _write_any(d, f"{root}_{k}{ext or '.dta'}", saveold)
        out.append(d)
        start = end
    return out


def read_census(path: str) -> pd.DataFrame:
    r"""Read a whole ``.wbsae`` file into a data frame.

    Parameters
    ----------
    path : str
        Path of a census or ydump file.

    Returns
    -------
    pandas.DataFrame
        One column per stored variable.

    See Also
    --------
    data_import, data_export

    Examples
    --------
    >>> import wbsae
    >>> from wbsae.simdata import make_population, make_survey
    >>> pop = make_population(n_obs=5000)
    >>> svy = make_survey(pop, frac=0.2)
    >>> cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID", uniqid="hhid",
    ...                         dataout="census.wbsae", verbose=False)
    >>> wbsae.read_census(cen).columns.tolist()
    ['HID', 'hhid', 'hhsize', 'pvar', 'x1', 'x2']
    """
    f = SaeFile(path)
    return pd.DataFrame({n: f.col(n) for n in f.columns})
