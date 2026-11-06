"""Small numerical helpers shared across the package."""
from __future__ import annotations

import re
from typing import List, Sequence, Tuple

import numpy as np

INV_METHODS = ("invsym", "luinv", "luinv_la", "cholinv", "cholinv_la")


def check_method(method: str | None) -> str:
    """Validate the matrix inversion method option (kept for Stata compatibility).

    The GLS step inverts per-area matrices of the form diag(d) + c*J, which this
    port does in closed form (Sherman-Morrison); every allowed method therefore
    gives the same numbers, the option is only validated."""
    m = (method or "invsym").lower()
    if m not in INV_METHODS:
        raise ValueError("You've specified matrix inversion method which is not allowed: "
                         f"{method!r}; use one of {', '.join(INV_METHODS)}")
    return m


def strofreal(x: float) -> str:
    """Mimic Stata's strofreal() (%9.0g format)."""
    x = float(x)
    if x == int(x) and abs(x) < 1e9:
        return str(int(x))
    s = f"{x:.7g}"
    if "e" in s:
        mant, exp = s.split("e")
        sign = exp[0]
        digits = exp[1:].lstrip("0").rjust(2, "0")
        s = f"{mant}e{sign}{digits}"
    return s


def strtoname(s: str) -> str:
    """Mimic Stata's strtoname(): invalid characters -> '_', leading digit -> '_'."""
    out = re.sub(r"[^A-Za-z0-9_]", "_", s)
    if not out or not (out[0].isalpha() or out[0] == "_"):
        out = "_" + out
    return out[:32]


def pline_name(pl) -> str:
    """Suffix used in output names, e.g. 16.2 -> '_16_2', 'pvar' -> '_pvar'."""
    if isinstance(pl, str):
        return "_" + pl
    return strtoname(strofreal(pl))


def invsym(a: np.ndarray) -> np.ndarray:
    """Inverse of a symmetric matrix, generalized inverse if singular (like Mata invsym)."""
    a = np.asarray(a, dtype=float)
    a = 0.5 * (a + a.T)
    try:
        inv = np.linalg.inv(a)
        if np.all(np.isfinite(inv)):
            # guard against near singularity
            if np.linalg.cond(a) < 1e14:
                return inv
    except np.linalg.LinAlgError:
        pass
    return _sweep_ginv(a)


def _sweep_ginv(a: np.ndarray) -> np.ndarray:
    """Generalized inverse that zeroes rows/cols of linearly dependent columns."""
    k = a.shape[0]
    keep: List[int] = []
    for j in range(k):
        cand = keep + [j]
        sub = a[np.ix_(cand, cand)]
        if np.linalg.matrix_rank(sub, tol=1e-10 * max(1.0, np.abs(sub).max())) == len(cand):
            keep = cand
    out = np.zeros_like(a)
    if keep:
        out[np.ix_(keep, keep)] = np.linalg.inv(a[np.ix_(keep, keep)])
    return out


def rmcoll(X: np.ndarray, names: Sequence[str], w: np.ndarray | None = None,
           tol: float = 1e-9) -> Tuple[List[str], np.ndarray]:
    """Drop collinear regressors (Stata's _rmcoll, forcedrop) in the given order.

    A constant is always assumed in the model, so columns collinear with the
    constant (e.g. variables that do not vary) are dropped as well."""
    X = np.asarray(X, dtype=float)
    n = X.shape[0]
    sw = np.sqrt(w) if w is not None else np.ones(n)
    basis = [np.ones(n) * sw / np.linalg.norm(sw)]
    keep: List[int] = []
    for j in range(X.shape[1]):
        v = X[:, j] * sw
        nv = np.linalg.norm(v)
        if nv == 0:
            continue
        r = v.copy()
        for b in basis:
            r -= (b @ r) * b
        for b in basis:  # re-orthogonalise for stability
            r -= (b @ r) * b
        if np.linalg.norm(r) > tol * nv:
            basis.append(r / np.linalg.norm(r))
            keep.append(j)
    kept = [names[j] for j in keep]
    return kept, X[:, keep]


def group_codes(ids: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Codes 0..G-1 of contiguous runs in *sorted* ids, unique values, start index."""
    ids = np.asarray(ids)
    n = ids.shape[0]
    if n == 0:
        return np.empty(0, dtype=int), ids[:0], np.empty(0, dtype=int)
    change = np.empty(n, dtype=bool)
    change[0] = True
    change[1:] = ids[1:] != ids[:-1]
    codes = np.cumsum(change) - 1
    starts = np.flatnonzero(change)
    return codes, ids[starts], starts


def trunc_id(ids: np.ndarray, digits: float) -> np.ndarray:
    """Hierarchical id truncation used by aggids(): trunc(id / 10^digits)."""
    return np.trunc(np.asarray(ids, dtype=float) / (10.0 ** digits))


def gsum(codes: np.ndarray, x: np.ndarray, G: int) -> np.ndarray:
    return np.bincount(codes, weights=x, minlength=G)


def chol_draw(rng: np.random.Generator, n: int, mean: np.ndarray, V: np.ndarray) -> np.ndarray:
    """n draws of a multivariate normal N(mean, V) (rows), Cholesky like Mata cholesky()."""
    mean = np.asarray(mean, dtype=float).reshape(-1)
    V = 0.5 * (np.asarray(V, dtype=float) + np.asarray(V, dtype=float).T)
    try:
        L = np.linalg.cholesky(V)
    except np.linalg.LinAlgError:
        vals, vecs = np.linalg.eigh(V)
        L = vecs @ np.diag(np.sqrt(np.clip(vals, 0, None)))
    z = rng.standard_normal((n, mean.shape[0]))
    return mean[None, :] + z @ L.T


def as_list(x) -> List:
    if x is None:
        return []
    if isinstance(x, str):
        return x.split()
    return list(x)
