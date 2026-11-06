"""Weighted OLS used in the first stage (Mata ``_f_wols``)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from ._utils import invsym

VCE_CODES = {"none": 0, "robust": 1, "cluster": 2, "ell": 3}


@dataclass
class OLSResult:
    b: np.ndarray
    V: Optional[np.ndarray]
    resid: np.ndarray
    mse: float           # PovMap MSE: sum(w e^2)/mean(w)/(n-k)
    r2: float = np.nan
    F: float = np.nan
    r2_a: float = np.nan
    N: int = 0
    df_m: int = 0

    @property
    def rmse(self) -> float:
        return float(np.sqrt(self.mse))


def wols(y: np.ndarray, X: np.ndarray, w: np.ndarray, codes: Optional[np.ndarray] = None,
         vce: int = 1, bs: bool = False) -> OLSResult:
    """Weighted least squares.

    vce: 0 none, 1 robust, 2 cluster (clusters given by ``codes``), 3 PovMap/ELL.
    X must already contain the constant (last column).  When ``bs`` is True only
    coefficients, residuals and MSE are computed (bootstrap replications)."""
    y = np.asarray(y, dtype=float).reshape(-1)
    X = np.asarray(X, dtype=float)
    w = np.asarray(w, dtype=float).reshape(-1)
    n, k = X.shape
    xwx = invsym(X.T @ (w[:, None] * X))
    b = xwx @ (X.T @ (w * y))
    res = y - X @ b
    swrr = float(np.sum(w * res * res))
    mse = swrr / np.mean(w) / (n - k)
    if bs:
        return OLSResult(b, None, res, mse, N=n, df_m=k - 1)
    if vce == 0:
        V = swrr * xwx / (n - k)
    elif vce == 1 or (vce == 2 and (codes is None or np.unique(codes).size < 2)):
        s = (w * res)[:, None] * X
        V = (n / (n - k)) * xwx @ (s.T @ s) @ xwx
    elif vce == 2:
        G = int(codes.max()) + 1
        S = np.zeros((G, k))
        np.add.at(S, codes, (w * res)[:, None] * X)
        M = S.T @ S
        V = ((n - 1) / (n - k)) * (G / (G - 1)) * xwx @ M @ xwx
    elif vce == 3:
        V = xwx @ (X.T @ ((w ** 2)[:, None] * X)) @ xwx * mse
    else:
        raise ValueError("vce must be 0 (none), 1 (robust), 2 (cluster) or 3 (ell)")
    ybar = np.sum(w * y) / np.sum(w)
    r2 = 1.0 - swrr / np.sum(w * (y - ybar) ** 2)
    df = k - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (r2 / (1 - r2)) * ((n - k) / df) if df > 0 else np.nan
    r2a = 1 - ((n - 1) / (n - k)) * (1 - r2)
    return OLSResult(b, V, res, mse, float(r2), float(F), float(r2a), n, df)
