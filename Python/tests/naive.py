"""Literal (slow, loop-based) translations of the Mata routines.

Used only by the tests to check the vectorised implementations line by line
against the original algorithms."""
import numpy as np


def panels(area):
    ids, starts = np.unique(area, return_index=True)
    order = np.argsort(starts)
    starts = starts[order]
    ends = np.append(starts[1:], len(area))
    return [(s, e) for s, e in zip(starts, ends)]


def wmean(x, w):
    w = w if x.ndim == 1 else w[:, None]
    return np.sum(x * w, axis=0) / np.sum(w)


def f_wols(y, x, wt, info, vce):
    n, k = x.shape
    xwx = np.linalg.inv(x.T @ np.diag(wt) @ x)
    b = xwx @ (x.T @ (wt * y))
    res = y - x @ b
    mse = (res @ (wt * res)) / np.mean(wt) / (n - k)
    if vce == 0:
        V = (res @ (wt * res)) * xwx / (n - k)
    elif vce == 1:
        V = (n / (n - k)) * xwx @ (((wt * res)[:, None] * x).T @ ((wt * res)[:, None] * x)) @ xwx
    elif vce == 2:
        M = np.zeros((k, k))
        for s, e in info:
            xi, ei, wi = x[s:e], res[s:e], wt[s:e]
            we = np.outer(wi * ei, wi * ei)
            M += xi.T @ we @ xi
        N = len(info)
        V = ((n - 1) / (n - k)) * (N / (N - 1)) * xwx @ M @ xwx
    else:
        V = xwx @ (x.T @ np.diag(wt ** 2) @ x) @ xwx * mse
    R2 = 1 - (res @ (wt * res)) / np.sum(wt * (y - wmean(y, wt)) ** 2)
    return b, V, res, mse, R2


def henderson_p1(y, x, wt, ehat, info):
    sxw = x.T @ np.diag(wt) @ x
    sxw2 = x.T @ np.diag(wt ** 2) @ x
    rinfo = len(info)
    xdm = np.zeros_like(x)
    ydm = np.zeros_like(y)
    sumw = np.zeros(rinfo); sumw2 = np.zeros(rinfo); ebar = np.zeros(rinfo)
    xbar = np.zeros((rinfo, x.shape[1]))
    sw2 = 0.0
    for i, (s, e) in enumerate(info):
        x1, y1, wt1 = x[s:e], y[s:e], wt[s:e]
        sw2 += np.sum(wt1 ** 2) / np.sum(wt1)
        ydm[s:e] = y1 - wmean(y1, wt1)
        xbar[i] = wmean(x1, wt1)
        xdm[s:e] = x1 - xbar[i]
        sumw[i] = np.sum(wt1)
        sumw2[i] = np.sum(wt1 ** 2)
        ebar[i] = wmean(ehat[s:e], wt1)
    keep = ~np.all(np.abs(xdm) < 1e-12, axis=0)
    xdm = xdm[:, keep]
    sxdmw = np.linalg.inv(xdm.T @ np.diag(wt) @ xdm)
    sxdmw2 = xdm.T @ np.diag(wt ** 2) @ xdm
    yxdmw = np.sum((wt * ydm)[:, None] * xdm, axis=0)
    sxw = np.linalg.inv(sxw)
    sse = wt @ (ydm ** 2) - yxdmw @ sxdmw @ yxdmw
    t2 = np.trace(sxdmw.T @ sxdmw2)
    t3 = np.trace(sxw.T @ sxw2)
    t4 = np.trace(sxw @ (xbar.T @ np.diag(sumw ** 2) @ xbar))
    s2e = sse / (np.sum(wt) - sw2 - t2)
    xwy = x.T @ (wt * y)
    s2u = (wt @ (y ** 2) - xwy @ sxw @ xwy - (np.sum(wt) - t3) * s2e) / (np.sum(wt) - t4)
    gamma = s2u / (s2u + s2e * (sumw2 / sumw ** 2))
    utilde = -np.mean(gamma * ebar) + gamma * ebar
    epst = np.zeros_like(ehat)
    for i, (s, e) in enumerate(info):
        epst[s:e] = utilde[i]
    epst = -np.mean(ehat - epst) + (ehat - epst)
    epshat = epst * (np.sqrt(s2e) / np.std(epst, ddof=1))
    return s2e, s2u, epshat


def hh_gls2(y, x, wt, sig_e, sig_n, info):
    k = x.shape[1]
    xtwex = np.zeros((k, k)); xtwewx = np.zeros((k, k)); xtwey = np.zeros(k)
    for s, e in info:
        cv = sig_e[s:e]
        v = np.diag(cv) + np.full((e - s, e - s), sig_n)
        wt1 = wt[s:e]
        cv = np.diag(cv / wt1) + (np.sum(wt1) / np.sum(wt1 ** 2)) * np.full((e - s, e - s), sig_n)
        cv = np.linalg.inv(cv)
        x1, y1 = x[s:e], y[s:e]
        xt = x1.T @ cv
        xtwex += xt @ x1
        xtwey += xt @ y1
        xtwewx += xt @ v @ cv @ x1
    inv = np.linalg.inv(xtwex)
    beta = inv @ xtwey
    return beta, inv @ xtwewx @ inv, y - x @ beta


def ebmatch(sigeta, wt, sigeps, info, area, res):
    out = []
    res = res.copy()
    for s, e in info:
        sige, peso, resi = sigeps[s:e], wt[s:e], res[s:e]
        alfach = (peso / sige) / np.sum(peso / sige)
        gammau = sigeta / (sigeta + (np.sum(peso ** 2) / (np.sum(peso) * np.sum(peso / sige))))
        out.append([area[s], gammau * (resi @ alfach),
                    sigeta - gammau ** 2 * (sigeta + sige @ (alfach ** 2))])
        res[s:e] = -(gammau * (resi @ alfach)) + resi
    return np.array(out), res


def ell_sigeta(uch, wt, info):
    N = len(info)
    wall = np.sum(wt)
    wc = np.zeros(N); ucdot = np.zeros(N); nc = np.zeros(N); tau2c = np.zeros(N)
    for a, (s, e) in enumerate(info):
        wi = wt[s:e]
        wc[a] = np.sum(wi) / wall
        ucdot[a] = wmean(uch[s:e], wi)
        nc[a] = e - s
        ech = uch[s:e] - ucdot[a]
        tau2c[a] = (1 / (nc[a] * (nc[a] - 1))) * np.sum((ech - ech.mean()) ** 2)
    num1 = np.sum(wc * (ucdot - wmean(ucdot, wc)) ** 2)
    num2 = (wc * tau2c) @ (1 - wc)
    den = wc @ (1 - wc)
    s2 = max((num1 - num2) / den, 0)
    v = 0.0
    for a in range(N):
        v += 2 * (((wc[a] / den) ** 2) * (s2 ** 2 + tau2c[a] ** 2 + 2 * s2 * tau2c[a])
                  + (((wc[a] * (1 - wc[a])) / den) ** 2) * ((tau2c[a] ** 2) / (nc[a] - 1)))
    return s2, v


def gini_fast(x, w):
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    xw = x * w
    rxw = np.cumsum(xw) - xw / 2
    return 1 - 2 * ((rxw @ w / (x @ w)) / np.sum(w))


def dense_reml_loglik(y, X, area, sub, se, s1, s2):
    n, p = X.shape
    Z1 = (area[:, None] == np.unique(area)[None, :]).astype(float)
    V = se * np.eye(n) + s1 * Z1 @ Z1.T
    if sub is not None:
        Z2 = (sub[:, None] == np.unique(sub)[None, :]).astype(float)
        V += s2 * Z2 @ Z2.T
    Vi = np.linalg.inv(V)
    XVX = X.T @ Vi @ X
    b = np.linalg.solve(XVX, X.T @ Vi @ y)
    r = y - X @ b
    return -0.5 * (np.linalg.slogdet(V)[1] + np.linalg.slogdet(XVX)[1] + r @ Vi @ r + (n - p) * np.log(2 * np.pi)), b, V
