#!/usr/bin/env python3
"""Three-way validation: Stata vs R vs Python on the Stata fixtures.

    python validation/09_three_way_tables.py            # exact comparisons + 20-seed simulations
    python validation/09_three_way_tables.py --seeds 0  # exact comparisons only (seconds)

Reads fixtures/stata/ (written by Stata/fixtures/make_test_fixtures.do), runs the Python port
here and the R port through Rscript (validation/09_three_way_results.R), and writes

    validation/results/09_*.csv          every compared value, Stata / Python / R side by side
    paper/tables/val3_*.tex              the four tables of the validation section
    paper/validation_numbers.tex         \\newcommand macros for every number quoted in the text

so that no number in paper/validation_section.tex is typed by hand. Rerun after any change
to the ports or the fixtures and recompile the paper.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FX = ROOT / "fixtures" / "stata"
RES = ROOT / "validation" / "results"
TAB = ROOT / "paper" / "tables"
os.environ.setdefault("WBSAE_FIXTURES", str(FX))
sys.path.insert(0, str(ROOT / "Python"))
sys.path.insert(0, str(ROOT / "Python" / "tests"))

import wbsae  # noqa: E402
from wbsae.transforms import boxcox, wskew  # noqa: E402
import stata_fx as fx  # noqa: E402

X = ["x1", "x2"]
PLINES = [16, 24]
SPEC = {
    "h3_basic": ("model_h3", {}),
    "h3_w_alpha": ("model_h3", dict(weights="w", zvar=["z1"], yhat=["x1"], yhat2=["x2"])),
    "ell_basic": ("model_ell", {}),
    "ell_w_alpha": ("model_ell", dict(weights="w", zvar=["z1"])),
    "h3_vce_none": ("model_h3", dict(weights="w", vce="none")),
    "h3_vce_robust": ("model_h3", dict(weights="w", vce="robust")),
    "h3_vce_cluster": ("model_h3", dict(weights="w", vce="cluster")),
    "h3_vce_ell": ("model_h3", dict(weights="w", vce="ell")),
    "main_h3": ("model_h3", {}),
    "main_ell": ("model_ell", {}),
    "main_h3_alpha": ("model_h3", dict(zvar=["x1"])),
}
LABEL = {  # how each case is described in the paper
    "h3_basic": ("H3", "small", "--"), "h3_w_alpha": ("H3", "small", "weights, alpha, yhat, yhat2"),
    "ell_basic": ("ELL", "small", "--"), "ell_w_alpha": ("ELL", "small", "weights, alpha"),
    "h3_vce_none": ("H3", "small", "weights, \\texttt{vce(none)}"),
    "h3_vce_robust": ("H3", "small", "weights, \\texttt{vce(robust)}"),
    "h3_vce_cluster": ("H3", "small", "weights, \\texttt{vce(cluster)}"),
    "h3_vce_ell": ("H3", "small", "weights, \\texttt{vce(ell)}"),
    "main_h3": ("H3", "main", "--"), "main_ell": ("ELL", "main", "--"), "main_h3_alpha": ("H3", "main", "alpha"),
    "reml": ("REML", "small", "one-fold"), "reml2": ("REML", "small", "two-fold, \\texttt{area(2)}"),
}


# --------------------------------------------------------------------------- long-format rows
def _rows(case, quantity, values, i=None, j=None):
    v = np.atleast_1d(np.asarray(values, float)).ravel()
    i = np.arange(1, v.size + 1) if i is None else np.asarray(i)
    j = np.ones(v.size, int) if j is None else np.asarray(j)
    return pd.DataFrame(dict(case=case, quantity=quantity, i=i, j=j, value=v))


def _mat(case, quantity, M):
    M = np.atleast_2d(np.asarray(M, float))
    ii, jj = np.meshgrid(np.arange(1, M.shape[0] + 1), np.arange(1, M.shape[1] + 1), indexing="ij")
    return _rows(case, quantity, M.ravel(), ii.ravel(), jj.ravel())


def stata_exact() -> pd.DataFrame:
    out = []
    for cs in SPEC:
        st = fx.StataE(cs)
        for m in ("b_gls", "V_gls", "b_beta", "V_beta", "b_alpha", "V_alpha"):
            if m in st.matrices:
                out.append(_mat(cs, m, st.matrix(m)))
        for k, v in st.scalars.items():
            out.append(_rows(cs, "scalar:" + k, v))
    for cs, comps in (("reml", ["lns1_1_1"]), ("reml2", ["lns1_1_1", "lns2_1_1"])):
        st = fx.StataE(cs)
        out.append(_rows(cs, "beta", [st.coef("Y", v) for v in X + ["_cons"]]))
        out.append(_rows(cs, "sigma2_u", np.exp(2 * st.coef(comps[0], "_cons"))))
        if cs == "reml2":
            out.append(_rows(cs, "sigma2_u2", np.exp(2 * st.coef(comps[1], "_cons"))))
        out.append(_rows(cs, "sigma2_e", np.exp(2 * st.coef("lnsig_e", "_cons"))))
        out.append(_rows(cs, "loglik", st.scalars["ll"]))
    for name, v in fx.transforms().items():
        d, q = name.split(":")
        out.append(_rows(d, q, v))
    p = fx.read("proc_ind_small")
    for c in p.columns:
        if c not in ("Unit", "nSim"):
            out.append(_rows("proc_ind", c, p[c], i=p["Unit"]))
    return pd.concat(out, ignore_index=True)


def python_exact() -> pd.DataFrame:
    out = []
    for cs, (fun, kw) in SPEC.items():
        d = fx.read(fx.cases().loc[cs, "data"])
        m = getattr(wbsae, fun)(d, "Y", X, "HID", **kw)
        f = m.fit
        out += [_mat(cs, "b_gls", f.b_gls), _mat(cs, "V_gls", f.V_gls), _mat(cs, "b_beta", f.ols.b), _mat(cs, "V_beta", f.ols.V)]
        if f.alpha is not None:
            out += [_mat(cs, "b_alpha", f.alpha.b), _mat(cs, "V_alpha", f.alpha.V)]
        for k, v in m.scalars().items():
            out.append(_rows(cs, "scalar:" + k, v))
    svy = fx.read("svy_small")
    r = wbsae.model_reml(svy, "Y", X, "HID").fit
    out += [_rows("reml", "beta", r.beta), _rows("reml", "sigma2_u", r.sigma2_u), _rows("reml", "sigma2_e", r.sigma2_e),
            _rows("reml", "loglik", r.loglik)]
    r = wbsae.model_reml2(svy, "Y", X, "HID", 2).fit
    out += [_rows("reml2", "beta", r.beta), _rows("reml2", "sigma2_u", r.sigma2_u), _rows("reml2", "sigma2_u2", r.sigma2_u2),
            _rows("reml2", "sigma2_e", r.sigma2_e), _rows("reml2", "loglik", r.loglik)]
    t = fx.transforms()
    for dn in ("svy_small", "svy_main"):
        d = fx.read(dn)
        y, w = d["E_Y"].to_numpy(float), d["w"].to_numpy(float)
        out += [_rows(dn, "bcskew0_lambda", wbsae.bcskew0(y).lam), _rows(dn, "lnskew0_k", wbsae.lnskew0(y).gamma),
                _rows(dn, "lnskew0w_k", wbsae.lnskew0(y, w).gamma),
                _rows(dn, "bcskew0_skewness", wskew(boxcox(y, t[f"{dn}:bcskew0_lambda"]))),
                _rows(dn, "lnskew0_skewness", wskew(np.log(y - t[f"{dn}:lnskew0_k"]))),
                _rows(dn, "lnskew0w_skewness", wskew(np.log(y - t[f"{dn}:lnskew0w_k"]), w))]
    with tempfile.TemporaryDirectory() as tmp:
        yd = fx.write_wbsae_from_dta(fx.read("ydump_ell_small"), os.path.join(tmp, "y.wbsae"))
        p = wbsae.proc_indicators(yd, aggids=[0, 2], indicators="fgt0 fgt1 fgt2 ge0 ge1 ge2 gini", plines=PLINES)
    for c in p.columns:
        if c not in ("Unit", "nSim"):
            out.append(_rows("proc_ind", c, p[c], i=p["Unit"]))
    return pd.concat(out, ignore_index=True)


def python_sims(nseeds: int) -> pd.DataFrame:
    svy, pop = fx.read("svy_small"), fx.read("pop_small")
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        cen = os.path.join(tmp, "c.wbsae")
        wbsae.data_import(pop, ["x1", "x2", "z1", "hhsize", "pvar"], "HID", "hhid", cen, verbose=False)
        for s in range(1, nseeds + 1):
            e = wbsae.sim_h3(svy, "Y", X, "HID", matin=cen, pwcensus="hhsize", uniqid="hhid", mcrep=50, bsrep=50,
                             aggids=[0, 2], indicators=["fgt0"], plines=PLINES, lny=True, seed=s).estimates
            runs.append(e.assign(sim="h3", seed=s))
            e = wbsae.sim_ell(svy, "Y", X, "HID", weights="w", matin=cen, pwcensus="hhsize", uniqid="hhid", rep=50,
                              aggids=[0, 2], indicators="fgt0", plines=PLINES, lny=True, seed=s).estimates
            runs.append(e.assign(sim="ell", seed=s))
    return pd.concat(runs, ignore_index=True)


def run_r(nseeds: int):
    rs = shutil.which("Rscript")
    if rs is None:
        sys.exit("Rscript not found on PATH: install R or add its bin folder to PATH")
    subprocess.run([rs, str(ROOT / "validation" / "09_three_way_results.R"), str(ROOT), str(RES), str(nseeds)], check=True)
    r = pd.read_csv(RES / "09_r_exact.csv")
    sims = (pd.concat([pd.read_csv(RES / f"09_r_sims_{m}.csv") for m in ("h3", "ell")], ignore_index=True)
            if nseeds > 0 else None)
    return r, sims


# --------------------------------------------------------------------------- comparison
def _port_name(q, names):
    """Stata abbreviates long variable names; map them to the ports' names."""
    m = fx.match_col(q, names)
    return m if m is not None else q


def merge3(s, p, r) -> pd.DataFrame:
    pi = s[s.case == "proc_ind"]
    names = set(p.loc[p.case == "proc_ind", "quantity"])
    s = s.copy()
    s.loc[pi.index, "quantity"] = [_port_name(q, names) for q in pi.quantity]
    k = ["case", "quantity", "i", "j"]
    m = (s.rename(columns={"value": "stata"})
         .merge(p.rename(columns={"value": "python"}), on=k, how="inner")
         .merge(r.rename(columns={"value": "r"}), on=k, how="inner"))
    return m


def block_rel(m: pd.DataFrame) -> pd.DataFrame:
    """Largest difference in each (case, quantity) block, relative to the largest |Stata value| in the block."""
    def f(g):
        sc = max(np.nanmax(np.abs(g.stata)), 1e-300)
        return pd.Series(dict(n=len(g),
                              sp=np.nanmax(np.abs(g.stata - g.python)) / sc,
                              sr=np.nanmax(np.abs(g.stata - g.r)) / sc,
                              pr=np.nanmax(np.abs(g.python - g.r)) / sc))
    return m.groupby(["case", "quantity"], sort=False).apply(f, include_groups=False).reset_index()


def zstats(a: pd.DataFrame, b: pd.DataFrame, stat: str):
    ga, gb = a.groupby("Unit")[stat], b.groupby("Unit")[stat]
    ma, sa, ka = ga.mean(), ga.std(ddof=1), ga.size()
    mb, sb, kb = gb.mean(), gb.std(ddof=1), gb.size()
    u = ma.index.intersection(mb.index)
    z = (mb[u] - ma[u]) / np.sqrt(sb[u] ** 2 / kb[u] + sa[u] ** 2 / ka[u])
    z = z.replace([np.inf, -np.inf], np.nan).dropna()
    ratio = (sb[u] / sa[u]).replace([np.inf, -np.inf], np.nan).dropna()
    return dict(n=len(z), mean_z=z.mean(), mean_z2=(z ** 2).mean(), gt4=(z.abs() > 4).mean(), sdratio=ratio.median())


# --------------------------------------------------------------------------- LaTeX
def sci(x, digits=1):
    if x is None or not np.isfinite(x):
        return "--"
    if x == 0:
        return "0"
    e = int(np.floor(np.log10(abs(x))))
    if -3 <= e <= 2:
        return f"{x:.{digits + 1}g}"
    mant = x / 10 ** e
    if f"{mant:.{digits}f}" == "1." + "0" * digits or f"{mant:.{digits}f}" == "1":
        return f"$10^{{{e}}}$"
    return f"${mant:.{digits}f}\\times10^{{{e}}}$"


def fixed(x, d=3):
    return "--" if x is None or not np.isfinite(x) else f"{x:.{d}f}"


def manifest():
    m = {}
    p = FX / "manifest.txt"
    if p.exists():
        for line in p.read_text().splitlines():
            if ":" in line:
                k, v = line.split(":", 1)
                m[k.strip()] = v.strip()
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=20, help="runs per simulation per port (0 = skip)")
    a = ap.parse_args()
    RES.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)

    print("Stata reference values ...")
    s = stata_exact()
    print("Python ...")
    p = python_exact()
    print("R (Rscript) ...")
    r, r_sims = run_r(a.seeds)
    m = merge3(s, p, r)
    m.to_csv(RES / "09_three_way_values.csv", index=False)
    b = block_rel(m)
    b.to_csv(RES / "09_three_way_blocks.csv", index=False)

    mac = {}
    man = manifest()
    mac["valStataVersion"] = man.get("stata_version", "?").split(" ")[0]
    hdr = man.get("sae_ado_header", "")
    ver = re.search(r"version\s+([0-9.]+)", hdr)
    mac["valSaeVersion"] = ver.group(1) if ver else "?"
    mac["valFixtureDate"] = man.get("date", "?").rsplit(" ", 1)[0]

    # ---- Table 1: first stage, one row per case
    fs = b[b.case.isin(list(SPEC) + ["reml", "reml2"])]
    rows = []
    for cs in list(SPEC) + ["reml", "reml2"]:
        g = fs[fs.case == cs]
        meth, data, opts = LABEL[cs]
        rows.append(f"{meth} & {data} & {opts} & {int(g.n.sum())} & {sci(g.sp.max())} & {sci(g.sr.max())} & {sci(g.pr.max())} \\\\")
    lmm = fs[fs.case.isin(SPEC)]
    reml = fs[fs.case.isin(["reml", "reml2"])]
    mac["valNcases"] = str(len(SPEC) + 2)
    mac["valNvaluesFS"] = f"{int(fs.n.sum()):,}".replace(",", "{,}")
    mac["valMaxLMM"] = sci(lmm[["sp", "sr"]].to_numpy().max())
    mac["valMaxLMMpr"] = sci(lmm.pr.max())
    mac["valMaxREML"] = sci(reml[["sp", "sr"]].to_numpy().max())
    mac["valMaxREMLpr"] = sci(reml.pr.max())
    (TAB / "val3_first_stage.tex").write_text("\n".join([
        "\\begin{table}[h!]", "\\begin{center}",
        "\\caption{First stage: largest difference between implementations, relative to the largest Stata value of each quantity}",
        "\\label{tab:val3_fs}", "\\footnotesize", "\\begin{tabular}{lllrrrr}", "\\hline",
        "Model & Data & Options & Values & Stata--Python & Stata--R & Python--R \\\\", "\\hline", *rows, "\\hline",
        "\\multicolumn{7}{p{13.4cm}}{\\scriptsize Values: every element of $\\hat\\beta_{\\rm GLS}$, $\\hat\\beta_{\\rm OLS}$, "
        "the alpha-model coefficients and their variance matrices, and every \\texttt{e()} scalar the ports report under "
        "Stata's name ($\\hat\\sigma^2_\\eta$, $\\hat\\sigma^2_\\varepsilon$, $R^2$, $F$, root MSE, \\ldots). REML: "
        "$\\hat\\beta$, the variance components and the log likelihood, against \\texttt{xtmixed, reml}. "
        "Each entry is $\\max_k |a_k-b_k| / \\max_k |a^{\\rm Stata}_k|$ within a quantity, maximised over the quantities of the case.}",
        "\\end{tabular}", "\\end{center}", "\\end{table}", ""]))

    # ---- Table 2: transforms
    t = m[m.case.isin(["svy_small", "svy_main"])].set_index(["case", "quantity"])
    rows = []
    for dn, lab in (("svy_small", "small"), ("svy_main", "main")):
        for q, name in (("bcskew0_lambda", "\\texttt{bcskew0} $\\lambda$"), ("lnskew0_k", "\\texttt{lnskew0} $k$"),
                        ("lnskew0w_k", "\\texttt{lnskew0w} $k$")):
            v = t.loc[(dn, q)]
            sk = t.loc[(dn, q.split("_")[0] + "_skewness")]
            rows.append(f"{lab} & {name} & {v.stata:.8f} & {v.python:.8f} & {v.r:.8f} & {sci(sk.stata, 2)} & "
                        f"{sci(abs(sk.python - sk.stata) / abs(sk.stata), 1)} & {sci(abs(sk.r - sk.stata) / abs(sk.stata), 1)} \\\\")
    sk = m[m.case.isin(["svy_small", "svy_main"]) & m.quantity.str.endswith("skewness")]
    mac["valMaxSkew"] = sci(max((abs(sk.python - sk.stata) / abs(sk.stata)).max(), (abs(sk.r - sk.stata) / abs(sk.stata)).max()))
    par = m[m.case.isin(["svy_small", "svy_main"]) & ~m.quantity.str.endswith("skewness")]
    mac["valMaxParDiff"] = sci(max(abs(par.python - par.stata).max(), abs(par.r - par.stata).max()))
    (TAB / "val3_transforms.tex").write_text("\n".join([
        "\\begin{table}[h!]", "\\begin{center}", "\\caption{Zero-skewness transformations}", "\\label{tab:val3_tr}",
        "\\footnotesize", "\\begin{tabular}{llrrrrrr}", "\\hline",
        " & & \\multicolumn{3}{c}{Parameter} & \\multicolumn{3}{c}{Skewness at Stata's parameter} \\\\",
        "Data & Transform & Stata & Python & R & Stata & rel.\\ diff.\\ Py & rel.\\ diff.\\ R \\\\", "\\hline", *rows, "\\hline",
        "\\multicolumn{8}{p{13.4cm}}{\\scriptsize Stata stops iterating once $|$skewness$|<0.001$; the ports solve for the "
        "root exactly, hence the different parameters. Applying the ports' transformation and skewness code at "
        "Stata's parameter reproduces Stata's skewness (last two columns).}",
        "\\end{tabular}", "\\end{center}", "\\end{table}", ""]))

    # ---- Table 3: indicators on Stata's simulated welfare
    pi = m[m.case == "proc_ind"]

    def fam(q):
        for pre, lab in (("nHHLDs", "Households, individuals"), ("nIndividuals", "Households, individuals"),
                         ("Mean", "Mean"), ("StdErr", "SE(Mean)"), ("avg_fgt0", "FGT0"), ("se_fgt0", "SE(FGT0)"),
                         ("avg_fgt1", "FGT1, FGT2"), ("avg_fgt2", "FGT1, FGT2"), ("se_fgt1", "SE(FGT1, FGT2)"),
                         ("se_fgt2", "SE(FGT1, FGT2)"), ("avg_ge", "GE(0), GE(1), GE(2)"), ("se_ge", "SE(GE)"),
                         ("avg_gini", "Gini"), ("se_gini", "SE(Gini)")):
            if q.startswith(pre):
                return lab
        return q
    pi = pi.assign(fam=pi.quantity.map(fam))
    order = list(dict.fromkeys(pi.fam))
    rows = []
    for f in order:
        g = pi[pi.fam == f]
        sc = np.abs(g.stata)
        rel = lambda x, y: np.nanmax(np.abs(x - y) / np.where(sc > 0, sc, 1))  # noqa: E731
        rows.append(f"{f} & {g.quantity.nunique()} & {sci(rel(g.stata, g.python))} & {sci(rel(g.stata, g.r))} & "
                    f"{sci(rel(g.python, g.r))} \\\\")
    sc = np.where(np.abs(pi.stata) > 0, np.abs(pi.stata), 1)
    ex = pi.fam.isin(["Households, individuals", "FGT0", "SE(FGT0)"])
    mac["valNunits"] = str(pi.i.nunique())
    mac["valNsimInd"] = str(int(sum(c.upper().startswith("_YHAT") for c in fx.read("ydump_ell_small").columns)))
    mac["valMaxIndExact"] = sci(max((np.abs(pi.stata - pi.python) / sc)[ex].max(), (np.abs(pi.stata - pi.r) / sc)[ex].max()))
    mac["valMaxIndSmooth"] = sci(max((np.abs(pi.stata - pi.python) / sc)[~ex].max(), (np.abs(pi.stata - pi.r) / sc)[~ex].max()))
    mac["valMaxIndPR"] = sci((np.abs(pi.python - pi.r) / sc).max())
    (TAB / "val3_indicators.tex").write_text("\n".join([
        "\\begin{table}[h!]", "\\begin{center}",
        "\\caption{Indicators computed on Stata's simulated welfare: largest relative difference over all units}",
        "\\label{tab:val3_ind}", "\\footnotesize", "\\begin{tabular}{lrrrr}", "\\hline",
        "Statistic & Columns & Stata--Python & Stata--R & Python--R \\\\", "\\hline", *rows, "\\hline",
        f"\\multicolumn{{5}}{{p{{11cm}}}}{{\\scriptsize {mac['valNsimInd']} simulated welfare vectors of one "
        "\\texttt{sae sim ell} run, exported with \\texttt{sae data export}, processed by \\texttt{sae proc indicator} "
        f"(Stata) and \\texttt{{proc\\_indicators}} (ports) for {mac['valNunits']} units (areas and domains) at two poverty lines.}}",
        "\\end{tabular}", "\\end{center}", "\\end{table}", ""]))

    # ---- Table 4: simulations in distribution
    for k in ("valNseeds", "valNseedsStata", "valMaxAbsMeanZ", "valRangeMeanZtwoLo", "valRangeMeanZtwoHi",
              "valMaxShareZfour", "valSdRatioLo", "valSdRatioHi"):
        mac[k] = "??"   # placeholders when run with --seeds 0
    if a.seeds == 0:
        (TAB / "val3_simulations.tex").write_text(
            "% simulations not run: python validation/09_three_way_tables.py --seeds 20\n"
            "\\begin{table}[h!]\\caption{Simulated estimates (not run)}\\label{tab:val3_sim}\\end{table}\n")
    else:
        py_sims = python_sims(a.seeds)
        py_sims.to_csv(RES / "09_python_sims.csv", index=False)
        st = {"h3": fx.read("sim_h3_seeds"), "ell": fx.read("sim_ell_seeds")}
        stats = {"h3": [("Mean", "Mean"), ("avg_fgt0_16", "FGT0 (line 16)"), ("avg_fgt0_24", "FGT0 (line 24)"),
                        ("mse_Mean", "MSE(Mean)"), ("mse_avg_fgt0_16", "MSE(FGT0, 16)")],
                 "ell": [("Mean", "Mean"), ("avg_fgt0_16", "FGT0 (line 16)"), ("avg_fgt0_24", "FGT0 (line 24)"),
                         ("StdErr", "SE(Mean)"), ("se_fgt0_16", "SE(FGT0, 16)")]}
        rows, allz, recs = [], [], []
        for sim, lab in (("h3", "CensusEB (H3)"), ("ell", "ELL")):
            S = st[sim].copy()
            P = py_sims[py_sims.sim == sim]
            R = r_sims[r_sims.sim == sim]
            ren = {fx.match_col(c, S.columns): c for c, _ in stats[sim] if fx.match_col(c, S.columns)}
            S = S.rename(columns=ren)
            first = True
            for c, name in stats[sim]:
                if c not in S.columns or c not in P.columns or c not in R.columns:
                    continue
                zsp, zsr, zpr = zstats(S, P, c), zstats(S, R, c), zstats(P, R, c)
                recs.append(dict(sim=sim, stat=c, **{f"sp_{k}": v for k, v in zsp.items()},
                                 **{f"sr_{k}": v for k, v in zsr.items()}, **{f"pr_{k}": v for k, v in zpr.items()}))
                allz += [zsp, zsr, zpr]
                avg = [S[c].mean(), P[c].mean(), R[c].mean()]
                d = 4 if avg[0] < 1 else 2
                rows.append(f"{lab if first else ''} & {name} & {avg[0]:.{d}f} & {avg[1]:.{d}f} & {avg[2]:.{d}f} & "
                            f"{fixed(zsp['mean_z'], 2)} & {fixed(zsr['mean_z'], 2)} & {fixed(zpr['mean_z'], 2)} & "
                            f"{fixed(zsp['mean_z2'], 2)} & {fixed(zsr['mean_z2'], 2)} & {fixed(zpr['mean_z2'], 2)} \\\\")
                first = False
            rows.append("\\hline")
        pd.DataFrame(recs).to_csv(RES / "09_three_way_z.csv", index=False)
        mac["valNseeds"] = str(a.seeds)
        mac["valNseedsStata"] = str(int(st["h3"]["seed"].nunique()))
        mac["valMaxAbsMeanZ"] = fixed(max(abs(z["mean_z"]) for z in allz), 2)
        mac["valRangeMeanZtwoLo"] = fixed(min(z["mean_z2"] for z in allz), 2)
        mac["valRangeMeanZtwoHi"] = fixed(max(z["mean_z2"] for z in allz), 2)
        mac["valMaxShareZfour"] = fixed(100 * max(z["gt4"] for z in allz), 1)
        mac["valSdRatioLo"] = fixed(min(z["sdratio"] for z in allz), 2)
        mac["valSdRatioHi"] = fixed(max(z["sdratio"] for z in allz), 2)
        (TAB / "val3_simulations.tex").write_text("\n".join([
            "\\begin{table}[h!]", "\\begin{center}",
            "\\caption{Simulated estimates: Stata, Python and R in distribution}", "\\label{tab:val3_sim}",
            "\\footnotesize", "\\begin{tabular}{llrrrrrrrrr}", "\\hline",
            " & & \\multicolumn{3}{c}{Average over units} & \\multicolumn{3}{c}{Mean $z$} & \\multicolumn{3}{c}{Mean $z^2$} \\\\",
            "Method & Statistic & Stata & Python & R & S--P & S--R & P--R & S--P & S--R & P--R \\\\", "\\hline", *rows,
            f"\\multicolumn{{11}}{{p{{14cm}}}}{{\\scriptsize Each implementation ran each simulation {mac['valNseeds']} "
            f"times (Stata: {mac['valNseedsStata']}) with different seeds, \\texttt{{mcrep(50) bsrep(50)}} or \\texttt{{rep(50)}}, "
            f"on the small fixture data; {mac['valNunits']} units. For unit $a$, "
            "$z_a=(\\bar\\theta^{B}_a-\\bar\\theta^{A}_a)/\\sqrt{s^{2}_{B,a}/K_B+s^{2}_{A,a}/K_A}$ for the pair A--B. "
            "With no systematic difference, mean $z\\approx0$ and mean $z^2\\approx1$ (slightly more with few runs, as the $s$ are estimated).}",
            "\\end{tabular}", "\\end{center}", "\\end{table}", ""]))

    lines = ["% Generated by validation/09_three_way_tables.py -- do not edit by hand."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in mac.items()]
    (ROOT / "paper" / "validation_numbers.tex").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwrote {TAB}/val3_*.tex, paper/validation_numbers.tex, {RES}/09_*.csv")


if __name__ == "__main__":
    main()
