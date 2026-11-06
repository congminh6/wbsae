"""Stage 4 - exact checks that become possible once stata/export_validation_fixtures.do has run.

(a) Transform parameters: Stata's full-precision lambda / k vs the exact roots in wbsae, and
    (with 02_pin_transform.py --bcox-lambda ... --lnskew-k ...) the model stage with them pinned.
(b) Indicator stage, exactly: recompute Mean, StdErr and FGT0 by area from Stata's own 2f ydump
    (same simulated welfare vectors) and compare with Stata's 2f output. This isolates the
    aggregation / indicator code from the random draws; the ports implement it in
    wbsae.indicators.compute_block / SimAccumulator (FGT uses y <= z; StdErr is the sd over
    simulations with n-1).
"""
import numpy as np
import pandas as pd

from _common import FIXTURES, RESULTS, SAEDATA, match_abbrev  # noqa: E402  (sets sys.path)
import wbsae  # noqa: E402

par = FIXTURES / "stata_transform_params.dta"
if par.exists():
    p = pd.read_stata(par).iloc[0]
    s0 = pd.read_stata(SAEDATA / "survey.dta", convert_categoricals=False)
    y, w = s0["E_Y"].to_numpy(float), s0["hhweight"].to_numpy(float)
    ours = {"bcskew0_lambda": wbsae.bcskew0(y).lam, "lnskew0_k": wbsae.lnskew0(y).gamma,
            "lnskew0w_k": wbsae.lnskew0(y, w).gamma}
    t = pd.DataFrame({"stata": p[list(ours)], "wbsae_exact_root": pd.Series(ours)})
    t["diff"] = t.wbsae_exact_root - t.stata
    print(t.to_string(float_format=lambda v: f"{v:.12g}"))
    print("\nPin them with:  python 02_pin_transform.py --bcox-lambda "
          f"{float(p.bcskew0_lambda)!r} --lnskew-k {float(p.lnskew0w_k)!r}")
    t.to_csv(RESULTS / "06_transform_params.csv")
else:
    print(f"(a) skipped: {par} not found")

yd, full = FIXTURES / "stata_ydump_2f.dta", FIXTURES / "stata_full_2f_sim_ell_nonnormal.dta"
if yd.exists() and full.exists():
    from wbsae.indicators import AggPlan, SimAccumulator, compute_block, indicator_names, parse_indicators
    d = pd.read_stata(yd)
    ycols = [c for c in d.columns if c.upper().startswith("_YHAT")]
    area, wgt = d["_ID"].to_numpy(float), d["_WEIGHT"].to_numpy(float)
    s0 = pd.read_stata(SAEDATA / "survey.dta", convert_categoricals=False)
    plines = [wbsae.stata_pctile(s0["E_Y"], 25), wbsae.stata_pctile(s0["E_Y"], 75)]
    fgt, ge, gini = parse_indicators("fgt0")
    plan = AggPlan(area, [0, 5])
    names = indicator_names(fgt, plines, ge, gini)
    acc = SimAccumulator(plan, names)
    for c in ycols:                         # the port's own indicator / aggregation code
        nind, vals = compute_block(d[c].to_numpy(float), wgt, plan, fgt, plines, None, ge, gini)
        acc.add(nind, vals)
    mine = acc.frame(se=True).set_index("Unit")
    st = pd.read_stata(full).set_index("Unit")
    st.columns = [match_abbrev(c, mine.columns) or c for c in st.columns]
    rows = []
    for c in mine.columns:
        if c in st.columns and c not in ("nSim", "_level"):
            u = mine.index.intersection(st.index)
            rows.append(dict(stat=c, areas=len(u),
                             max_abs_diff=float(np.max(np.abs(mine.loc[u, c].to_numpy(float) - st.loc[u, c].to_numpy(float))))))
    r = pd.DataFrame(rows)
    print("\n(b) wbsae indicators computed on Stata's own ydump vs Stata's output (exact up to the float storage of the exported ydump):")
    print(r.to_string(index=False))
    r.to_csv(RESULTS / "06_ydump_indicator_check.csv", index=False)
else:
    print(f"(b) skipped: {yd.name} / {full.name} not found in {FIXTURES}")
