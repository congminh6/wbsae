"""Builds COMPARISON.md (stage-by-stage Stata vs R vs Python) from the results/ tables.
Run after scripts 01-07."""
import numpy as np
import pandas as pd

from _common import RESULTS, VAL

R = lambda f: pd.read_csv(RESULTS / f)
out = []
w = out.append


def md(df, floatfmt="{:.4g}"):
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                cells.append("" if pd.isna(v) else floatfmt.format(v))
            else:
                cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


STEP_LABEL = {
    "2a": "ELL", "2b": "ELL + zvar(x1) alfatest", "2c": "ELL + yhat(x1)", "2d": "ELL + yhat2(x1)",
    "2e": "ELL (first stage of sim ell)", "3a": "H3", "3b": "H3 + zvar(x1) alfatest", "3c": "H3 + yhat(x1)",
    "3d": "H3 + yhat2(x1)", "3g": "H3 lnskew_w zvar(x2) [aw]", "3h": "H3 bcox zvar(x2) [aw]",
    "4a": "REML one-fold", "4c": "REML lnskew", "5a": "REML two-fold", "5c": "REML two-fold lnskew"}

# ------------------------------------------------------------------ header
w("# Stata vs R vs Python: stage-by-stage comparison of the `sae` ports\n")
w("Data: `Stata/do/sae/survey.dta` (4,000 households, 400 areas) and `census.dta` (20,000 households). "
  "Commands: do-files 2–5, reproduced option for option in `Python/stata_tests` and `R/stata_tests`. "
  "Stata reference: the texdoc logs in `run_results/stata/do` plus the full outputs, full-precision "
  "transform parameters and the 2f ydump written by `stata/export_validation_fixtures.do`.\n")

m = R("01_model_compare.csv")
untr = m[~m.step.isin(["3g", "3h", "4c", "5c"])]
pin = R("02_pinned_transform.csv")
pin = pin[pin.run == "stata_value"]
cd = R("03_common_draws_compare.csv")
cdv = cd[~cd.column.isin(["MC", "BS", "nSim", "nHHLDs", "nIndividuals"])]
yd = R("06_ydump_indicator_check.csv")
cons = R("05_sim_consistency.csv")
st_cons = cons[cons.source.str.startswith("Stata")]
pw = R("07_pairwise_summary.csv")
ss = R("07_stata_rerun_vs_log.csv")

w("## Summary\n")
summ = pd.DataFrame([
    ["1. First-stage models (untransformed y)", "Stata log vs R, Python",
     f"{int(untr[untr.lang=='python'].match.sum())}/{(untr.lang=='python').sum()} values (Python), "
     f"{int(untr[untr.lang=='r'].match.sum())}/{(untr.lang=='r').sum()} (R) equal to every digit Stata prints", "**Identical**"],
    ["1b. Transformed y (lnskew, lnskew_w, bcox)", "same, with Stata's full-precision λ / k",
     f"{int(pin.match.sum())}/{len(pin)} values equal to every printed digit (one REML sd off by 1.4e-7, REML tolerance)",
     "**Identical** once λ/k pinned"],
    ["2. Simulation logic", "R vs Python on one shared stream of random numbers",
     f"max relative difference {cdv[cdv.step.isin(['2e','3f','3g','3h'])].max_rel_diff.max():.0e} (ELL, H3); "
     f"{cdv[cdv.step.str[0].isin(['4','5'])].max_rel_diff.max():.0e} (REML, optimiser tolerance)", "**Identical**"],
    ["3. Indicator / aggregation code", "ports' indicator code run on Stata's own 2f ydump vs Stata's output",
     f"FGT0 and its s.e.: max diff {yd[yd.stat.str.contains('fgt')].max_abs_diff.max():.0e}; Mean / StdErr "
     f"{yd[yd.stat.isin(['Mean','StdErr'])].max_abs_diff.max():.0e} (ydump exported as float)", "**Identical**"],
    ["4. Simulation outputs, all areas", "Stata full output, your R and Python runs vs Monte Carlo spread of 25–40 seeded runs",
     f"{len(cons)} calibrated tests, {int(((cons.p_bias<=0.05)|(cons.p_spread<=0.05)).sum())} at p ≤ 0.05 "
     f"(≈{0.1*len(cons):.0f} expected by chance); Stata: {int(((st_cons.p_bias<=0.05)|(st_cons.p_spread<=0.05)).sum())} of {len(st_cons)}",
     "**Same distribution**, no bias"],
], columns=["Stage", "Comparison", "Result", "Verdict"])
w(md(summ) + "\n")
w("Bottom line: R and Python reproduce Stata **exactly** at every deterministic stage. Simulated "
  "estimates differ only by Monte Carlo noise, because Stata, numpy and R use different random-number "
  "generators. The differences have the same size as those between two Stata runs of the same command.\n")

# ------------------------------------------------------------------ stage 1
w("## Stage 1 — First-stage model fit\n")
w("Every coefficient, standard error and `e()` scalar Stata prints (OLS, alpha model, GLS, σ²η, ratio, "
  "σ²ε, sampling variance of σ²η, R², adj. R², RMSE, F; REML coefficients and sd's) compared with the "
  "port. A value **matches** when |port − Stata| ≤ half a unit in the last digit Stata displays. "
  "`worst` is the largest difference in those units (≤ 1 means equal to every displayed digit).\n")
t = m.groupby(["step", "lang"]).agg(values=("match", "size"), match=("match", "sum"),
                                     worst=("n_halfdigits_off", "max")).reset_index()
t = t.pivot(index="step", columns="lang").reset_index()
t.columns = ["step", "values", "_v", "match_Python", "match_R", "worst_Python", "worst_R"]
t = t.drop(columns="_v")
t.insert(1, "model", t.step.map(STEP_LABEL))
w(md(t, "{:.2f}") + "\n")
w("Steps 3g, 3h, 4c, 5c use a transformed dependent variable, and differ **only** through the "
  "transformation parameter (Stage 1b).\n")
w("Example: GLS, `sae model ell Y x1 x2, area(HID)` (2a)\n")
ex = m[(m.step == "2a") & (m.item.str.startswith("gls"))].pivot_table(index="item", columns="lang",
                                                                      values=["stata", "port"]).reset_index()
ex.columns = ["item", "Python", "R", "Stata", "_"]
w(md(ex[["item", "Stata", "Python", "R"]], "{:.9g}") + "\n")

# ------------------------------------------------------------------ stage 1b
w("## Stage 1b — Transformation parameters (bcskew0, lnskew0, lnskew0w)\n")
tp = R("06_transform_params.csv").rename(columns={"Unnamed: 0": "parameter"})
w(md(tp, "{:.12g}") + "\n")
w("Stata's `bcskew0` / `lnskew0` stop iterating once |skewness| < 0.001. At Stata's λ the skewness of the "
  "transformed E_Y is 0.000564, which is what Stata prints. The ports solve for zero skewness to machine "
  "precision. Re-running the ports with Stata's full-precision values:\n")
pt = pin.copy()
pt["halfdigits_off"] = (pt.port - pt.stata).abs() / pt.tol
pt = pt.groupby("step").agg(values=("match", "size"), match=("match", "sum"), worst=("halfdigits_off", "max")).reset_index()
pt.insert(1, "model", pt.step.map(STEP_LABEL))
w(md(pt, "{:.2f}") + "\n")
w("The single 5c miss is the area sd: 0.15338306 vs Stata 0.1533832 (difference 1.4e-7). That is REML convergence tolerance, "
  "not the transform. **Conclusion:** the transformed-model differences come entirely from λ/k precision. "
  "To replicate Stata digit for digit, the ports need an option to take λ/k as input.\n")

# ------------------------------------------------------------------ stage 2
w("## Stage 2 — Simulation logic with identical random numbers (R vs Python)\n")
w("Every `sae sim` of the do-files runs in both languages, with numpy's generator and R's `rnorm`/`rgamma` "
  "replaced by readers of one shared stream (`03_common_draws.*`). The runs use mcrep=20, bsrep=5 and rep=50 to "
  "keep the stream small. Max relative difference over all areas:\n")
cp = cdv.pivot_table(index="step", columns="column", values="max_rel_diff")
cp = cp.reset_index()
w(md(cp, "{:.1e}") + "\n")
w("ELL and H3 agree to rounding error, MSEs included. REML runs agree to ~1e-7 to 1e-6 because the REML optimisers "
  "stop at slightly different points; the FGT indicators are still identical. So R and Python execute the "
  "same algorithm, draw for draw. 2f (non-normal, resampled errors) uses index draws and is covered by Stages 3 and 4.\n")
w("Against Stata, the same algorithm was checked by reading the Mata/ado code side by side "
  "(`_s2cs_base0`, `_s2sc_sim_cols2`, `_s2sc_sim_molina`, `_ebcensus4`, `_s2sc_sim_ebp`, `_s2sc_sim_ebp2`, "
  "`ebp_match_double`, bootstrap loops in `sae_mc_bs.ado` / `sae_ebp*.ado`). See README, code review.\n")

# ------------------------------------------------------------------ stage 3
w("## Stage 3 — Indicator and aggregation stage on Stata's own simulated welfare\n")
w("The ports' indicator code (`compute_block` + `SimAccumulator`) was run on the 100 welfare vectors "
  "Stata saved in the 2f ydump (20,000 households, aggids 0 and 5) and compared with Stata's 2f output "
  "for all 401 rows. This isolates aggregation, FGT and standard errors from the random draws.\n")
w(md(yd, "{:.2e}") + "\n")
w("FGT0 and its standard error agree to machine precision. Mean/StdErr differ at 3e-8 only because "
  "`sae data export` stores `_YHAT*` as float (7 digits).\n")

# ------------------------------------------------------------------ stage 4
w("## Stage 4 — Simulation outputs on all areas\n")
w("### 4a. Side by side\n")
w("Average over areas of each statistic, and the root-mean-square difference between each pair "
  "compared with `expected_rms`, the RMS difference between two correct runs (√2 × Monte Carlo sd "
  "from 25–40 seeded Python runs). `corr` is the correlation across areas.\n")
pv = pw.copy()
cols = ["sim", "stat", "areas", "mean_Stata", "mean_Python", "mean_R", "expected_rms_diff",
        "rms_Stata_Python", "rms_Stata_R", "rms_Python_R", "corr_Stata_Python", "corr_Stata_R", "corr_Python_R"]
pv = pv[cols].rename(columns={"expected_rms_diff": "expected_rms"})
w(md(pv, "{:.4g}") + "\n")
w("Every RMS difference between packages (Stata–Python, Stata–R, Python–R) is the size expected from Monte Carlo noise alone. "
  "Averages over areas agree to about 0.1% for the Mean and 0.001 for FGT0. For EB/CensusEB, area point estimates correlate "
  "0.996–0.9995 across packages. For ELL, which does not condition on the survey, area differences are pure noise. "
  "Area MSEs from 100 bootstraps are noisy in every package (run-to-run sd ≈ 15%).\n")
w("### 4b. Calibrated consistency test\n")
w("z = (external − mean of K Python runs) / (sd·√(1+1/K)) per area. `mean_z` should be ≈ 0 (no shift) "
  "and `mean_z2` ≈ 1 (no extra noise). p-values come from leave-one-out on the Python runs, with a minimum of 1/(K+1).\n")
c2 = cons[["sim", "stat", "source", "n_areas", "K", "mean_z", "mean_z2", "p_bias", "p_spread", "rel_diff_of_means"]]
for src in ["Stata (all areas)", "r (your run)", "python (your run)"]:
    w(f"**{src}**\n")
    w(md(c2[c2.source == src].drop(columns="source"), "{:.3f}") + "\n")
n05 = int(((cons.p_bias <= 0.05) | (cons.p_spread <= 0.05)).sum())
w(f"{n05} of {len(cons)} tests reach p ≤ 0.05. About {0.1*len(cons):.0f} would by chance, and the hits "
  "are spread across sources (one is your own Python run). No statistic shows a systematic shift in any package.\n")
w("### 4c. Stata against itself\n")
w("Re-running the do-file commands in Stata (`export_validation_fixtures.do`) and comparing with the "
  "logged run (10 listed areas):\n")
w(md(ss, "{:.3g}") + "\n")
w("H3/REML point estimates repeat exactly, because their Monte Carlo step is seeded. The **bootstrap MSEs do "
  "not**. In `sae_mc_bs.ado` / `sae_ebp.ado` the bootstrap survey errors are drawn with Stata's `rnormal()` "
  "and the refits get `seed(c(rngstate))`, so they depend on the session's RNG state rather than on the default seed. ELL 2e also changes, because it depends on what ran "
  "before it in the session. On these 10 areas, Stata's two runs differ in MSE by as much as Stata differs from "
  "R or Python. So MSE differences between packages are not evidence of a porting problem.\n")

# ------------------------------------------------------------------ remarks
w("## What remains different by design\n")
w("* **λ / k precision** (Stage 1b): ports solve exactly, while Stata stops at |skew| < 0.001. Add a λ/k "
  "input option for Stata-replication runs.\n"
  "* **Random-number generators**: Stata, numpy (PCG64) and R (Mersenne-Twister) can never give the same "
  "draws. Agreement of simulated outputs is therefore statistical (Stage 4), and exact only with a shared "
  "stream (Stage 2).\n"
  "* **Deliberate deviations listed in the top-level README §6** (missing simulated welfare, negative-skew "
  "lnskew, stepvif, model auto, multi-level benchmarking, reml2 appendsvy): none is triggered by "
  "do-files 2–5.\n"
  "* **Stata's bootstrap MSEs are not reproducible across sessions** even with the default seed (4c). Set "
  "`set seed` before each `sae sim` in the article's do-files if the published MSEs must be reproducible.\n")
w("## Files\n")
w("`results/01_model_compare.csv` (every value), `02_pinned_transform.csv`, `03_common_draws_compare.csv`, "
  "`05_sim_consistency.csv`, `06_*.csv`, `07_pairwise_summary.csv`, `07_stata_rerun_vs_log.csv`. "
  "Rebuild this file with `python 08_build_comparison_md.py`.\n")
(VAL / "COMPARISON.md").write_text("\n".join(out), encoding="utf-8")
print("wrote", VAL / "COMPARISON.md")
