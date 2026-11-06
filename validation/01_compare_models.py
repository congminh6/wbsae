"""Stage 1 - first-stage models: Stata log vs Python vs R, to Stata's display precision.

A value 'matches' when |port - Stata| <= half a unit in the last digit Stata printed.
Output: results/01_model_compare.csv (one row per value) and a summary on screen.
"""
import numpy as np
import pandas as pd

from _common import MODEL_STEPS, PORT, RESULTS, SCALAR_MAP, display_tol, stata_logs

logs = stata_logs()
rows = []
for step, (log, stem) in MODEL_STEPS.items():
    st = logs[log]
    for lang, folder in PORT.items():
        coef = pd.read_csv(folder / f"{stem}_coef.csv")
        sc = pd.read_csv(folder / f"{stem}_scalars.csv").iloc[0]
        for e in st["coef"]:
            if e["model"] == "re":            # REML: Stata reports sd(), ports report var()
                idx = int(e["term"].split("#")[1])
                names = ["var(area)", "var(subarea)", "var(Residual)"] if step[0] == "5" else ["var(area)", "var(Residual)"]
                rows.append(dict(step=step, lang=lang, item=f"sd of {names[idx]}", stata=float(e["coef"]),
                                 port=float(np.sqrt(sc[names[idx]])), tol=display_tol(e["coef"])))
                continue
            t = coef[(coef.model == e["model"]) & (coef.term == e["term"])]
            if t.empty:
                rows.append(dict(step=step, lang=lang, item=f"{e['model']} {e['term']} MISSING IN PORT",
                                 stata=float(e["coef"]), port=np.nan, tol=np.nan))
                continue
            rows.append(dict(step=step, lang=lang, item=f"{e['model']} {e['term']} coef", stata=float(e["coef"]),
                             port=t.coef.iloc[0], tol=display_tol(e["coef"])))
            rows.append(dict(step=step, lang=lang, item=f"{e['model']} {e['term']} se", stata=float(e["se"]),
                             port=t.std_err.iloc[0], tol=display_tol(e["se"])))
        for k, v in st["scalars"].items():
            if k in SCALAR_MAP and SCALAR_MAP[k] in sc.index:
                rows.append(dict(step=step, lang=lang, item=SCALAR_MAP[k], stata=float(v), port=sc[SCALAR_MAP[k]],
                                 tol=display_tol(v)))
d = pd.DataFrame(rows)
d["absdiff"] = (d.port - d.stata).abs()
d["n_halfdigits_off"] = d.absdiff / d.tol
d["match"] = d.absdiff <= d.tol * 1.01 + 1e-15
d.to_csv(RESULTS / "01_model_compare.csv", index=False)
summ = d.groupby(["step", "lang"]).agg(values=("match", "size"), matching=("match", "sum"),
                                       worst=("n_halfdigits_off", "max")).reset_index()
summ.to_csv(RESULTS / "01_model_compare_summary.csv", index=False)
pd.set_option("display.width", 200)
print(summ.to_string(index=False))
print("\nSteps with a transformed dependent variable (3g, 3h, 4c, 5c) are expected to differ: Stata's"
      "\nbcskew0/lnskew0 stop at |skewness|<0.001; see 02_pin_transform.py.")
