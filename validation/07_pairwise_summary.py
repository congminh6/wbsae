"""Stage 3c - side-by-side summary of the full simulation outputs: Stata vs Python vs R.

For each sim and statistic (all areas): average over areas in each package, correlation across
areas and root-mean-square difference for each pair, next to the RMS difference expected between two
correct runs (sqrt(2) x Monte Carlo sd from the K seeded Python runs).
Also: Stata vs Stata - the logged run against the re-run in stata/ (first 10 areas), which shows
which Stata outputs are reproducible across sessions.
"""
import numpy as np
import pandas as pd

from _common import FIXTURES, PORT, RESULTS, SIM_STEPS, WORK, match_abbrev, stata_logs

ID = ("MC", "BS", "Unit", "nHHLDs", "nIndividuals", "nSim", "seed", "nDroppedHHLD", "YTrimed", "Min_Y", "Max_Y", "v13")
rows, rows_ss = [], []
logs = stata_logs()
for step, log in SIM_STEPS.items():
    py = pd.read_csv(PORT["python"] / f"{step}.csv").set_index("Unit")
    r = pd.read_csv(PORT["r"] / f"{step}.csv").set_index("Unit")
    st = pd.read_stata(FIXTURES / f"stata_full_{step}.dta")
    st.columns = [match_abbrev(c, py.columns) or c for c in st.columns]
    st = st.set_index("Unit")
    rp = pd.read_csv(WORK / "reps" / f"{step}.csv")
    sd = rp.groupby("Unit").std(ddof=1)
    u = py.index.intersection(r.index).intersection(st.index)
    for c in [c for c in py.columns if c not in ID]:
        v = {"Stata": st.loc[u, c].astype(float), "Python": py.loc[u, c], "R": r.loc[u, c]}
        exp_rms = float(np.sqrt(2 * np.mean(sd.loc[u, c] ** 2)))
        row = dict(sim=step, stat=c, areas=len(u), **{f"mean_{k}": x.mean() for k, x in v.items()},
                   expected_rms_diff=exp_rms)
        for a, b in (("Stata", "Python"), ("Stata", "R"), ("Python", "R")):
            row[f"rms_{a}_{b}"] = float(np.sqrt(np.mean((v[a] - v[b]) ** 2)))
            row[f"corr_{a}_{b}"] = float(np.corrcoef(v[a], v[b])[0, 1])
        rows.append(row)
    # Stata logged run vs re-run (10 listed areas)
    L = pd.DataFrame(logs[log]["lists"])
    L.columns = [match_abbrev(c, py.columns) or c for c in L.columns]
    L = L.set_index("Unit")
    for c in [c for c in py.columns if c not in ID and c in L.columns]:
        a = pd.to_numeric(L[c], errors="coerce")
        b = st.loc[L.index, c].astype(float)
        rows_ss.append(dict(sim=step, stat=c, areas=len(a), max_rel_diff=float(np.max(np.abs(a - b) / np.abs(a))),
                            identical=bool(np.max(np.abs(a - b) / np.abs(a)) < 1e-6)))
P = pd.DataFrame(rows)
P.to_csv(RESULTS / "07_pairwise_summary.csv", index=False)
SS = pd.DataFrame(rows_ss)
SS.to_csv(RESULTS / "07_stata_rerun_vs_log.csv", index=False)
pd.set_option("display.width", 250)
print(P.round(4).to_string(index=False))
print(SS.round(6).to_string(index=False))
