"""Python port of bench/3.export_bench_table.do: writes table_bench_rows.tex.

Usage: python 3_export_bench_table.py <results.csv> <texdir> [--allow-partial]
(Stata refuses unless there are exactly 1,000 populations; --allow-partial lifts that check.)"""
import sys

import numpy as np
import pandas as pd

args = [a for a in sys.argv[1:] if not a.startswith("--")]
if len(args) < 2:
    sys.exit("usage: python 3_export_bench_table.py <results.csv> <texdir> [--allow-partial]")
resfile, texdir = args
d = pd.read_csv(resfile)
for v in ["sim", "Unit", "Mean", "bm_Mean", "mse_Mean", "mse_bm_Mean", "true_Mean"]:
    assert v in d.columns, f"variable {v} not found"
L = d["sim"].nunique()
if L != 1000 and "--allow-partial" not in sys.argv:
    sys.exit(f"expected 1,000 populations, found {L} -- refusing to write")
lines = [c[len("avg_fgt0_"):] for c in d.columns if c.startswith("avg_fgt0_")]
if len(lines) != 19:
    sys.exit(f"expected 19 poverty lines, found {len(lines)}")
rows = []
for pos, p in zip([2, 5, 10, 15, 18], [10, 25, 50, 75, 90]):
    t = lines[pos - 1]
    zline = float(t.replace("_", "."))
    e_eb = d[f"avg_fgt0_{t}"] - d[f"pov__{t}"]
    e_bm = d[f"bm_fgt0_{t}"] - d[f"pov__{t}"]
    a = pd.DataFrame({"Unit": d.Unit, "e_eb": e_eb, "e_bm": e_bm, "s_eb": e_eb ** 2, "s_bm": e_bm ** 2,
                      "m_eb": d[f"mse_avg_fgt0_{t}"], "m_bm": d[f"mse_bm_fgt0_{t}"]}).groupby("Unit").mean()
    q = dict(aab_eb=(a.e_eb.abs() * 100).mean(), armse_eb=(np.sqrt(a.s_eb) * 100).mean(),
             rep_eb=(np.sqrt(a.m_eb) * 100).mean(), aab_bm=(a.e_bm.abs() * 100).mean(),
             armse_bm=(np.sqrt(a.s_bm) * 100).mean(), rep_bm=(np.sqrt(a.m_bm) * 100).mean())
    rows.append(f"{p}th ({zline:4.1f}) & {q['aab_eb']:5.2f} & {q['armse_eb']:5.2f} & {q['rep_eb']:5.2f} & "
                f"{q['aab_bm']:5.2f} & {q['armse_bm']:5.2f} & {q['rep_bm']:5.2f} \\\\")
with open(f"{texdir}/table_bench_rows.tex", "w") as fh:
    fh.write("\n".join(rows) + "\n")
print("\n".join(rows))
print(f"Wrote {texdir}/table_bench_rows.tex  ({L} populations)")
