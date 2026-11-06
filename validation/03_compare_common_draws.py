"""Compare R and Python outputs produced with identical random numbers (03_common_draws.*)."""
import numpy as np
import pandas as pd

from _common import RESULTS, WORK

rows = []
for f in sorted(WORK.glob("common_py_*.csv")):
    k = f.stem.split("_")[-1]
    rf = WORK / f"common_r_{k}.csv"
    if not rf.exists():
        continue
    p, r = pd.read_csv(f), pd.read_csv(rf)
    m = p.merge(r, on="Unit", suffixes=("_py", "_r"))
    for c in p.columns:
        if c == "Unit" or c + "_r" not in m:
            continue
        a, b = m[c + "_py"].to_numpy(float), m[c + "_r"].to_numpy(float)
        rel = np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-12))
        rows.append(dict(step=k, column=c, rows_py=len(p), rows_r=len(r), matched=len(m), max_rel_diff=rel))
d = pd.DataFrame(rows)
d.to_csv(RESULTS / "03_common_draws_compare.csv", index=False)
pd.set_option("display.width", 200)
print(d.pivot_table(index="step", columns="column", values="max_rel_diff").to_string(float_format=lambda v: f"{v:.1e}"))
