"""Python port of bench/4.figure_bench_mse.do: reported vs realized RMSE of FGT0 at 19 lines.

Usage: python 4_figure_bench_mse.py <results.csv> <figdir> [--allow-partial]"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

args = [a for a in sys.argv[1:] if not a.startswith("--")]
if len(args) < 2:
    sys.exit("usage: python 4_figure_bench_mse.py <results.csv> <figdir> [--allow-partial]")
resfile, figdir = args
d = pd.read_csv(resfile)
L = d["sim"].nunique()
if L != 1000 and "--allow-partial" not in sys.argv:
    sys.exit(f"expected 1,000 populations, found {L} -- refusing to draw")
lines = [c[len("avg_fgt0_"):] for c in d.columns if c.startswith("avg_fgt0_")]
if len(lines) != 19:
    sys.exit(f"expected 19 poverty lines, found {len(lines)}")
rows = []
for k, t in enumerate(lines, 1):
    a = pd.DataFrame({"Unit": d.Unit, "s1": (d[f"avg_fgt0_{t}"] - d[f"pov__{t}"]) ** 2,
                      "s2": (d[f"bm_fgt0_{t}"] - d[f"pov__{t}"]) ** 2, "m1": d[f"mse_avg_fgt0_{t}"],
                      "m2": d[f"mse_bm_fgt0_{t}"]}).groupby("Unit").mean()
    a = np.sqrt(a) * 100
    rows.append(dict(ptile=5 * k, real_eb=a.s1.mean(), rep_eb=a.m1.mean(), real_bm=a.s2.mean(), rep_bm=a.m2.mean()))
pdat = pd.DataFrame(rows)
pdat.to_csv(f"{figdir}/fig_bench_mse_data.csv", index=False)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for axis, (rep, real, ttl) in zip(ax, [("rep_eb", "real_eb", "Unbenchmarked"), ("rep_bm", "real_bm", "Benchmarked")]):
    axis.plot(pdat.ptile, pdat[rep], "s--", ms=4, label="Reported (bootstrap MSE)")
    axis.plot(pdat.ptile, pdat[real], "o-", ms=4, label="Realized (empirical)")
    axis.set_title(ttl, fontsize=10)
    axis.set_xticks(range(10, 100, 20))
    axis.set_xlabel("Poverty line (percentile of welfare)")
ax[0].set_ylabel("RMSE of FGT$_0$ (×100)")
ax[1].legend(fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(f"{figdir}/fig_bench_mse.eps")
fig.savefig(f"{figdir}/fig_bench_mse.pdf")
print(pdat.round(3).to_string(index=False))
print(f"Wrote {figdir}/fig_bench_mse.eps  ({L} populations)")
