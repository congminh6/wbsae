"""Stage 3b - are Stata's (and R's) simulated estimates consistent with the Python Monte Carlo
distribution?  Uses the K seeded Python runs from 04_python_replicates.py as reference.

For every area and statistic: z = (external - mean_K) / (sd_K * sqrt(1 + 1/K)).
Two summaries per (sim, statistic, source):
  mean_z   ~ 0 if there is no systematic shift (bias)            -> p_bias
  mean_z2  ~ 1 if the external run is no noisier than a Python run -> p_spread
p-values are calibrated by leave-one-out: each Python run is treated in turn as 'external'
against the other K-1, giving the null distribution of both summaries (so the heavy tails of
sd estimated from K runs are accounted for). With K runs the smallest attainable p is 1/(K+1).

Stata source: full results in <SAEDATA>/stata_full_<step>.dta when present (written by
stata/export_validation_fixtures.do), otherwise the 10 rows printed by `list in 1/10` in the logs.
"""
import numpy as np
import pandas as pd

from _common import FIXTURES, PORT, RESULTS, SAEDATA, SIM_STEPS, WORK, match_abbrev, stata_logs

logs = stata_logs()
ID = ("MC", "BS", "Unit", "nHHLDs", "nIndividuals", "nSim", "seed")


def summaries(x, m, s, K):
    """Column-wise (mean z, mean z^2) over areas; x, m, s are (areas x stats) or (areas,)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (x - m) / (s * np.sqrt(1 + 1 / K))
    z = np.where(np.isfinite(z), z, np.nan)
    return np.nanmean(z, axis=0), np.nanmean(z ** 2, axis=0)


rows = []
for step, log in SIM_STEPS.items():
    f = WORK / "reps" / f"{step}.csv"
    if not f.exists():
        continue
    rp = pd.read_csv(f)
    seeds = sorted(rp.seed.unique())
    K = len(seeds)
    if K < 10:
        print(f"{step}: only {K} seeds, skipped")
        continue
    cols = [c for c in rp.columns if c not in ID]
    units = np.sort(rp.Unit.unique())
    A = np.stack([rp[rp.seed == s].set_index("Unit").loc[units, cols].to_numpy(float) for s in seeds])
    M, SD = A.mean(0), A.std(0, ddof=1)
    # external sources
    ext = {}
    full = FIXTURES / f"stata_full_{step}.dta"
    if full.exists():
        st = pd.read_stata(full)
        st.columns = [match_abbrev(c, cols) or c for c in st.columns]
        ext["Stata (all areas)"] = st
    else:
        st = pd.DataFrame(logs[log]["lists"])
        st.columns = [match_abbrev(c, cols) or c for c in st.columns]
        ext["Stata (10 listed areas)"] = st
    for lang in PORT:
        ext[f"{lang} (your run)"] = pd.read_csv(PORT[lang] / f"{step}.csv")
    for who, E in ext.items():
        E = E.set_index(E["Unit"].astype(float))
        u = np.intersect1d(units, E.index.values)
        idx = np.searchsorted(units, u)
        loo = [np.delete(A, k, 0) for k in range(K)]
        null = np.array([summaries(A[k][idx], loo[k].mean(0)[idx], loo[k].std(0, ddof=1)[idx], K - 1)
                         for k in range(K)])                 # K x 2 x C
        for j, c in enumerate(cols):
            if c not in E.columns:
                continue
            o = summaries(E.loc[u, c].to_numpy(float), M[idx, j], SD[idx, j], K)
            nb, ns = null[:, 0, j], null[:, 1, j]
            rows.append(dict(sim=step, stat=c, source=who, n_areas=len(u), K=K,
                             mean_z=o[0], mean_z2=o[1],
                             p_bias=((np.abs(nb) >= abs(o[0])).sum() + 1) / (K + 1),
                             p_spread=((ns >= o[1]).sum() + 1) / (K + 1),
                             rel_diff_of_means=E.loc[u, c].mean() / M[idx, j].mean() - 1))
T = pd.DataFrame(rows)
T.to_csv(RESULTS / "05_sim_consistency.csv", index=False)
pd.set_option("display.width", 220)
pd.set_option("display.max_rows", 500)
print(T.round(3).to_string(index=False))
flag = T[(T.p_bias <= 0.05) | (T.p_spread <= 0.05)]
print(f"\n{len(flag)} of {len(T)} tests at p<=0.05 (about {0.1 * len(T):.0f} expected by chance with two tests each):")
print(flag.round(3).to_string(index=False))
