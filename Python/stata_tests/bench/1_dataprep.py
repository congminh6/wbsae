"""Python port of bench/1.dataprep.do: builds the 120,000-household population popX.

Writes popX_py.dta and plines.csv to the bench results folder (never over Stata's popX.dta;
2_run_benchmark_sim.py uses Stata's popX.dta whenever it exists).  The 99+99 constant
poverty-line columns (pline_*, plinee_*) go to plines.csv instead of every row.  groupfunction's PSU means / area variance of XB are
not created because no later step uses them."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from _common import BENCH_OUT, Log, wbsae  # noqa: E402

log = Log("bench_1_dataprep", BENCH_OUT)
rng = np.random.default_rng(734137)
numobs, areasize, psusize = 120000, 3000, 200
sig_psu, sig_area, sig_eps = 0.1, 0.15, 0.5
nareas, npsu = numobs // areasize, areasize // psusize            # 40 areas, 15 PSUs each

area = np.arange(1, nareas + 1)
region = np.empty(nareas, int)
region[np.argsort(rng.uniform(size=nareas), kind="stable")] = np.ceil(np.arange(1, nareas + 1) / 10)
a = np.repeat(area, npsu * psusize)
p = np.tile(np.repeat(np.arange(1, npsu + 1), psusize), nareas)
df = pd.DataFrame(dict(area=a, region=region[a - 1], psu=p, hhid=np.arange(1, numobs + 1)))
U = lambda: rng.uniform(size=numobs)
df["x1"] = (U() <= 0.3 + .5 * a / nareas + 0.2 * p / npsu).astype(np.int8)
df["x2"] = (U() <= 0.2).astype(np.int8)
df["x3"] = (U() <= 0.1 + .2 * a / nareas).astype(np.int8)
df["x4"] = (U() <= 0.5 + 0.3 * a / nareas + 0.1 * p / npsu).astype(np.int8)
df["x5"] = np.round(np.maximum(1, rng.poisson(3, numobs) * (1 - .1 * a / nareas)))
df["x6"] = (U() <= 0.4).astype(np.int8)
df["x7"] = rng.poisson(3, numobs) * (1 * p / npsu - 1 * a / nareas + 1 * U())
for r in range(1, 5):
    df[f"lareg{r}"] = (df["region"] == r).astype(np.int8)
df["XB"] = (3 + .09 * df.x1 - .04 * df.x2 - 0.09 * df.x3 + 0.4 * df.x4 - 0.25 * df.x5 + 0.1 * df.x6
            + 0.33 * df.x7 + 0.25 * df.lareg4 - 0.1 * df.lareg1)
df["area_1st"] = (df.groupby("area").cumcount() == 0).astype(np.int8)
df["psu_1st"] = (df.groupby(["area", "psu"]).cumcount() == 0).astype(np.int8)
df["hhsize"] = 1
eta_a = rng.normal(0, sig_area, nareas)[a - 1]
eta_p = rng.normal(0, sig_psu, nareas * npsu)[(a - 1) * npsu + p - 1]
Y = df["XB"].to_numpy() + eta_a + eta_p + rng.normal(0, sig_eps, numobs)
pl = pd.DataFrame({"z": np.arange(1, 100),
                   "pline": [wbsae.stata_pctile(Y, z) for z in range(1, 100)],
                   "plinee": [wbsae.stata_pctile(np.exp(Y), z) for z in range(1, 100)]})
pl.to_csv(BENCH_OUT / "plines.csv", index=False, float_format="%.17g")

# sample 60 PSUs per region, then 15 households per selected PSU
psus = df[["region", "area", "psu"]].drop_duplicates()
pick = psus.groupby("region", group_keys=False).apply(lambda g: g.sample(60, random_state=rng.integers(2**31)))
df = df.merge(pick.assign(sample_psu=1)[["area", "psu", "sample_psu"]], on=["area", "psu"], how="left")
df["sample_psu"] = df["sample_psu"].fillna(0).astype(np.int8)
df["uni"] = rng.uniform(size=numobs)
rank = df.sort_values(["area", "psu", "uni"]).groupby(["area", "psu"]).cumcount()
df["selected"] = ((rank.reindex(df.index) < 15) & (df["sample_psu"] == 1)).astype(np.int8)
df = df.sort_values("hhid").reset_index(drop=True)
df.to_stata(BENCH_OUT / "popX_py.dta", write_index=False)
print(f"popX: {len(df)} households, {df.area.nunique()} areas, {int(df.selected.sum())} sampled households "
      f"in {int(df.loc[df.selected == 1, ['area', 'psu']].drop_duplicates().shape[0])} PSUs")
print(pl.loc[pl.z.isin([5, 25, 50, 75, 95])].to_string(index=False))
log.close()
