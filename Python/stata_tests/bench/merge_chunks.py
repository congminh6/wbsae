"""Combine chunk files results_code_check[_v2]_A-B.csv into results_code_check[_v2]_all.csv.

Usage: python merge_chunks.py [--nsim 1000]
Reports any populations still missing; then run
    python 3_export_bench_table.py <results>/bench/results_code_check_v2_all.csv <results>/bench
    python 4_figure_bench_mse.py   <results>/bench/results_code_check_v2_all.csv <results>/bench"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _common import BENCH_OUT  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--nsim", type=int, default=1000)
o = ap.parse_args()
for prefix in ("results_code_check", "results_code_check_v2"):
    files = sorted(f for f in BENCH_OUT.glob(f"{prefix}_*.csv") if re.fullmatch(prefix + r"_\d+-\d+\.csv", f.name))
    if not files:
        continue
    d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    d = d.drop_duplicates(["sim", "Unit"]).sort_values(["sim", "Unit"])
    out = BENCH_OUT / f"{prefix}_all.csv"
    d.to_csv(out, index=False, float_format="%.10g")
    missing = sorted(set(range(1, o.nsim + 1)) - set(d["sim"]))
    print(f"merged {len(files)} chunk files -> {out}  ({d['sim'].nunique()} populations)")
    if missing:
        print(f"missing {len(missing)} populations, e.g. {missing[:10]} -- rerun run_parallel.py to finish them")
