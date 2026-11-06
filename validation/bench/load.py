import pandas as pd, numpy as np
from pathlib import Path
B=str(Path(__file__).resolve().parents[2] / "run_results")
def load(sw):
    d = pd.read_stata(f"{B}/stata/bench/results_code_check.dta") if sw=="stata" else pd.read_csv(f"{B}/{sw}/bench/results_code_check_all.csv")
    cols = {k:[c for c in d.columns if c.startswith(k)] for k in ["avg_fgt0_","bm_fgt0_","mse_avg_fgt0_","mse_bm_fgt0_","pov__"]}
    for k,v in cols.items(): assert len(v)==19,(sw,k,len(v))
    out = {"sim":d.sim.to_numpy(),"Unit":d.Unit.to_numpy()}
    for k,v in cols.items(): out[k]=d[v].to_numpy(float)
    for k in ["Mean","bm_Mean","mse_Mean","mse_bm_Mean","true_Mean"]: out[k]=d[k].to_numpy(float)
    lines=[float(c[len("pov__"):].replace("_",".")) for c in cols["pov__"]]
    o=np.lexsort((out["Unit"],out["sim"]))
    return {k:(v[o]) for k,v in out.items()}, lines
