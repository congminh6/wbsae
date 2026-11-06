from load import *  # run from validation\bench: python bench_analyze.py
import json
S,L=load("stata"); P,_=load("python"); R,_=load("r")
A=40; NL=19
def cube(d,k,n): x=d[k]; return x.reshape(n,A,NL) if x.ndim==2 else x.reshape(n,A)
res={}
# ---------- 1. population draws: R vs Python truth distributions
tp,tr=cube(P,"pov__",1000),cube(R,"pov__",1000)
mp,mr=tp.mean(0),tr.mean(0); sp,sr=tp.std(0,ddof=1),tr.std(0,ddof=1)
z=(mp-mr)/np.sqrt((sp**2+sr**2)/1000)
res["truth_mean_z"]=dict(mean=float(z.mean()),sd=float(z.std()),frac_abs_gt_196=float((abs(z)>1.96).mean()))
res["truth_sd_ratio"]=dict(median=float(np.median(sp/sr)),p5=float(np.percentile(sp/sr,5)),p95=float(np.percentile(sp/sr,95)))
tmP,tmR=cube(P,"true_Mean",1000),cube(R,"true_Mean",1000)
res["true_Mean"]=dict(py=float(tmP.mean()),r=float(tmR.mean()),py_sd=float(tmP.mean(1).std()),r_sd=float(tmR.mean(1).std()))
# theoretical check: E[pov] at area level = P(XB+u<ln z) -> skip; compare Stata pops to port distribution
ts=cube(S,"pov__",1000)[[0,1]]
zs=(ts-(mp+mr)/2)/((sp+sr)/2)
res["stata_truth_z"]=dict(popA_mean=float(zs[0].mean()),popA_sd=float(zs[0].std()),popB_mean=float(zs[1].mean()),popB_sd=float(zs[1].std()))
# ---------- 2. per software: design-based performance, per line
def perf(d,n):
    out={}
    for est,mse in [("avg_fgt0_","mse_avg_fgt0_"),("bm_fgt0_","mse_bm_fgt0_")]:
        e=cube(d,est,n)-cube(d,"pov__",n); m=cube(d,mse,n)
        bias=e.mean(0); rmse=np.sqrt((e**2).mean(0)); rep=np.sqrt(m).mean(0)
        cov=(abs(e)<=1.96*np.sqrt(m)).mean(0)
        out[est]=dict(e=e,bias=bias,rmse=rmse,rep=rep,cov=cov,
            aab=abs(bias).mean(0)*100,armse=rmse.mean(0)*100,arep=rep.mean(0)*100,
            cover=cov.mean(0), ratio=(np.sqrt((m).mean(0))/rmse).mean(0),
            relbias_mse=((m.mean(0)-rmse**2)/rmse**2).mean(0))
    eM=cube(d,"Mean",n)-cube(d,"true_Mean",n); out["Mean"]=dict(e=eM,bias=eM.mean(0),rmse=np.sqrt((eM**2).mean(0)),rep=np.sqrt(cube(d,"mse_Mean",n)).mean(0))
    return out
pp,pr=perf(P,1000),perf(R,1000)
# MC standard errors via bootstrap over populations for aab/armse/arep (R and Python)
rng=np.random.default_rng(1)
def boot(d,B=200):
    stats=[]
    for b in range(B):
        i=rng.integers(0,1000,1000)
        sub={k:(v.reshape(1000,A,-1)[i].reshape(1000*A,-1) if v.ndim==2 else v.reshape(1000,A)[i].reshape(-1)) for k,v in d.items() if k not in("sim","Unit")}
        q=perf(sub,1000); stats.append(np.stack([q[k][s] for k in ("avg_fgt0_","bm_fgt0_") for s in ("aab","armse","arep","cover")]))
    return np.std(stats,0)
seP,seR=boot(P),boot(R)
names=[f"{k}_{s}" for k in ("eb","bm") for s in ("aab","armse","arep","cover")]
rows=[]
for j,ln in enumerate(L):
    row={"line":ln,"pctl":5*(j+1)}
    for i,nm in enumerate(names):
        k="avg_fgt0_" if nm.startswith("eb") else "bm_fgt0_"; s=nm.split("_")[1]
        row[f"py_{nm}"]=pp[k][s][j]; row[f"r_{nm}"]=pr[k][s][j]; row[f"se_py_{nm}"]=seP[i][j]; row[f"se_r_{nm}"]=seR[i][j]
        row[f"z_{nm}"]=(pp[k][s][j]-pr[k][s][j])/np.hypot(seP[i][j],seR[i][j])
    rows.append(row)
T=pd.DataFrame(rows); T.to_csv("by_line_python_vs_r.csv",index=False)
# per-area bias equivalence R vs Python
for k in ("avg_fgt0_","bm_fgt0_"):
    sdp=pp[k]["e"].std(0,ddof=1); sdr=pr[k]["e"].std(0,ddof=1)
    zb=(pp[k]["bias"]-pr[k]["bias"])/np.sqrt((sdp**2+sdr**2)/1000)
    res[f"area_bias_z_{k}"]=dict(sd=float(zb.std()),frac_gt_196=float((abs(zb)>1.96).mean()),mean=float(zb.mean()))
    res[f"area_rmse_corr_{k}"]=float(np.corrcoef(pp[k]["rmse"].ravel(),pr[k]["rmse"].ravel())[0,1])
    res[f"area_bias_corr_{k}"]=float(np.corrcoef(pp[k]["bias"].ravel(),pr[k]["bias"].ravel())[0,1])
    res[f"area_rep_corr_{k}"]=float(np.corrcoef(pp[k]["rep"].ravel(),pr[k]["rep"].ravel())[0,1])
res["Mean"]={sw:dict(abs_bias=float(abs(q["Mean"]["bias"]).mean()),armse=float(q["Mean"]["rmse"].mean()),arep=float(q["Mean"]["rep"].mean())) for sw,q in (("py",pp),("r",pr))}
# ---------- 3. Stata vs ports: Stata's two populations as draws from the ports' error distribution
st=perf({k:v.reshape(1000,A,-1)[[0,1]].reshape(2*A,-1) if v.ndim==2 else v.reshape(1000,A)[[0,1]].reshape(-1) for k,v in S.items() if k not in("sim","Unit")},2)
for k in ("avg_fgt0_","bm_fgt0_"):
    eS=st[k]["e"]                                       # 2 x 40 x 19
    mu=(pp[k]["bias"]+pr[k]["bias"])/2; sd=(pp[k]["e"].std(0)+pr[k]["e"].std(0))/2
    zz=(eS-mu)/sd
    res[f"stata_err_z_{k}"]=dict(popA_mean=float(zz[0].mean()),popA_sd=float(zz[0].std()),popB_mean=float(zz[1].mean()),popB_sd=float(zz[1].std()),
                                 frac_abs_gt_196=float((abs(zz)>1.96).mean()))
    # single-population statistic: mean over areas of |error|, per line; Stata's percentile within ports' 1000 pops
    for sw,q in (("py",pp),("r",pr)):
        dist=abs(q[k]["e"]).mean(1)*100                  # 1000 x 19
        sv=abs(eS).mean(1)*100                           # 2 x 19
        res[f"stata_pctile_meanabs_{k}_{sw}"]=[[float((dist[:,j]<sv[a,j]).mean()) for j in range(NL)] for a in range(2)]
        dm=np.sqrt(cube({"x":(P if sw=="py" else R)["mse_"+k[:-1].replace("avg_","avg_")+"_" if False else ("mse_avg_fgt0_" if k=="avg_fgt0_" else "mse_bm_fgt0_")]},"x",1000)).mean(1)*100
        smse=np.sqrt(st[k]["e"]*0+cube({"x":S["mse_avg_fgt0_" if k=="avg_fgt0_" else "mse_bm_fgt0_"].reshape(1000,A,NL)[[0,1]].reshape(2*A,NL)},"x",2)).mean(1)*100
        res[f"stata_pctile_rep_{k}_{sw}"]=[[float((dm[:,j]<smse[a,j]).mean()) for j in range(NL)] for a in range(2)]
        res[f"rep_dist_{k}_{sw}"]=dict(median=np.median(dm,0).tolist(),p5=np.percentile(dm,5,0).tolist(),p95=np.percentile(dm,95,0).tolist())
        res[f"meanabs_dist_{k}_{sw}"]=dict(median=np.median(dist,0).tolist(),p5=np.percentile(dist,5,0).tolist(),p95=np.percentile(dist,95,0).tolist())
    res[f"stata_meanabs_{k}"]=(abs(eS).mean(1)*100).tolist()
    res[f"stata_rep_{k}"]=(np.sqrt(cube({"x":S["mse_avg_fgt0_" if k=="avg_fgt0_" else "mse_bm_fgt0_"].reshape(1000,A,NL)[[0,1]].reshape(2*A,NL)},"x",2)).mean(1)*100).tolist()
# ---------- 4. benchmarking constraint: national weighted mean? check bm matches across areas (sum constraint)
json.dump(res,open("summary.json","w"),indent=1,default=float)
pd.set_option("display.width",250)
print(T[["pctl","line","py_eb_aab","r_eb_aab","z_eb_aab","py_eb_armse","r_eb_armse","z_eb_armse","py_eb_arep","r_eb_arep","z_eb_arep","py_eb_cover","r_eb_cover","z_eb_cover"]].round(3).to_string())
print(T[["pctl","py_bm_aab","r_bm_aab","z_bm_aab","py_bm_armse","r_bm_armse","z_bm_armse","py_bm_arep","r_bm_arep","z_bm_arep","py_bm_cover","r_bm_cover","z_bm_cover"]].round(3).to_string())
for k,v in res.items():
    if not k.startswith(("rep_dist","meanabs_dist","stata_pctile","stata_meanabs","stata_rep")): print(k,v)
