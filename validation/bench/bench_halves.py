from load import *  # run from validation\bench: python bench_halves.py
P,L=load("python"); R,_=load("r"); A,NL=40,19
def e(d,k): return (d[k]-d["pov__"]).reshape(1000,A,NL) if k!="mse" else d["mse_avg_fgt0_"].reshape(1000,A,NL)
out=[]
for k,lab in [("avg_fgt0_","EB bias per area"),("bm_fgt0_","Benchmarked bias per area"),("mse","Estimated MSE per area")]:
    p,r=e(P,k),e(R,k)
    f=(lambda x:x.mean(0)) if k!="mse" else (lambda x:np.sqrt(x).mean(0))
    c=lambda a,b: np.corrcoef(f(a).ravel(),f(b).ravel())[0,1]
    out.append(dict(quantity=lab, py_half1_vs_half2=c(p[:500],p[500:]), r_half1_vs_half2=c(r[:500],r[500:]),
                    py_vs_r=c(p,r), py_half1_vs_r_half2=c(p[:500],r[500:])))
    if k!="mse":
        sdmc=np.std(f(p)-f(r))/np.sqrt(2)
        print(lab, "implied frozen MC noise sd per area estimate (pp):", round(sdmc*100,3),
              "| expected E|N(0,sd)| =", round(0.798*sdmc*100,3), "| pop-sampling SE of bias (pp):", round(np.median(p.std(0)/np.sqrt(1000))*100,3))
print(pd.DataFrame(out).round(3).to_string())
