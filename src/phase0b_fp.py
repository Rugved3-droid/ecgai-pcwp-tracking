"""False-positive rate of candidate dense analyses when the output responds to TIME or DRUG STATE only (no pressure effect). Real PAD series, no ECG."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
R=Path(sys.argv[1]);d=pd.read_csv(R/"results/phase0b_pa_windows.csv");w=pd.read_csv(R/"results/scg_vasodilator_pairs.csv").set_index("id");w=w[w.d.notna()&(w.drug!="Nitric Oxide")&(w.index!="TRM199-RHC1")];Z={}
for i,r in w.iterrows():
    g=d[(d.id==i)&d.pa&(d.t>r.t_bl-120)&(d.t<r.t_vi+300)].sort_values("t")
    if len(g)>=12:Z[i]=(g.t.values/60-r.t_bl/60,g["pad"].values-g["pad"].mean(),(r.t_vi-r.t_bl)/60)
rng=np.random.default_rng(3)
def gen(kind,t,T):
    s=np.clip(t/T,0,1)
    return {"none":0*t,"linear":s,"saturating":1-np.exp(-4*s),"step@30%":(s>.3)*1.,"ramp 30-70%":np.clip((s-.3)/.4,0,1)}[kind]
def X(mode,t,y,T):
    c=[np.ones(len(t)),y/y.std()];s=(t-t.mean())/t.std()
    if mode!="none":c.append(s)
    if mode in("quad","cubic"):c.append(s**2)
    if mode=="cubic":c.append(s**3)
    if mode=="detrend+diff":pass
    return np.c_[tuple(c)]
def fp(kind,mode,n=200,beta=0):
    h=0
    for _ in range(n):
        sl=[]
        for t,y,T in Z.values():
            e=np.empty(len(t));e[0]=rng.normal()
            z=rng.normal(size=len(t))*np.sqrt(1-.49)
            for a in range(1,len(t)):e[a]=.7*e[a-1]+z[a]
            o=1.5*gen(kind,t,T)+e+beta*y/y.std();sl.append(np.linalg.lstsq(X(mode,t,y,T),o,rcond=None)[0][1])
        h+=stats.ttest_1samp(sl,0).pvalue<.05
    return h/n
print("patients",len(Z),"; common effect 1.5 noise SD over the procedure, no pressure effect: false-positive rate")
print(pd.DataFrame({m:{k:fp(k,m) for k in("none","linear","saturating","step@30%","ramp 30-70%")} for m in("none","linear","quad","cubic")}).round(2).to_string())
print("power at beta=0.3, no drift:",{m:fp("none",m,beta=.3) for m in("linear","quad","cubic")})
