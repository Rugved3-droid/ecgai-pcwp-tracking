"""6a/6b follow-up: pressure only. (1) trace vs tabulated by state, (2) alternative surrogates, (3) time collinearity, (4) power. No ECG, no model."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
R=Path(sys.argv[1]);d=pd.read_csv(R/"results/phase0b_pa_windows.csv");w=pd.read_csv(R/"results/scg_vasodilator_pairs.csv").set_index("id");w=w[w.d.notna()]
S=R/"data/raw/scg_rhc";v=pd.read_csv(S/"meta_information/RHC_values.csv",encoding="utf-8-sig");v=v[v["Study ID"].notna()&v["RHC Phase"].notna()];v["id"]=v["Study ID"].str.strip().str.replace(".","-",regex=False)
for c in("PAD","PAM","PCWM"):v[c]=pd.to_numeric(v[c],errors="coerce")
b=v[v["RHC Phase"]=="Baseline"].set_index("id");x=v[v["RHC Phase"].str.contains("Nipride|Nitro$|Nitric")].set_index("id")
T=[]
for i,r in w.iterrows():
    g=d[(d.id==i)&d.pa]
    for s,t,tab in(("bl",r.t_bl,b.loc[i]),("vi",r.t_vi,x.loc[i])):
        q=g[(g.t-t).abs()<=300];q=q.loc[(q.t-t).abs().sort_values().index[:6]];T.append(dict(id=i,s=s,tr_pad=q["pad"].median() if len(q)>1 else np.nan,tr_pam=q["pam"].median() if len(q)>1 else np.nan,dist=(q.t-t).abs().median() if len(q) else np.nan,pad=tab.PAD,pam=tab.PAM,pcw=tab.PCWM))
T=pd.DataFrame(T);T=T[T.id!="TRM199-RHC1"]
def ag(a,c,n):
    u=a.notna()&c.notna();e=(a-c)[u];print(f"{n}: n={u.sum()} bias {e.mean():+.2f} SD {e.std():.2f} LoA [{e.mean()-1.96*e.std():.1f},{e.mean()+1.96*e.std():.1f}] r {a[u].corr(c[u]):.2f} rho {a[u].corr(c[u],method='spearman'):.2f}")
for s in("bl","vi"):
    q=T[T.s==s];ag(q["tr_pad"],q["pad"],f"trace PAD vs tabulated PAD ({s})");ag(q["tr_pam"],q["pam"],f"trace PAM vs tabulated PAM ({s})");ag(q.tr_pam,q.pcw,f"trace PAM vs PCWP ({s})");print("  median |PA window - wedge time| s:",q.dist.median())
P=T.pivot(index="id",columns="s");D=lambda c:P[c]["vi"]-P[c]["bl"]
ag(D("tr_pad"),D("pad"),"d trace PAD vs d tabulated PAD");ag(D("tr_pam"),D("pam"),"d trace PAM vs d tab PAM");ag(D("tr_pam"),D("pcw"),"d trace PAM vs dPCWP");ag(D("tr_pad"),D("pcw"),"d trace PAD vs dPCWP")
def bci(a,c,n=4000):
    rng=np.random.default_rng(1);u=(a.notna()&c.notna()).values;a,c=a.values[u],c.values[u];z=[]
    for _ in range(n):
        i=rng.integers(0,len(a),len(a));z.append(stats.spearmanr(a[i],c[i])[0])
    return np.round(np.nanpercentile(z,[2.5,97.5]),2)
for c in("pad","pam","tr_pad","tr_pam"):print("rho d",c,"vs dPCWP bootstrap 95% CI",bci(D(c),D("pcw")))
# time collinearity and dense inventory: windows from BL-120 s to VI+300 s
print("\nDENSE inventory (PA-like 10-s windows, BL-2 min .. VI+5 min)");I=[];Z={}
for i,r in w.iterrows():
    g=d[(d.id==i)&d.pa&(d.t>r.t_bl-120)&(d.t<r.t_vi+300)].sort_values("t")
    if len(g)<12:continue
    t=(g.t-g.t.mean()).values/60;y=g["pad"].values;y=y-y.mean();rt=np.corrcoef(t,y)[0,1];res=y-np.polyval(np.polyfit(t,y,1),t);m=np.diff(g.t.values)==10;ac=np.corrcoef(res[:-1][m],res[1:][m])[0,1]
    I.append(dict(id=i,n=len(g),span_min=t[-1]-t[0],r_time=rt,r2_time=rt**2,resid_sd=res.std(),ac1=ac,sys=r.drug!="Nitric Oxide"));Z[i]=(t,y,res)
I=pd.DataFrame(I);I.to_csv(R/"results/phase0b_dense_inventory.csv",index=False);print(I.round(2).to_string());J=I[(I.id!="TRM199-RHC1")&I.sys];print("eligible systemic excl TRM199:",len(J),"median n windows",J.n.median(),"total",J.n.sum(),"median |r(PAD,time)| %.2f"%J.r_time.abs().median(),"negative trend in",(J.r_time<0).sum(),"median resid SD after linear time %.2f mmHg"%J.resid_sd.median(),"median lag-1 AC %.2f"%J.ac1.median())
neff=(J.n*(1-J.ac1.clip(0,.98))/(1+J.ac1.clip(0,.98)));print("AR(1) effective n per patient of detrended PAD: median %.1f total %.0f"%(neff.median(),neff.sum()))
# two-state H2: precision lost to covariates
k=w[w.index!="TRM199-RHC1"];C=np.c_[np.ones(len(k)),k.bl,(k.t_vi-k.t_bl)/60,k.hr_vi-k.hr_bl];e=k.d-C@np.linalg.lstsq(C,k.d.values,rcond=None)[0];print("\nTwo-state H2 (n=%d): var(dPCWP) unexplained by baseline PCWP, elapsed time, dHR(Mac-Lab): %.2f"%(len(k),(e**2).sum()/((k.d-k.d.mean())**2).sum()))
lev=np.diag(C@np.linalg.inv(C.T@C)@C.T);print("largest residual dPCWP leverage case:",k.index[np.argmax(abs(e))],"resid %.1f"%e.iloc[np.argmax(abs(e))])
for n in(24,22,18,17):print(f"n={n}: MDE partial r, 3 covariates, 80% power two-sided 0.05 = {np.tanh(2.8016/np.sqrt(n-3-3)):.2f}; alpha 0.025 = {np.tanh((2.2414+.8416)/np.sqrt(n-6)):.2f}")
# dense power by simulation on the REAL PAD series: outcome = b*std(PAD) + patient-specific linear drift + AR(1) noise; test = t-test on per-patient time-adjusted slopes
rng=np.random.default_rng(20261201);ids=[i for i in J.id if i in Z]
def sim(beta,rho,het,mode,nsim=600):
    h=0
    for _ in range(nsim):
        sl=[]
        for i in ids:
            t,y,res=Z[i];n=len(t);e=np.empty(n);e[0]=rng.normal();z=rng.normal(size=n)*np.sqrt(1-rho**2)
            for a in range(1,n):e[a]=rho*e[a-1]+z[a]
            ys=y/y.std();o=(beta+het*rng.normal())*ys+rng.normal(0,.5)*t/(t.std()+1e-9)+e
            X=np.c_[np.ones(n),ys,t] if mode=="time" else np.c_[np.ones(n),ys];sl.append(np.linalg.lstsq(X,o,rcond=None)[0][1])
        h+=stats.ttest_1samp(sl,0).pvalue<.05
    return h/nsim
print("\nDENSE power, %d patients; beta = outcome SD per within-patient SD of PAD; drift SD 0.5; patient slope heterogeneity 0.3"%len(ids))
for rho in(.5,.9,.97):
    print("noise AR(1)=%.2f"%rho,{b_:round(sim(b_,rho,.3,"time",300),2) for b_ in(0,.2,.3,.4,.5,.7)},"| without time adjustment, beta=0 (false-positive rate): %.2f"%sim(0,rho,.3,"none",300))
# what if the drift is COMMON across patients (time-locked)? false positive when time is unadjusted vs adjusted
def simc(adj):
    h=0
    for _ in range(300):
        sl=[]
        for i in ids:
            t,y,_=Z[i];n=len(t);ys=y/y.std();o=.5*t/t.std()+rng.normal(size=n);X=np.c_[np.ones(n),ys,t] if adj else np.c_[np.ones(n),ys];sl.append(np.linalg.lstsq(X,o,rcond=None)[0][1])
        h+=stats.ttest_1samp(sl,0).pvalue<.05
    return h/300
print("common linear drift, beta=0: false positive without time adj %.2f, with %.2f"%(simc(0),simc(1)))
