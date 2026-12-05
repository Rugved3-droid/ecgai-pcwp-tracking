"""6a: pressure only. Reads RHC_pressure and tabulated pressures; no ECG, no model."""
import sys,importlib.util
from pathlib import Path
import numpy as np,pandas as pd,wfdb
R=Path(sys.argv[1]).resolve();s=importlib.util.spec_from_file_location("pa",R/"src/pa.py");P=importlib.util.module_from_spec(s);s.loader.exec_module(P)
S=R/"data/raw/scg_rhc";w=pd.read_csv(R/"results/scg_vasodilator_pairs.csv");v=pd.read_csv(S/"meta_information/RHC_values.csv",encoding="utf-8-sig");v=v[v["Study ID"].notna()&v["RHC Phase"].notna()];v["id"]=v["Study ID"].str.strip().str.replace(".","-",regex=False)
for c in("PAS","PAD","PAM","PCWM"):v[c]=pd.to_numeric(v[c],errors="coerce")
def ag(x,y,n):
    u=x.notna()&y.notna();d=(x-y)[u];r=x[u].corr(y[u]);sp=x[u].corr(y[u],method="spearman");print(f"{n}: n={u.sum()} bias {d.mean():+.2f} SD {d.std():.2f} LoA [{d.mean()-1.96*d.std():.1f},{d.mean()+1.96*d.std():.1f}] r {r:.3f} rho {sp:.3f}  PAD<PCWP in {(d<0).sum()}  |d|<=5: {(d.abs()<=5).sum()}")
b=v[v["RHC Phase"]=="Baseline"];f=b.sort_values("id").groupby(b.id.str[:6]).head(1);ag(f.PAD,f.PCWM,"tabulated PAD-PCWP, baseline, first procedure per patient");ag(f.PAM,f.PCWM,"tabulated PAM-PCWP, baseline")
B=b.set_index("id");vv=v[v["RHC Phase"].str.contains("Nipride|Nitro$|Nitric",regex=True)].set_index("id");j=vv.join(B[["PAS","PAD","PAM","PCWM"]],rsuffix="_b");j=j[j.PCWM.notna()]
for n,q in(("all 25",j),("systemic (excl NO, TRM199)",j[~j["RHC Phase"].str.contains("Oxide")&(j.index!="TRM199-RHC1")])):
    ag(q.PAD_b,q.PCWM_b,f"{n}: tab PAD-PCWP at baseline");ag(q.PAD,q.PCWM,f"{n}: tab PAD-PCWP on drug");ag(q.PAD-q.PAD_b,q.PCWM-q.PCWM_b,f"{n}: dPAD vs dPCWP");ag(q.PAM-q.PAM_b,q.PCWM-q.PCWM_b,f"{n}: dPAM vs dPCWP")
    z=(q.PAD-q.PAD_b);y=(q.PCWM-q.PCWM_b);sl=np.polyfit(z,y,1);print("   dPCWP = %.2f*dPAD %+.2f"%tuple(sl),"gradient (PAD-PCWP) change mean %.2f SD %.2f"%((z-y).mean(),(z-y).std()))
out=[];D=[]
for _,r in w.iterrows():
    h=wfdb.rdheader(str(S/"processed_data"/r.id));
    if "RHC_pressure" not in h.sig_name: out.append(dict(id=r.id,note="no channel"));continue
    p=wfdb.rdrecord(str(S/"processed_data"/r.id),channel_names=["RHC_pressure"]).p_signal[:,0];d=P.windows(p);d["id"]=r.id;D.append(d)
    o=dict(id=r.id,drug=r.drug,dur_min=len(p)/3e4,valid_pct=d.valid.mean()*100,pa_min=d.pa.sum()/6)
    if np.isfinite(r.t_vi):
        o["bl_vi_min"]=(r.t_vi-r.t_bl)/60;m=d[(d.t>r.t_bl)&(d.t<r.t_vi)];o["valid_between_pct"]=m.valid.mean()*100;o["pa_between_min"]=m.pa.sum()/6
        x=d[d.valid].t.values;x=x[(x>r.t_bl)&(x<r.t_vi)];gaps=np.diff(np.r_[r.t_bl,x,r.t_vi]);o["max_invalid_gap_min"]=gaps.max()/60;o["n_gaps_gt60s"]=int((gaps>60).sum())
        x=d[d.pa].t.values;x=x[(x>r.t_bl)&(x<r.t_vi)];gaps=np.diff(np.r_[r.t_bl,x,r.t_vi]);o["max_pa_gap_min"]=gaps.max()/60;o["n_pa_2min_bins"]=len(np.unique(((x-r.t_bl)//120)));o["bins_total"]=int(np.ceil((r.t_vi-r.t_bl)/120))
        g=d[d.pa&(d.t>r.t_bl-120)&(d.t<r.t_vi+300)];o["pad_sd"]=g["pad"].std();o["pad_range"]=g["pad"].quantile(.95)-g["pad"].quantile(.05) if len(g)>5 else np.nan
        for tn in("bl","vi"):
            q=d[d.pa&((d.t-r["t_"+tn]).abs()<=300)];o["pad_"+tn]=q.loc[(q.t-r["t_"+tn]).abs().sort_values().index[:6]]["pad"].median() if len(q)>=2 else np.nan;o["pcw_"+tn]=r[tn]
    out.append(o)
o=pd.DataFrame(out);o.to_csv(R/"results/phase0b_pa_coverage.csv",index=False);pd.concat(D).to_csv(R/"results/phase0b_pa_windows.csv",index=False);pd.set_option("display.width",260,"display.max_columns",40);print(o.round(1).to_string())
k=o[o.id!="TRM199-RHC1"]
ag(k.pad_bl,k.pcw_bl,"TRACE PAD(nearest PA within 5 min) vs PCWP, baseline");ag(k.pad_vi,k.pcw_vi,"TRACE PAD vs PCWP, drug");ag(k.pad_vi-k.pad_bl,k.pcw_vi-k.pcw_bl,"TRACE dPAD vs dPCWP")
t=v.set_index("id").PAD;tb=b.set_index("id").PAD.reindex(k.id).values;ag(k.pad_bl.reset_index(drop=True),pd.Series(tb),"TRACE PAD vs tabulated PAD, baseline")
print("patients with PA-like >=5 min between BL and VI:",(k.pa_between_min>=5).sum()," >=10:",(k.pa_between_min>=10).sum()," PA in >=50% of 2-min bins:",(k.n_pa_2min_bins/k.bins_total>=.5).sum(),"valid>=95% between:",(k.valid_between_pct>=95).sum())
