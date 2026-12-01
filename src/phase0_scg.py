"""SCG-RHC audit. Outcome metadata only: NO model output is computed on any SCG-RHC signal here."""
import sys,json,re,glob
from pathlib import Path
import numpy as np,pandas as pd,wfdb
R=Path(sys.argv[1]);S=R/"data/raw/scg_rhc";v=pd.read_csv(S/"meta_information/RHC_values.csv",encoding="utf-8-sig");v=v[v["Study ID"].notna()&v["RHC Phase"].notna()].copy();v.columns=[c.strip() for c in v.columns]
v["id"]=v["Study ID"].str.strip().str.replace(".","-",regex=False);n=lambda c:pd.to_numeric(v[c],errors="coerce")
for c in("PCWM","PCWHR","PAM","RAM","TDCOL/min"):v[c]=n(c)
coarse={l.strip().replace(".","-") for l in open(S/"meta_information/list_coarsely_aligned.txt") if l.strip()}
def ts(s):
    q=re.search(r"(\d+):(\d+):(\d+)\s*([AP]M)?",s); 
    if not q:return None
    h,m,x=map(int,q.group(1,2,3));h=h%12+(12 if q.group(4)=="PM" else 0) if h<=12 else h;return h*3600+m*60+x
rows=[]
for f in sorted((S/"raw_data/annotations").glob("*.txt")):
    t=f.read_text(encoding="utf-8",errors="replace");i=f.stem.replace(".","-");hd=wfdb.rdheader(str(S/"processed_data"/i));j=json.load(open(S/"processed_data"/(i+".json"),encoding="utf-8"));st=ts(j["MacStTime"][12:]+" ");st=sum(int(z)*k for z,k in zip(j["MacStTime"][12:].split(":"),(3600,60,1)));dur=hd.sig_len/hd.fs
    ef=re.search(r"EF\s*([\d\-<> ]+)%",t);pl=(re.search(r"Placement:[ ]*(.*)",t) or [None,"NOT STATED"])[1].strip()
    for b in re.split(r"(?=PHASE:)",t)[1:]:
        nm=b.split("\n")[0][6:].strip();pc=re.search(r"PCW:(.*)",b);sec=[ts(z) for z in pc.group(1).split(";")] if pc else [];sec=[z for z in sec if z is not None]
        rows.append(dict(id=i,phase=nm,kind="BL" if nm.upper().startswith("BASELINE") else "POST",n_ts=len(sec),pcw_s=(sec[0]-st if sec else np.nan),dur=dur,ef=ef.group(1).strip() if ef else None,place=pl,coarse=i in coarse))
a=pd.DataFrame(rows);a.to_csv(R/"results/scg_annotations.csv",index=False)
a["inrec"]=(a.pcw_s>=60)&(a.pcw_s<=a.dur-60)
vaso=v["RHC Phase"].str.contains("Nipride|Nitro$|Nitric",regex=True);bl=v[v["RHC Phase"]=="Baseline"].set_index("id")
print("baseline PCWP n",bl.PCWM.notna().sum(),bl.PCWM.describe().round(1).to_dict(),">15:",(bl.PCWM>15).sum(),">18:",(bl.PCWM>18).sum());fp=bl.assign(p=bl.index.str[:6]).sort_index().groupby("p").head(1);print("first procedure/patient n",len(fp),"valid",fp.PCWM.notna().sum(),">15:",(fp.PCWM>15).sum(),">18:",(fp.PCWM>18).sum());print("EF in annotation:",a[a.kind=="BL"].ef.notna().sum(),"/",len(a[a.kind=="BL"]))
W=[]
for _,r in v[vaso].iterrows():
    b=bl.loc[r.id];q=a[(a.id==r.id)&(a.kind=="POST")&a.phase.str.contains("nitr|nipr",case=False)];z=a[(a.id==r.id)&(a.kind=="BL")];h=wfdb.rdheader(str(S/"processed_data"/r.id));g=lambda nme,t:None
    d={"id":r.id,"drug":r["RHC Phase"][4:],"bl":b.PCWM,"vi":r.PCWM,"d":r.PCWM-b.PCWM,"hr_bl":b.PCWHR,"hr_vi":r.PCWHR,"pa_d":r.PAM-b.PAM,"coarse":r.id in coarse,"t_bl":z.pcw_s.iloc[0],"t_vi":q.pcw_s.iloc[0] if len(q) else np.nan,"dur":h.sig_len/500,"ph":q.phase.iloc[0] if len(q) else None}
    for tn in("bl","vi"):
        t=d["t_"+tn];d["in_"+tn]=bool(t>=0 and t+60<=d["dur"])
        if d["in_"+tn]:
            s0=int(max(0,t-30)*500);sig,fd=wfdb.rdsamp(str(S/"processed_data"/r.id),sampfrom=s0,sampto=int(s0+90*500));k=fd["sig_name"];ok=lambda nme:nme in k and np.nanstd(sig[:,k.index(nme)])>.005 and np.mean(np.diff(sig[:,k.index(nme)])==0)<.9
            for nme,sh in(("patch_ECG","patch"),("ECG_lead_I","I"),("ECG_lead_II","II"),("ECG_lead_V1","V1")):d[sh+"_"+tn]=ok(nme)
            if "RHC_pressure" in k:
                pr=sig[:,k.index("RHC_pressure")];d["rhcP_"+tn]=round(float(np.nanmedian(pr)),1)
    W.append(d)
w=pd.DataFrame(W);w.to_csv(R/"results/scg_vasodilator_pairs.csv",index=False);pd.set_option("display.width",250,"display.max_columns",40);print(w.round(1).to_string())
ok=w[w.d.notna()];print("pairs with both PCWP",len(ok),"patients",ok.id.str[:6].nunique());sysv=ok[~ok.drug.str.contains("Oxide")];print("systemic vasodilator only",len(sysv));print("dPCWP",ok.d.describe().round(2).to_dict(),"n fall",(ok.d<0).sum(),"|d|<=3:",(ok.d.abs()<=3).sum());print("dHR",(ok.hr_vi-ok.hr_bl).describe().round(1).to_dict(),"spearman dHR,dPCWP",round(ok.d.corr(ok.hr_vi-ok.hr_bl,method="spearman"),3))
u=ok[ok.in_bl&ok.in_vi];print("both timestamps inside recording",len(u))
for L in("patch","I","II","V1"):print(L,"usable at both states:",int((u.get(L+"_bl")==True).where(u.get(L+"_vi")==True,False).sum()),"excl coarse:",int(((u[L+"_bl"]==True)&(u[L+"_vi"]==True)&~u.coarse).sum()))
# patch lead: which surface lead does it resemble?  (signal geometry only)
res=[]
for i in sorted(a.id.unique()):
    h=wfdb.rdheader(str(S/"processed_data"/i));
    if h.sig_len<40*500:continue
    s0=min(120*500,h.sig_len-35*500);x,fd=wfdb.rdsamp(str(S/"processed_data"/i),sampfrom=s0,sampto=s0+30*500);k=fd["sig_name"]
    from scipy.signal import butter,sosfiltfilt
    F=lambda z:sosfiltfilt(butter(3,[1,40],"band",fs=500,output="sos"),np.nan_to_num(z));p=F(x[:,k.index("patch_ECG")]);o={"id":i,"coarse":i in coarse}
    for L in("ECG_lead_I","ECG_lead_II","ECG_lead_V1"):
        if L in k and np.nanstd(x[:,k.index(L)])>.005:
            q=F(x[:,k.index(L)]);m=150;c=[np.corrcoef(p[m:-m],np.roll(q,s)[m:-m])[0,1] for s in range(-125,126)];o[L[9:]]=c[int(np.argmax(np.abs(c)))]
    res.append(o)
z=pd.DataFrame(res).set_index("id");z.to_csv(R/"results/scg_patch_lead.csv");print("patch vs surface, signed r at best lag (±250 ms)");print(z[~z.coarse].drop(columns="coarse").astype(float).describe().round(2).to_string());print("frac positive",(z[~z.coarse].drop(columns="coarse").astype(float)>0).sum().to_dict(),"median |r|",z.drop(columns="coarse").astype(float).abs().median().round(2).to_dict())
