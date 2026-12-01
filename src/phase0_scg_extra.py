import sys,json,glob,re
from pathlib import Path
import numpy as np,pandas as pd
R=Path(sys.argv[1]);w=pd.read_csv(R/"results/scg_vasodilator_pairs.csv");a=pd.read_csv(R/"results/scg_annotations.csv");ok=w[w.d.notna()]
print("ids with >1 BASELINE block:",a[a.kind=="BL"].id.value_counts().loc[lambda s:s>1].to_dict(),"unique baseline ids",a[a.kind=="BL"].id.nunique())
print("EF per record:",a[a.kind=="BL"].groupby("id").ef.first().notna().sum(),"HF status:",pd.Series([json.load(open(f,encoding="utf8"))["heart failure"] for f in glob.glob(str(R/"data/raw/scg_rhc/processed_data/*.json"))]).value_counts().to_dict())
for s in("bl","vi"):print(s,"RHC pressure median in [-30,+60]s vs tabulated PCWM: |diff|>5 mmHg n=",int(((ok["rhcP_"+s]-ok[s]).abs()>5).sum()),"of",len(ok),"implausible(<0 or >80):",ok.id[(ok["rhcP_"+s]<0)|(ok["rhcP_"+s]>80)].tolist())
print("implausible PCWHR (<45):",ok.id[(ok.hr_bl<45)|(ok.hr_vi<45)].tolist(),"interval BL->VI min:",((ok.t_vi-ok.t_bl)/60).describe().round(1).to_dict())
print("timestamps <90 s from a record edge:",ok.id[(ok.t_bl<90)|(ok.dur-ok.t_vi<90)].tolist(),"  <120 s (±2 min sensitivity infeasible):",ok.id[(ok.t_bl<120)|(ok.dur-ok.t_vi<120)].tolist())
print("rho(interval,dPCWP)",round((ok.t_vi-ok.t_bl).corr(ok.d,method="spearman"),3),"rho(baseline PCWP,dPCWP)",round(ok.bl.corr(ok.d,method="spearman"),3))
g=lambda n:np.tanh(2.8016/np.sqrt(n-3));print({n:round(float(g(n)),3) for n in(18,24,25)},"=min |rho| for 80% power, two-sided .05 (Fisher z)")
h=[f.read_text(errors="replace") for f in (R/"data/raw/scg_rhc/raw_data/annotations").glob("*.txt")];print("notes mention AF:",sum(bool(re.search(r"\bp?AF\b|A-?fib",t)) for t in h),"PPM/CRT/ICD:",sum(bool(re.search("PPM|CRT|ICD",t)) for t in h),"of",len(h))
