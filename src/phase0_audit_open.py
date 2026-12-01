import sys,glob,collections,ast,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd,h5py
R=Path(sys.argv[1]);S=glob.glob(str(R/"data/raw/sjlife/x/*/"))[0]
d=pd.read_csv(S+"/shared_paired_data_243.csv");print(d.shape);print(list(d.columns));print(d.head(3).T);print(d.describe(include="all").T.to_string())
for s in("AppleECGs_full_243","ClinicalECGs_full_243"):
    f=sorted(glob.glob(S+f"/{s}/*"));c=collections.Counter();st=[]
    for x in f:
        a=np.load(x,allow_pickle=False);c[(a.shape,str(a.dtype))]+=1;st.append([a.min(),a.max(),a.std(),np.isnan(a).mean(),(a==0).mean(),np.median(np.abs(np.diff(a,axis=int(np.argmax(a.shape)))))])
    print(s,len(f),f[:2],c);print(pd.DataFrame(st,columns=["min","max","sd","nan","zero","mdiff"]).describe().to_string())
print(collections.Counter(Path(x).suffix for x in glob.glob(S+"/*/*")))
X=R/"data/raw/ptbxl/x";X=Path(glob.glob(str(X/"**/ptbxl_database.csv"),recursive=True)[0]).parent;print(X)
p=pd.read_csv(X/"ptbxl_database.csv");p.scp=p.scp_codes.map(ast.literal_eval);c=pd.Series(collections.Counter(k for s in p.scp for k in s));print("PTBXL",len(p),p.patient_id.nunique());sc=pd.read_csv(X/"scp_statements.csv",index_col=0)
for k in["LVH","LAO/LAE","AFIB","CLBBB","LVOLT","NORM","ILBBB","RAO/RAE"]:print(k,c.get(k),sc.description.get(k), "likelihood100:",sum(s.get(k)==100 for s in p.scp),"lk0:",sum(s.get(k)==0 for s in p.scp))
n=p.groupby("patient_id").size();print("patients>=2 ECG",(n>=2).sum(),"ECGs",n[n>=2].sum());print("age>=89 (300 code)",(p.age>=89).sum(),"age nan",p.age.isna().sum(),p.strat_fold.value_counts().to_dict())
g=p[p.patient_id.isin(n[n>=2].index)].sort_values(["patient_id","recording_date"]);dt=pd.to_datetime(g.recording_date).groupby(g.patient_id).diff().dt.days.dropna();print("gap days",dt.describe().to_dict(),"same day",(dt==0).sum(),"<=7d",(dt<=7).sum())
import os
miss=sz=0
for l in open(X/"SHA256SUMS.txt"):
    h,f=l.split(None,1);f=f.strip().lstrip("*")
    if f.startswith("records100"):continue
    if not(X/f).exists():miss+=1;continue
    sz+=hashlib.sha256((X/f).read_bytes()).hexdigest()!=h
print("ptbxl sha missing",miss,"mismatch",sz)
e=pd.read_csv(R/"data/raw/code15/exams.csv");print("CODE15",e.shape,list(e.columns),e.patient_id.nunique(),e.trace_file.value_counts().to_dict())
with h5py.File(R/"data/raw/code15/part17/exams_part17.hdf5","r") as f:
    print({k:(f[k].shape,str(f[k].dtype)) for k in f});t=f["tracings"][:200];z=(t==0).all(2);print("std",t.std(),"range",t.min(),t.max(),"lead zero-pad samples start/end med",np.median(z.argmin(1)),np.median(z[:,::-1].argmin(1)),collections.Counter((~z).sum(1).tolist()).most_common(4))
    r=t[:,:,2]-(t[:,:,1]-t[:,:,0]);print("III=II-I resid/sd",r.std()/t[:,:,2].std())
