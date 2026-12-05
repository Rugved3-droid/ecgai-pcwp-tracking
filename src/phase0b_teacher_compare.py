"""Fixed PTB-XL sample (n=1000, seed 20261201): released-head vs ReLU-restored head. No labels read."""
import sys,importlib.util,glob,json
from pathlib import Path
import numpy as np,pandas as pd,wfdb
R=Path(sys.argv[1]);s=importlib.util.spec_from_file_location("t",R/"src/teacher.py");T=importlib.util.module_from_spec(s);s.loader.exec_module(T)
X=Path(glob.glob(str(R/"data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent;p=pd.read_csv(X/"ptbxl_database.csv",usecols=["ecg_id","filename_hr"]).sample(1000,random_state=20261201)
A=np.array([T.normalize(wfdb.rdsamp(str(X/f))[0]) for f in p.filename_hr]);W=R/"data/raw/rhcnet/repo/SavedModels";o={}
for k,h in(("restored",True),("released",False)):
    m=T.build(str(W/"ecg_supervised_416.h5"),str(W/"trained_model/best_val_weights.pkl"),head_relu=h);o[k]=m.predict(A,verbose=0)
d=pd.DataFrame({"ecg_id":p.ecg_id.values,**{f"{k}_{c}":o[k][:,j] for k in o for j,c in enumerate(T.OUT)}});d.to_csv(R/"results/phase0b_heads_ptbxl.csv",index=False);r=[]
for j,c in enumerate(T.OUT):
    a,b=o["restored"][:,j],o["released"][:,j];P=lambda v:1/(1+np.exp(-v));th={1:.46,0:.52}.get(j)
    r.append(dict(output=c,median_p_restored=np.median(P(a)),median_p_released=np.median(P(b)),pearson_logit=np.corrcoef(a,b)[0,1],spearman=pd.Series(a).corr(pd.Series(b),method="spearman"),share_gt_thr_restored=(P(a)>th).mean() if th else None,share_gt_thr_released=(P(b)>th).mean() if th else None))
t=pd.DataFrame(r).round(3);t.to_csv(R/"results/phase0b_heads_summary.csv",index=False);print(t.to_string())
