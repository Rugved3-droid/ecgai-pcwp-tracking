"""6b validity checks. PTB-XL ONLY (folds 9-10 for label sanity); nothing from SCG-RHC or SJLIFE is read."""
import sys,importlib.util,glob,ast,time,json
from pathlib import Path
import numpy as np,pandas as pd,wfdb,torch
from sklearn.metrics import roc_auc_score
R=Path(sys.argv[1]).resolve()
def imp(n):
    s=importlib.util.spec_from_file_location(n,R/f"src/{n}.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
E,Fe=imp("encoder"),imp("features");torch.set_num_threads(4);m=E.load(R/"data/raw/ecgfounder/1_lead_ECGFounder.pth")
X=Path(glob.glob(str(R/"data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent;p=pd.read_csv(X/"ptbxl_database.csv");p["s"]=p.scp_codes.map(ast.literal_eval);p["n"]=p.s.map(lambda k:"NORM" in k)
rd=lambda f:wfdb.rdsamp(str(X/f),channels=[0])[0][:,0]
tasks=[l.strip() for l in open(R/"data/raw/ecgfounder/tasks.txt",encoding="utf8") if l.strip()]
q=p[p.strat_fold>=9].sample(2000,random_state=7);xs=[rd(f) for f in q.filename_hr]
t=time.time();O,Z=[],[]
with torch.no_grad():
    for i in range(0,len(xs),32):
        a,b=m(torch.from_numpy(np.array([E.prep(x) for x in xs[i:i+32]]))[:,None]);O.append(a.numpy());Z.append(b.numpy())
O,Z=np.vstack(O),np.vstack(Z);print("s/ECG incl prep %.3f"%((time.time()-t)/len(xs)),"feat",Z.shape,"finite",np.isfinite(Z).all())
for nm,c in(("ATRIAL FIBRILLATION","AFIB"),("LEFT BUNDLE BRANCH BLOCK","CLBBB"),("RIGHT BUNDLE BRANCH BLOCK","CRBBB"),("SINUS BRADYCARDIA","SBRAD"),("SINUS TACHYCARDIA","STACH"),("LEFT VENTRICULAR HYPERTROPHY","LVH")):
    y=q.s.map(lambda k:c in k).values;print("lead I head",nm,"AUROC vs PTB-XL %.3f"%roc_auc_score(y,O[:,tasks.index(nm)]),"n+",y.sum())
f=pd.DataFrame([Fe.features(x) for x in xs]);print("feature missing %",(f.isna().mean()*100).round(1).to_dict());print(f.describe().loc[["5%","25%","50%","75%","95%"]].round(3).to_string() if "5%" in f.describe().index else f.quantile([.05,.25,.5,.75,.95]).round(3).to_string())
g=lambda c:q.s.map(lambda k:c in k).values;nn=q.n.values
for c,k in(("CLBBB","qrs"),("CRBBB","qrs"),("1AVB","pr"),("LNGQT","qtc_f"),("SBRAD","hr"),("STACH","hr")):
    y=g(c);s=f[k].values;u=(y|nn)&np.isfinite(s);print(k,c,"median %.1f vs NORM %.1f"%(np.nanmedian(s[y]),np.nanmedian(s[nn])),"AUROC %.3f n+ %d"%(roc_auc_score(y[u],s[u]),y[u].sum()) if y[u].sum()>3 else "n<4")
y=g("AFIB");print("P measurable: AFIB %.2f NORM %.2f"%(f.pr[y].notna().mean(),f.pr[nn].notna().mean()))
# within-recording split-half repeatability (two 5-s halves): short-term measurement noise of each feature
h=pd.DataFrame([{**{k+"_a":v for k,v in Fe.features(x[:2500]).items()},**{k+"_b":v for k,v in Fe.features(x[2500:]).items()}} for x in xs[:1000]])
for k in f.columns:
    a,b=h[k+"_a"],h[k+"_b"];u=a.notna()&b.notna();d=(a-b)[u];print("split-half",k,"n",u.sum(),"median|d| %.3f"%d.abs().median(),"r %.3f"%np.corrcoef(a[u],b[u])[0,1])
# label-free PCA basis candidate: variance captured, and HR recoverability
C=(Z-Z.mean(0))/(Z.std(0)+1e-6);s=np.linalg.svd(C-C.mean(0),compute_uv=False)**2;print("PCA cum var k=4,8,16,32:",(np.cumsum(s)/s.sum())[[3,7,15,31]].round(3))
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import cross_val_predict,GroupKFold
u=f.hr.notna().values;pr=cross_val_predict(RidgeCV(np.logspace(0,5,10)),C[u],f.hr[u],cv=GroupKFold(5),groups=q.patient_id.values[u]);print("HR from embedding, patient-held-out R2 %.3f"%(1-((pr-f.hr[u])**2).mean()/f.hr[u].var()))
