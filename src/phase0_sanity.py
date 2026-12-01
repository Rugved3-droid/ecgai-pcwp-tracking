import sys,importlib.util,ast,glob,json
from pathlib import Path
import numpy as np,pandas as pd,wfdb
from scipy.signal import find_peaks,butter,sosfiltfilt
R=Path(sys.argv[1]);spec=importlib.util.spec_from_file_location("teacher",R/"src/teacher.py");T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T);tf=T.tf
P=R/"data/raw/rhcnet/repo";H=str(P/"SavedModels/ecg_supervised_416.h5");base=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False);m=T.build(H,str(P/"SavedModels/trained_model/best_val_weights.pkl"),head_relu=(len(sys.argv)<3))
X=Path(glob.glob(str(R/"data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent;p=pd.read_csv(X/"ptbxl_database.csv");s=p.scp_codes.map(ast.literal_eval)
nor=p[s.map(lambda k:k.get("NORM",0)==100)].sample(200,random_state=1);lb=p[s.map(lambda k:"CLBBB" in k)].sample(150,random_state=1);rnd=p.sample(1000,random_state=2)
sos=butter(3,[5,25],"band",fs=500,output="sos")
def hr(a):
    v=np.abs(sosfiltfilt(sos,a[:,:],axis=0)).sum(1);v=np.convolve(v,np.ones(50)/50,"same");k,_=find_peaks(v,height=.35*np.percentile(v,99),distance=150);return 30000/np.median(np.diff(k)) if len(k)>3 else np.nan
def ld(df):
    A=[wfdb.rdsamp(str(X/f))[0] for f in df.filename_hr];return np.array([T.normalize(a) for a in A]),np.array([hr(a) for a in A])
g={k:ld(v) for k,v in(("norm",nor),("lbbb",lb),("rnd",rnd))};o={k:np.hstack(base.predict(v[0],verbose=0)) for k,v in g.items()}
h=g["rnd"][1];ok=np.isfinite(h);from scipy.stats import spearmanr
print("pretrained RATE head vs measured HR: pearson %.3f spearman %.3f n=%d"%(np.corrcoef(h[ok],o["rnd"][ok,0])[0,1],spearmanr(h[ok],o["rnd"][ok,0])[0],ok.sum()))
for j,n in enumerate(("rate","qt","qrs","pr")):print(n,"NORM med %.2f CLBBB med %.2f"%(np.median(o["norm"][:,j]),np.median(o["lbbb"][:,j])),"all-random 5/50/95",np.percentile(o["rnd"][:,j],[5,50,95]).round(2))
l=m.predict(g["rnd"][0],verbose=0);q=1/(1+np.exp(-l));print("teacher P, random PTB-XL (n=1000, NOT by label) 5/25/50/75/95:");print(np.c_[T.OUT,np.percentile(q,[5,25,50,75,95],axis=0).T.round(3)]);print("frac PCWP>0.46:",(q[:,1]>.46).mean(),"frac >0.99",(q[:,1]>.99).mean());print("logit corr between 4 outputs\n",np.corrcoef(l.T).round(3));print("corr(PCWP logit, HR) %.3f"%np.corrcoef(l[ok,1],h[ok])[0,1])
d=pd.read_csv(P/"Examples/samples.csv");a=np.array(d[d.columns[1:13]].iloc[1:].astype(float))[::2];print("example ECG HR",hr(a),"Einthoven resid/sd",(a[:,2]-(a[:,1]-a[:,0])).std()/a[:,2].std(),"lead sds",a.std(0).round(3))
