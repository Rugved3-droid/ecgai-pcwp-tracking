import sys, json, time, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location("teacher", R/"src/teacher.py"); T = importlib.util.module_from_spec(spec); spec.loader.exec_module(T)
P = R/"data/raw/rhcnet/repo"
m = T.build(str(P/"SavedModels/ecg_supervised_416.h5"), str(P/"SavedModels/trained_model/best_val_weights.pkl"))
d = pd.read_csv(P/"Examples/samples.csv"); a = np.array(d[d.columns[1:13]].iloc[1:].astype(float))[::2]
print("example shape", a.shape)
x = T.normalize(a)[None]; lg = m.predict(x, verbose=0)[0]; p = 1/(1+np.exp(-lg))
ref = np.array([0.85131407, 0.6292422, 0.27870268, 0.761517])
print("p", p, "ref", ref, "maxdiff", abs(p-ref).max())
from scipy.signal import butter, sosfiltfilt
var={}
var["scale x1000 (uV)"]=T.normalize(a*1000)[None]
var["polarity flipped"]=T.normalize(-a)[None]
var["bandpass 0.5-40"]=T.normalize(sosfiltfilt(butter(3,[.5,40],"band",fs=500,output="sos"),a,axis=0))[None]
z=np.zeros_like(a); z[:,0]=a[:,0]; var["lead I only, rest zero"]=T.normalize(z)[None]
vp={k:(1/(1+np.exp(-m.predict(v,verbose=0)[0]))).round(4).tolist() for k,v in var.items()}
[print(k,v) for k,v in vp.items()]
X=np.repeat(x,256,0); m.predict(X[:32],verbose=0); t=time.time(); m.predict(X,batch_size=32,verbose=0); dt=(time.time()-t)/256
print("sec/ECG",dt,"params",m.count_params(),"TF",T.tf.__version__)
json.dump(dict(outputs=T.OUT,p=p.tolist(),logits=lg.tolist(),published=ref.tolist(),maxdiff=float(abs(p-ref).max()),variants=vp,sec_per_ecg=dt,params=m.count_params()),open(R/"results/phase0_teacher.json","w"),indent=1)
