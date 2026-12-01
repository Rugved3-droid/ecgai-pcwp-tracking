"""Bounded search for ANY wiring/input that exactly reproduces the published example (success: max|dp|<1e-3). Not used to tune anything."""
import sys,importlib.util,itertools,json
from pathlib import Path
import numpy as np,pandas as pd
R=Path(sys.argv[1]);spec=importlib.util.spec_from_file_location("teacher",R/"src/teacher.py");T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T);tf=T.tf
P=R/"data/raw/rhcnet/repo";H=str(P/"SavedModels/ecg_supervised_416.h5");w=T.SafeUnpickler(open(str(P/"SavedModels/trained_model/best_val_weights.pkl"),"rb")).load();bw=None
d=pd.read_csv(P/"Examples/samples.csv");c=d.columns;full=np.array(d[c[1:13]].iloc[1:].astype(float));a=full[::2];N=lambda z:(z-z.mean())/z.std()
I={"doc":N(a),"offset1":N(full[1::2]),"first5000@1k":N(full[:5000]),"perlead":(a-a.mean(0))/a.std(0),"persample":(a-a.mean(1,keepdims=True))/a.std(1,keepdims=True),"var":(a-a.mean())/a.var(),"raw":a,"mean_only":a-a.mean(),"uV":a*1000,"reversed_leads":N(a[:,::-1]),"lead_aVL_first":N(a[:,[0,1,2,4,3,5,6,7,8,9,10,11]]),"cols2-14":N(np.array(d[c[2:14]].iloc[1:].astype(float))[::2])}
I["adu4.88"]=a/.00488;I["V_first"]=N(a[:,[6,7,8,9,10,11,0,1,2,3,4,5]]);I["alpha"]=N(a[:,[0,1,2,3,4,5,6,7,8,9,10,11]][::-1])
base=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False);D=w[34:];names=list(I);X=np.array([I[k] for k in names],"f4")
acts={"relu":lambda v:np.maximum(v,0),"swish":lambda v:v/(1+np.exp(-np.clip(v,-60,60))),"lin":lambda v:v,"elu":lambda v:np.where(v>0,v,np.expm1(np.minimum(v,0))),"tanh":np.tanh}
ref=np.array([.85131407,.6292422,.27870268,.761517]);out=[]
for enc in("pkl","h5"):
  lat=tf.keras.Model(base.inputs,base.get_layer("embed").output)
  if enc=="pkl":lat.set_weights(w[:34])
  else:base=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False);lat=tf.keras.Model(base.inputs,base.get_layer("embed").output)
  Z=lat.predict(X,verbose=0).astype(float)
  for emb,act,where,sc in itertools.product(("pre","swish"),acts,("before","after"),(1.,.5)):
    f=acts[act];y=acts["swish"](Z) if emb=="swish" else Z
    for i in range(3):
        if where=="before":y=f(y)
        y=(y@D[2*i]+D[2*i+1])*sc
        if where=="after":y=f(y)
    q=1/(1+np.exp(-(y@D[6]+D[7])))
    for k,n in enumerate(names):out.append((abs(q[k]-ref).max(),enc,n,emb,act,where,sc,q[k].round(4).tolist()))
out.sort(key=lambda t:t[0]);print("combos",len(out),"exact matches",sum(o[0]<1e-3 for o in out));[print(o) for o in out[:5]]
w0=base.get_weights()
