import sys,importlib.util
from pathlib import Path
import numpy as np, pandas as pd
R=Path(sys.argv[1]); spec=importlib.util.spec_from_file_location("teacher",R/"src/teacher.py");T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T);tf=T.tf
P=R/"data/raw/rhcnet/repo"; H=str(P/"SavedModels/ecg_supervised_416.h5")
base=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False)
w=T.SafeUnpickler(open(P/"SavedModels/trained_model/best_val_weights.pkl","rb")).load()
bw=base.get_weights(); names=[v.name for v in base.weights]
cc=lambda a,b: np.corrcoef(a.ravel(),b.ravel())[0,1] if a.shape==b.shape and a.size>1 else np.nan
print("pickle shapes tail",[x.shape for x in w[-12:]]); 
for i,a in enumerate(w[:34]):
    r=[(round(float(cc(a,b)),3),names[j]) for j,b in enumerate(bw) if a.shape==b.shape]; r.sort(key=lambda t:-abs(t[0]))
    print(i,a.shape,"identity r=%.3f"%cc(a,bw[i]),"relchange=%.3f"%(np.linalg.norm(a-bw[i])/np.linalg.norm(bw[i])),"best",r[:2], "stats %.3g %.3g"%(a.mean(),a.std()))
for a in w[34:]: print(a.shape,"%.4g %.4g |max| %.4g"%(a.mean(),a.std(),abs(a).max()))
# faithful subclass replica
class AppendNet(tf.keras.Model):
    def __init__(s,pre,nl=(64,48,24,4)):
        super().__init__(); s.pretrained_model=pre; s.dense_layers=[]; s.dropout_layers=[]
        for d in nl[:-1]: s.dense_layers.append(tf.keras.layers.Dense(d)); s.dropout_layers.append(tf.keras.layers.Dropout(.5))
        s.final_layer=tf.keras.layers.Dense(nl[-1])
    def call(s,x,training=False):
        y=s.pretrained_model(x)
        for d,dr in zip(s.dense_layers,s.dropout_layers): y=dr(s.dense_layers[s.dense_layers.index(d)](tf.nn.relu(y)),training=training)
        return tf.nn.sigmoid(s.final_layer(y))
lat=tf.keras.Model(base.inputs,base.get_layer("embed").output); m=AppendNet(lat); m.build((None,5000,12))
print([v.name for v in m.weights][:4],[v.name for v in m.weights][-10:]); m.set_weights(w)
d=pd.read_csv(P/"Examples/samples.csv"); a=np.array(d[d.columns[1:13]].iloc[1:].astype(float))[::2]; print(list(d.columns))
print("range",a.min(),a.max(),"faithful:",m.predict(T.normalize(a)[None],verbose=0)[0])
print("pretrained heads (rate,qt,qrs,pr standardized):",[o.ravel().tolist() for o in base.predict(T.normalize(a)[None],verbose=0)])
for k in("raw mV",a),("uV",a*1000): print(k[0],m.predict(k[1][None].astype("f4"),verbose=0)[0])
print("head-only transplant check, embed stats:",np.percentile(lat.predict(T.normalize(a)[None],verbose=0),[0,50,100]))
for l in base.layers:
    if l.__class__.__name__ in("Conv1D","MaxPooling1D"): c=l.get_config(); print(l.name,c.get("filters"),c.get("kernel_size"),c.get("padding"),c.get("pool_size"),c.get("strides"),c.get("dilation_rate"),c.get("activation"))
