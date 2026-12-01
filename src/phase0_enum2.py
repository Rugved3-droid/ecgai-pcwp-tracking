"""Final bounded expansion: every activation slot free. Exact match (max|dp|<1e-3) only. Search ends here."""
import sys,importlib.util,itertools
from pathlib import Path
src=(Path(sys.argv[1])/"src/phase0_enum.py").read_text().split("base=tf.keras.models")[0];exec(src)
acts={"relu":lambda v:np.maximum(v,0),"swish":lambda v:v/(1+np.exp(-np.clip(v,-60,60))),"lin":lambda v:v,"tanh":np.tanh,"sigm":lambda v:1/(1+np.exp(-np.clip(v,-60,60)))}
D=w[34:];ref=np.array([.85131407,.6292422,.27870268,.761517]);names=list(I);X=np.array([I[k] for k in names],"f4")
base=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False);lat=tf.keras.Model(base.inputs,base.get_layer("embed").output);out=[];n=0
for enc in("pkl","h5"):
  if enc=="pkl":lat.set_weights(w[:34])
  else:
    b2=tf.keras.models.load_model(H,custom_objects={"swish":tf.nn.swish},compile=False);lat=tf.keras.Model(b2.inputs,b2.get_layer("embed").output)
  Z=lat.predict(X,verbose=0).astype(float)
  for s in itertools.product(acts,repeat=4):
   for emb in("pre","swish"):
    y=acts["swish"](Z) if emb=="swish" else Z
    y=acts[s[0]](y)
    for i in range(3):y=acts[s[i+1]](y@D[2*i]+D[2*i+1])
    q=1/(1+np.exp(-(y@D[6]+D[7])))
    for k,nm in enumerate(names):out.append((abs(q[k]-ref).max(),enc,nm,emb,s,q[k].round(4).tolist()));n+=1
out.sort(key=lambda t:t[0]);print("combos",n,"exact",sum(o[0]<1e-3 for o in out),"within .05:",sum(o[0]<.05 for o in out));[print(o) for o in out[:8]]
