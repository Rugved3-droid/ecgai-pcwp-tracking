import sys,glob
import numpy as np,pandas as pd
from pathlib import Path
from scipy.signal import butter,sosfiltfilt,find_peaks,resample_poly
R=Path(sys.argv[1]);S=Path(glob.glob(str(R/"data/raw/sjlife/x/*/"))[0]);d=pd.read_csv(S/"shared_paired_data_243.csv")
def hr(v,fs):
    v=np.abs(sosfiltfilt(butter(3,[5,25],"band",fs=fs,output="sos"),v));w=int(.1*fs);v=np.convolve(v,np.ones(w)/w,"same");k,_=find_peaks(v,height=.35*np.percentile(v,98),distance=int(.3*fs));return 60*fs/np.median(np.diff(k)),k
def beat(v,fs):
    f=sosfiltfilt(butter(2,[.5,40],"band",fs=fs,output="sos"),v);_,k=hr(v,fs);w=int(.3*fs);B=[f[i-w:i+w] for i in k if i>w and i<len(f)-w];t=np.median(B,0);return np.interp(np.linspace(0,1,300),np.linspace(0,1,len(t)),t)
n=d.apple_loc_ECG_243.str.extract(r"(\d+)\.npy")[0].astype(int);print("apple file idx - sudoID idx:",(n-d.sudoID.str[4:].astype(int)).value_counts().to_dict());print("csv clinical path exists:",sum((S/q).exists() for q in d.clinical_loc_ECG_243),"apple path exists:",sum((S/q).exists() for q in d.apple_loc_ECG_243))
A=[np.load(S/q).ravel() for q in d.apple_loc_ECG_243];C=[np.load(S/f"ClinicalECGs_full_243/clinical_ecg_{i}.npy")[0] for i in n]
ha=np.array([hr(a,512)[0] for a in A]);hc=np.array([hr(c[1],500)[0] for c in C]);va=d.iloc[:,8].values;vw=d.ecgAvgHR.values
print("assume watch fs=512 (30.0 s)")
for nm,x,y in(("watch sig HR vs csv ecgAvgHR",ha,vw),("clinical sig HR vs csv VentricularRate",hc,va),("watch sig vs clinical sig",ha,hc),("csv watch vs csv clinical",vw,va)):print(nm,"r=%.3f med|d|=%.2f ratio=%.4f"%(np.corrcoef(x,y)[0,1],np.median(abs(x-y)),np.median(x/y)))
R_=np.array([np.std(c[2]-(c[1]-c[0]))/np.std(c[2]) for c in C]);print("clinical Einthoven resid med/max",np.median(R_),R_.max())
fr=np.unique(np.concatenate([c[0]%1 for c in C]));print("clinical value fractions",fr[:6]);print("amplitude ratio watch/clinical lead I (QRS ptp median)",np.median([np.ptp(beat(a,512))/np.ptp(beat(c[0],500)) for a,c in zip(A,C)]))
BA=np.array([beat(a,512) for a in A]);BA=(BA-BA.mean(1,keepdims=True))/BA.std(1,keepdims=True)
for L,nm in((0,"I"),(1,"II"),(2,"III")):
    B=np.array([beat(c[L],500) for c in C]);B=(B-B.mean(1,keepdims=True))/B.std(1,keepdims=True);M=BA@B.T/300;k=np.diag(M);print("watch vs clinical lead",nm,"own-pair beat r med %.3f, other med %.3f, own rank1 %.2f, median rank %d, frac r<0 %.3f, shifted-by-one med %.3f"%(np.median(k),np.median(M[~np.eye(243,dtype=bool)]),(M.argmax(1)==np.arange(243)).mean(),np.median((M>k[:,None]).sum(1)+1),(k<0).mean(),np.median(np.diag(M,1))))
m=d.Minutes_ABS_Btw_Clinical_Apple;print("gap min quant",m.quantile([0,.05,.1,.25,.5,.75,.9,.95,1]).round(1).to_dict(),">120min",(m>120).sum(),">12h",(m>720).sum())
print(d.gender_x.value_counts().to_dict(),d.iloc[:,5].value_counts().to_dict());print("watch sd>400",sum(a.std()>400 for a in A))
