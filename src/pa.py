"""PA beat classifier: ported from D:/ecg-cpo-papi/scripts/s02a_pa_trace.py (waveform shape only, no tabulated values), unchanged thresholds."""
import numpy as np, pandas as pd
from scipy.signal import butter, filtfilt, find_peaks
FS=500
def beats(p):
    b,a=butter(3,15/(FS/2)); x=filtfilt(b,a,p); dx=np.gradient(x)*FS; pk,_=find_peaks(x,prominence=5,distance=int(.33*FS)); r=[]
    for k in range(1,len(pk)):
        s,e=pk[k-1],pk[k];L=e-s
        if L<.33*FS or L>2*FS: continue
        up=dx[s:e];h=int(.4*L);f=h+int(np.argmax(up[h:]));thr=.1*up[f]
        while f>0 and up[f]>thr: f-=1
        f=s+f
        if f-s<.15*FS: continue
        g=x[s:f+1];lo=int(.4*len(g));sl=np.polyfit(np.arange(len(g)-lo)/FS,g[lo:],1)[0];r.append((e/FS,x[e],x[f],x[f]-g.min(),sl,x[s:e].mean()))
    d=pd.DataFrame(r,columns=["t","sys","dia","edmin","slope","mean"]);d["pa"]=(d.edmin<=2)&(d.slope<5)&(d.sys-d.dia>=10)&(d.dia>=3)&(d.sys<=120);return d
def windows(p):
    """non-overlapping 10-s windows: valid (physiologic, non-sentinel), PA-like, median PAD/PAS/PAM of PA-like beats."""
    valid=np.isfinite(p)&(p>-30)&(p<200);q=np.where(valid,p,0);d=beats(q);rows=[]
    for i in range(len(p)//5000):
        s=slice(i*5000,(i+1)*5000);w=d[(d.t>=i*10)&(d.t<(i+1)*10)];g=w[w.pa];flat=(np.diff(p[s])==0).mean()
        ok=valid[s].mean()>.99 and np.std(q[s])>.3
        is_pa=ok and len(w)>=4 and w.pa.mean()>=.6
        rows.append(dict(t=i*10+5,valid=ok,pa=is_pa,frac_flat=flat,n=len(w),pas=g.sys.median() if is_pa else np.nan,pad=g.dia.median() if is_pa else np.nan,pam=g["mean"].median() if is_pa else np.nan,mean=q[s].mean() if ok else np.nan,ptp=np.percentile(q[s],95)-np.percentile(q[s],5) if ok else np.nan))
    return pd.DataFrame(rows)
