import sys,h5py,numpy as np,collections
with h5py.File(sys.argv[1]+"/data/raw/code15/part17/exams_part17.hdf5","r") as f:
    t=f["tracings"];L=[]
    for i in range(0,len(t),500):
        b=t[i:i+500];L+=list((np.abs(b).sum(2)>0).sum(1))
    L=np.array(L);print("nonzero samples/400Hz: frac >=4000 (10 s):",(L>=4000).mean().round(3),"frac 2800-3000 (~7.3 s):",((L>=2700)&(L<3000)).mean().round(3),"n empty",(L==0).sum(),"n",len(L))
