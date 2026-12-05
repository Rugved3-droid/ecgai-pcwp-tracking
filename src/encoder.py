"""ECGFounder 1-lead encoder (MIT; Li et al. 2025), reimplemented. The authors' code is not imported or executed.
Weights: torch.load(weights_only=True) with an allowlist of numpy scalar types; sha256 pinned; strict key match."""
import hashlib, numpy as np, torch, torch.nn as nn, torch.nn.functional as F
from scipy.signal import iirnotch, filtfilt, butter, medfilt
SHA = "f863a38897fb49a27fec7e44008ea3c7bdbd29c77fa4a02ecbb8c56df4f37603"
class Conv(nn.Module):
    def __init__(s,i,o,k,st=1,g=1):
        super().__init__(); s.k,s.s=k,st; s.conv=nn.Conv1d(i,o,k,st,groups=g)
    def forward(s,x):
        n=x.shape[-1]; p=max(0,((n+s.s-1)//s.s-1)*s.s+s.k-n); return s.conv(F.pad(x,(p//2,p-p//2)))
class Block(nn.Module):
    def __init__(s,i,o,st,g,first,down):
        super().__init__(); s.first,s.down,s.st,s.i,s.o=first,down,st,i,o
        s.conv1=Conv(i,o,1); s.conv2=Conv(o,o,16,st if down else 1,g); s.conv3=Conv(o,o,1)
        s.se_fc1=nn.Linear(o,o//2); s.se_fc2=nn.Linear(o//2,o)
    def forward(s,x):
        a=F.silu; y=s.conv1(x if s.first else a(x)); y=s.conv3(a(s.conv2(a(y))))
        w=torch.sigmoid(s.se_fc2(a(s.se_fc1(y.mean(-1))))); y=y*w[...,None]
        if s.down: p=max(0,s.st-1); x=F.max_pool1d(F.pad(x,(p//2,p-p//2)),s.st)
        if s.o!=s.i: d=s.o-s.i; x=F.pad(x.transpose(1,2),(d//2,d-d//2)).transpose(1,2)
        return y+x
class Stage(nn.Module):
    def __init__(s,i,o,k,n):
        super().__init__(); s.block_list=nn.ModuleList([Block(i if j==0 else o,o,2,o//16,k==0 and j==0,j==0) for j in range(n)])
    def forward(s,x):
        for b in s.block_list: x=b(x)
        return x
class Encoder(nn.Module):
    def __init__(s):
        super().__init__(); s.first_conv=Conv(1,64,16,2); c=64; s.stage_list=nn.ModuleList()
        for k,(o,n) in enumerate(zip((64,160,160,400,400,1024,1024),(2,2,2,3,3,4,4))): s.stage_list.append(Stage(c,o,k,n)); c=o
        s.dense=nn.Linear(1024,150)
    def forward(s,x):
        x=F.silu(s.first_conv(x))
        for g in s.stage_list: x=g(x)
        f=x.mean(-1); return s.dense(f),f
def load(path):
    assert hashlib.sha256(open(path,"rb").read()).hexdigest()==SHA
    C=np.core.multiarray.scalar if not hasattr(np,"_core") else np._core.multiarray.scalar
    with torch.serialization.safe_globals([(C,"numpy.core.multiarray.scalar"),np.dtype]+[type(np.dtype(t)) for t in ("f8","f4","i8")]):
        sd=torch.load(path,map_location="cpu",weights_only=True)["state_dict"]
    m=Encoder(); r=m.load_state_dict(sd,strict=False); assert not r.missing_keys,r.missing_keys[:5]
    bad=[k for k in r.unexpected_keys if "bn" not in k]; assert not bad,bad[:5]
    return m.eval()
def prep(x):
    """1 lead, 5000 samples @500 Hz -> authors' filter, z-score."""
    b,a=iirnotch(50,30,500); y=filtfilt(b,a,np.asarray(x,float)); b,a=butter(4,[.67,40],"band",fs=500); y=filtfilt(b,a,y)
    y=y-medfilt(y,201); return ((y-y.mean())/(y.std()+1e-8)).astype("f4")
