"""Phase 2 data: unfiltered lead I at 500 Hz (5000 samples, float32, the native units of each source) plus teacher bp
targets (4 logits) and ECG-derived HR (60 / median RR, src/features.py rpeaks on the unfiltered lead).
  pool  = PTB-XL folds 1-8 + all full-length CODE-15% exams with teacher logits (parts 0, 1, 2, 17)
  test  = PTB-XL folds 9-10 (written to a separate file; the training script never opens it)
Writes data/derived/phase2_{pool,test}.npz and data/derived/phase2_{pool,test}_meta.csv.
Usage: .venv/Scripts/python -I src/phase2_extract.py <project root>
"""
import sys, glob, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb, h5py

R = Path(sys.argv[1]); D = R / "data/derived"
def mod(n):
    s = importlib.util.spec_from_file_location(n, R / f"src/{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
P, F = mod("preprocess"), mod("features")
OUT = ["mPAP>20", "PCWP>15", "PVR>3", "CO"]
def hr(x):
    k = F.rpeaks(x); return 60 / (np.median(np.diff(k)) / 500) if len(k) >= 2 else np.nan

X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
db = pd.read_csv(X / "ptbxl_database.csv", usecols=["ecg_id", "patient_id", "strat_fold", "filename_hr"])
T = pd.read_csv(R / "results/phase1_logits_ptbxl.csv")[["ecg_id"] + [f"bp_{o}" for o in OUT]]
db = db.merge(T, on="ecg_id")
sigs, meta = {"pool": [], "test": []}, {"pool": [], "test": []}
for _, r in db.iterrows():
    x = wfdb.rdsamp(str(X / r.filename_hr), channels=[0])[0][:, 0].astype(np.float32)
    s = "test" if r.strat_fold >= 9 else "pool"
    sigs[s].append(x); meta[s].append(dict(src="ptbxl", id=int(r.ecg_id), patient=f"ptbxl_{r.patient_id:.0f}", fold=int(r.strat_fold), hr=hr(x),
                                          **{f"t_{o}": r[f"bp_{o}"] for o in OUT}))
print("ptbxl done", len(sigs["pool"]), len(sigs["test"]), flush=True)
C = pd.read_csv(D / "phase1_logits_code15.csv").set_index("exam_id")
for k in (0, 1, 2, 17):
    with h5py.File(R / f"data/raw/code15/part{k}/exams_part{k}.hdf5", "r") as h:
        ids = h["exam_id"][:]; Tr = h["tracings"]
        for j in range(len(ids)):
            if ids[j] <= 0 or ids[j] not in C.index: continue
            x = P.code15_to_500(Tr[j])[:, 0].astype(np.float32); c = C.loc[ids[j]]
            sigs["pool"].append(x); meta["pool"].append(dict(src="code15", id=int(ids[j]), patient=f"code15_{int(c.patient_id)}", fold=0, hr=hr(x),
                                                            **{f"t_{o}": c[f"bp_{o}"] for o in OUT}))
    print("code15 part", k, len(sigs["pool"]), flush=True)
for s in ("pool", "test"):
    np.savez(D / f"phase2_{s}.npz", x=np.stack(sigs[s])); M = pd.DataFrame(meta[s]); M.to_csv(D / f"phase2_{s}_meta.csv", index=False)
    print(s, len(M), "HR missing", int(M.hr.isna().sum()), M.src.value_counts().to_dict(), flush=True)
