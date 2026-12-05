"""Phase 1 step 2: restored-head RHCNet (ReLU before the final layer; src/teacher.py head_relu=True) logits on
ALL PTB-XL ECGs and on all full-length (>= 10 s) CODE-15% exams in parts 0, 1, 2 and 17. Variants raw (primary) and bp.
No SCG-RHC or SJLIFE data are read. Labels are not read here.
Writes results/phase1_logits_ptbxl.csv, data/derived/phase1_logits_code15.csv, results/phase1_teacher_run.txt.
Usage: .venv-teacher/Scripts/python -I src/phase1_teacher.py <project root>
"""
import sys, glob, time, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb, h5py

R = Path(sys.argv[1])
def mod(n):
    s = importlib.util.spec_from_file_location(n, R / f"src/{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
T, P = mod("teacher"), mod("preprocess")
W = R / "data/raw/rhcnet/repo/SavedModels"
M = T.build(str(W / "ecg_supervised_416.h5"), str(W / "trained_model/best_val_weights.pkl"), head_relu=True)
V = ("raw", "bp"); log = []; t0 = time.time()

def infer(batch):
    out = {}
    for v in V:
        A = np.stack([P.normalize(P.variant(x, v)) for x in batch]); out[v] = M.predict(A, batch_size=256, verbose=0)
    return out

def cols(o):
    return {f"{v}_{c}": o[v][:, j] for v in V for j, c in enumerate(T.OUT)}

# ---- PTB-XL ----
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
p = pd.read_csv(X / "ptbxl_database.csv", usecols=["ecg_id", "patient_id", "filename_hr"])
rows, bad_leads, ein, B, ids = [], 0, [], [], []
def flush():
    global B, ids
    if B: o = infer(B); rows.append(pd.DataFrame({"ecg_id": ids, **cols(o)})); B, ids = [], []
for i, (eid, fn) in enumerate(zip(p.ecg_id, p.filename_hr)):
    x, f = wfdb.rdsamp(str(X / fn))
    if not P.check_leads(f["sig_name"]) or x.shape != (5000, 12) or f["fs"] != 500: bad_leads += 1; continue
    if i % 10 == 0: ein.append(P.einthoven_r(x))
    B.append(x); ids.append(eid)
    if len(B) == 1024: flush(); print("ptbxl", i + 1, f"{time.time() - t0:.0f}s", flush=True)
flush()
L = pd.concat(rows).merge(p[["ecg_id", "patient_id"]], on="ecg_id"); L.to_csv(R / "results/phase1_logits_ptbxl.csv", index=False)
log += [f"PTB-XL: {len(p)} listed; inferred {len(L)}; skipped for lead order/shape/fs {bad_leads}; "
        f"Einthoven r(III, II-I) on every 10th ECG: median {np.median(ein):.4f}, share > 0.99 {np.mean(np.array(ein) > .99):.3f} (n {len(ein)})"]

# ---- CODE-15% ----
ex = pd.read_csv(R / "data/raw/code15/exams.csv")
rows, ein, short, B, ids = [], [], 0, [], []
for k in (0, 1, 2, 17):
    with h5py.File(R / f"data/raw/code15/part{k}/exams_part{k}.hdf5", "r") as h:
        eids = h["exam_id"][:]; Tr = h["tracings"]
        for j in range(len(eids)):
            if eids[j] <= 0: continue
            x = P.code15_to_500(Tr[j])
            if x is None: short += 1; continue
            if j % 10 == 0: ein.append(P.einthoven_r(x))
            B.append(x); ids.append(int(eids[j]))
            if len(B) == 1024: flush(); print("code15 part", k, j, f"{time.time() - t0:.0f}s", flush=True)
    flush()
C = pd.concat(rows).rename(columns={"ecg_id": "exam_id"}).merge(ex[["exam_id", "patient_id", "trace_file"]], on="exam_id", how="left")
(R / "data/derived").mkdir(exist_ok=True); C.to_csv(R / "data/derived/phase1_logits_code15.csv", index=False)
log += [f"CODE-15% parts 0,1,2,17: full-length inferred {len(C)}; shorter than 10 s skipped {short}; "
        f"patients {C.patient_id.nunique()}; exam_id missing from exams.csv {C.patient_id.isna().sum()}; "
        f"Einthoven r median {np.median(ein):.4f}, share > 0.99 {np.mean(np.array(ein) > .99):.3f} (n {len(ein)})",
        f"wall time {time.time() - t0:.0f} s"]
print("\n".join(log)); (R / "results/phase1_teacher_run.txt").write_text("\n".join(log) + "\n")
