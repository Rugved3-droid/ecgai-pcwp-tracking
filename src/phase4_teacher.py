"""Phase 4 (H3) teacher on SJLIFE clinical 12-lead (deviations item 13): restored RHCNet, bp variant, logits.
Usage: .venv-teacher/Scripts/python -I src/phase4_teacher.py <project root>
Writes results/phase4_teacher_sjlife.csv (file number N, 4 logits).
"""
import sys, glob, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1])
def mod(n):
    s = importlib.util.spec_from_file_location(n, R / f"src/{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
T, P = mod("teacher"), mod("preprocess")
W = R / "data/raw/rhcnet/repo/SavedModels"
M = T.build(str(W / "ecg_supervised_416.h5"), str(W / "trained_model/best_val_weights.pkl"), head_relu=True)
S = Path(glob.glob(str(R / "data/raw/sjlife/x/*/"))[0]); d = pd.read_csv(S / "shared_paired_data_243.csv")
n = d.apple_loc_ECG_243.str.extract(r"(\d+)\.npy")[0].astype(int)
X = np.stack([P.normalize(P.variant(np.load(S / f"ClinicalECGs_full_243/clinical_ecg_{i}.npy")[0].T, "bp")) for i in n])
assert X.shape == (243, 5000, 12)
o = M.predict(X, batch_size=64, verbose=0)
pd.DataFrame({"N": n, "sudoID": d.sudoID, **{f"t_{c}": o[:, j] for j, c in enumerate(T.OUT)}}).to_csv(R / "results/phase4_teacher_sjlife.csv", index=False)
print("teacher SJLIFE", o.shape)
