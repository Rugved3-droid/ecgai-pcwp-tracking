"""ECGFounder PCA basis (plan 2.4 item 3; deviations item 10 C6): 1-lead embeddings (1,024-d) of all PTB-XL folds 1-8
lead I (500 Hz records), each dimension z-scored with the folds 1-8 mean/SD, PCA by SVD; first 4 components kept.
Never uses SCG-RHC or SJLIFE.
Usage: .venv/Scripts/python -I src/phase3_pca.py <project root>
Writes results/phase3_pca.npz (mean, sd, components[4, 1024], explained variance ratio) and results/phase3_pca.txt.
"""
import sys, glob, time, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb, torch

R = Path(sys.argv[1])
s_ = importlib.util.spec_from_file_location("encoder", R / "src/encoder.py"); E = importlib.util.module_from_spec(s_); s_.loader.exec_module(E)
torch.set_num_threads(8); m = E.load(R / "data/raw/ecgfounder/1_lead_ECGFounder.pth")
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
p = pd.read_csv(X / "ptbxl_database.csv"); p = p[p.strat_fold <= 8].reset_index(drop=True)
Z = []; t0 = time.time()
with torch.no_grad():
    for i in range(0, len(p), 64):
        xs = np.array([E.prep(wfdb.rdsamp(str(X / f), channels=[0])[0][:, 0]) for f in p.filename_hr[i:i + 64]])
        Z.append(m(torch.from_numpy(xs)[:, None])[1].numpy())
        if i % 1280 == 0: print(i, f"{time.time() - t0:.0f} s", flush=True)
Z = np.vstack(Z).astype(np.float64); assert np.isfinite(Z).all()
mu, sd = Z.mean(0), Z.std(0) + 1e-6; C = (Z - mu) / sd
U, s, Vt = np.linalg.svd(C - C.mean(0), full_matrices=False); evr = s ** 2 / (s ** 2).sum()
np.savez(R / "results/phase3_pca.npz", mean=mu, sd=sd, center=C.mean(0), components=Vt[:4], evr=evr[:32], n=len(Z))
L = [f"ECGFounder PCA on PTB-XL folds 1-8 lead I: n {len(Z)} ECGs; embedding dim {Z.shape[1]}; minutes {(time.time() - t0) / 60:.1f}",
     f"explained variance ratio PC1-4: {np.round(evr[:4], 4).tolist()}; cumulative k=4,8,16,32: {np.round(np.cumsum(evr)[[3, 7, 15, 31]], 3).tolist()}"]
print("\n".join(L)); (R / "results/phase3_pca.txt").write_text("\n".join(L) + "\n")
