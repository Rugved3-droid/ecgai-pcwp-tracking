"""Phase 1 diagnostic: why do raw and 0.5-40 Hz teacher logits agree on PTB-XL (r 0.98) but not on CODE-15% (r 0.46)?
Fixed random samples (seed 20261205), n = 1,000 each. For each ECG (500 Hz, 10 s, 12 leads, as fed to the teacher):
share of signal power below 0.5 Hz and above 40 Hz (all leads pooled, after removing each lead's mean), mean absolute
per-lead DC offset relative to the per-ECG SD, and |raw - bp| logit difference. Reads stored logits; no model is run.
Usage: .venv/Scripts/python -I src/phase1_filter_diag.py <project root>
"""
import sys, glob, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb, h5py

R = Path(sys.argv[1]); s = importlib.util.spec_from_file_location("p", R / "src/preprocess.py"); P = importlib.util.module_from_spec(s); s.loader.exec_module(P)
rng = np.random.default_rng(20261205)
def desc(x):
    dc = np.abs(x.mean(0)).mean() / x.std(); y = x - x.mean(0); F = np.abs(np.fft.rfft(y, axis=0)) ** 2; f = np.fft.rfftfreq(len(y), 1 / 500)
    t = F.sum(); return dict(dc_rel=dc, low_share=F[f < .5].sum() / t, high_share=F[f > 40].sum() / t)
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
db = pd.read_csv(X / "ptbxl_database.csv", usecols=["ecg_id", "filename_hr"]).merge(pd.read_csv(R / "results/phase1_logits_ptbxl.csv"), on="ecg_id").sample(1000, random_state=20261205)
rows = [dict(src="PTB-XL", d=abs(r["raw_PCWP>15"] - r["bp_PCWP>15"]), **desc(wfdb.rdsamp(str(X / r.filename_hr))[0])) for _, r in db.iterrows()]
C = pd.read_csv(R / "data/derived/phase1_logits_code15.csv").set_index("exam_id")
for k in (0, 1, 2):
    with h5py.File(R / f"data/raw/code15/part{k}/exams_part{k}.hdf5", "r") as h:
        ids = h["exam_id"][:]; ok = [j for j in range(len(ids)) if ids[j] in C.index]
        for j in np.sort(rng.choice(ok, 334, replace=False)):
            x = P.code15_to_500(h["tracings"][j]); c = C.loc[ids[j]]
            rows.append(dict(src="CODE-15%", d=abs(c["raw_PCWP>15"] - c["bp_PCWP>15"]), **desc(x)))
D = pd.DataFrame(rows); out = []
for src, g in D.groupby("src"):
    out.append(f"{src} (n {len(g)}): median |raw-bp logit| {g.d.median():.3f}; power share <0.5 Hz median {g.low_share.median():.4f} (p90 {g.low_share.quantile(.9):.4f}); "
               f">40 Hz median {g.high_share.median():.4f} (p90 {g.high_share.quantile(.9):.4f}); per-lead DC/SD median {g.dc_rel.median():.3f}")
    out.append(f"   Spearman of |raw-bp| with: <0.5 Hz share {g.d.corr(g.low_share, method='spearman'):.2f}; >40 Hz share {g.d.corr(g.high_share, method='spearman'):.2f}; DC {g.d.corr(g.dc_rel, method='spearman'):.2f}")
print("\n".join(out)); (R / "results/phase1_filter_diag.txt").write_text("\n".join(out) + "\n")
