"""Phase 4, H3 (plan section 3 H3; deviations item 13): student on SJLIFE clinical lead I and Apple Watch, agreement with
the teacher (results/phase4_teacher_sjlife.csv) and between devices. Estimation only.
Usage: .venv/Scripts/python -I src/phase4_h3.py <project root>
Writes results/phase4_h3_values.csv, results/phase4_h3.csv, results/phase4_h3.txt.
"""
import sys, glob, hashlib
from pathlib import Path
import numpy as np, pandas as pd, torch, torch.nn as nn
from scipy.signal import butter, sosfiltfilt, resample_poly

R = Path(sys.argv[1]); FS = 500; THR = .46; NB = 2000; sig = lambda v: 1 / (1 + np.exp(-v)); torch.set_num_threads(8)
tr = (R / "src/phase2_train.py").read_text(encoding="utf-8")
nt = dict(np=np, torch=torch, nn=nn, butter=butter, sosfiltfilt=sosfiltfilt, resample_poly=resample_poly, FS=FS,
          SOS=butter(2, [.5, 40], "band", fs=FS, output="sos"), rng=np.random.default_rng(0))
exec(compile(tr[tr.index("def prep("):tr.index("class Block")], "phase2_train:prep", "exec"), nt)
exec(compile(tr[tr.index("class Block"):tr.index("def loss_fn")], "phase2_train:model", "exec"), nt)
WP = R / "models/student_base.pt"; assert hashlib.sha256(WP.read_bytes()).hexdigest().startswith("ca0e6d89f9b50f24")
net = nt["Student"](); net.load_state_dict(torch.load(WP, weights_only=True)); net.eval()
def student(xs):
    with torch.no_grad(): return net(nt["prep"](np.array(xs))).numpy()[:, 1]

S = Path(glob.glob(str(R / "data/raw/sjlife/x/*/"))[0]); d = pd.read_csv(S / "shared_paired_data_243.csv")
T = pd.read_csv(R / "results/phase4_teacher_sjlife.csv"); n = T.N.values
CI = student([np.load(S / f"ClinicalECGs_full_243/clinical_ecg_{i}.npy")[0][0] for i in n])
Wv = []
for q in d.apple_loc_ECG_243:
    x = resample_poly(np.load(S / q).ravel().astype(float), 125, 128); assert len(x) == 15000
    Wv.append(np.median(student([x[k * 5000:(k + 1) * 5000] for k in range(3)])))
V = pd.DataFrame(dict(N=n, sudoID=T.sudoID, teacher=T["t_PCWP>15"], student_clinI=CI, student_watch=np.array(Wv),
                      gap_min=d.Minutes_ABS_Btw_Clinical_Apple.values, sex=d.gender_x.values, age=d.age_at_ecg.values))
V.to_csv(R / "results/phase4_h3_values.csv", index=False)

def icc31(a, b):
    Y = np.c_[a, b]; n_, k = Y.shape; gm = Y.mean(); rm = Y.mean(1); cm = Y.mean(0)
    msr = k * ((rm - gm) ** 2).sum() / (n_ - 1); mse = ((Y - rm[:, None] - cm[None] + gm) ** 2).sum() / ((n_ - 1) * (k - 1)); return (msr - mse) / (msr + (k - 1) * mse)
def kap(a, b):
    a, b = sig(a) > THR, sig(b) > THR; po = np.mean(a == b); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()); return (po - pe) / (1 - pe) if pe < 1 else np.nan
sp = lambda a, b: pd.Series(a).corr(pd.Series(b), method="spearman")
rows = []
for lab, a, b in (("student clinical lead I vs teacher", V.student_clinI.values, V.teacher.values), ("student watch vs teacher", V.student_watch.values, V.teacher.values),
                  ("student watch vs student clinical lead I", V.student_watch.values, V.student_clinI.values)):
    rng = np.random.default_rng(20261205); bs = []
    for _ in range(NB):
        i = rng.integers(0, len(a), len(a)); bs.append((icc31(a[i], b[i]), sp(a[i], b[i]), kap(a[i], b[i])))
    bs = np.array(bs); q = lambda j: np.nanpercentile(bs[:, j], [2.5, 97.5]); dd = a - b
    rows.append(dict(comparison=lab, n=len(a), ICC31=icc31(a, b), ICC_lo=q(0)[0], ICC_hi=q(0)[1], spearman=sp(a, b), sp_lo=q(1)[0], sp_hi=q(1)[1],
                     kappa=kap(a, b), k_lo=q(2)[0], k_hi=q(2)[1], mean_diff=dd.mean(), loa_lo=dd.mean() - 1.96 * dd.std(ddof=1), loa_hi=dd.mean() + 1.96 * dd.std(ddof=1),
                     pos_first=(sig(a) > THR).sum(), pos_second=(sig(b) > THR).sum()))
A = pd.DataFrame(rows); A.to_csv(R / "results/phase4_h3.csv", index=False)
nf = pd.read_csv(R / "results/phase1_noise_floor.csv"); nf = nf[(nf.variant == "bp") & (nf.gap == "all")].iloc[0]
t = V.teacher; L = [f"H3 SJLIFE: n {len(V)} pairs ({V.sudoID.nunique()} participants); sex {V.sex.value_counts().to_dict()}; age median {V.age.median():.0f} (range {V.age.min():.0f}-{V.age.max():.0f})",
     f"watch-clinical gap: median {V.gap_min.median():.0f} min; > 120 min {int((V.gap_min > 120).sum())}",
     f"Range restriction: teacher logit median {t.median():.2f} (IQR {t.quantile(.25):.2f} to {t.quantile(.75):.2f}; range {t.min():.2f} to {t.max():.2f}); above threshold (P > 0.46): {int((sig(t) > THR).sum())} of {len(t)}",
     f"Student logits: clinical lead I median {V.student_clinI.median():.2f}, watch median {V.student_watch.median():.2f}",
     f"Noise floor (PTB-XL teacher repeat ECG, bp): ICC(3,1) {nf.ICC31:.3f} ({nf.ICC31_lo:.3f}-{nf.ICC31_hi:.3f}); kappa {nf.kappa:.3f}", "", A.round(3).to_string(index=False)]
print("\n".join(L)); (R / "results/phase4_h3.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
