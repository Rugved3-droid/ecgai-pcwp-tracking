"""Phase 0b step 2, DEVELOPMENT ONLY: choose the v1 QRS and T-end parameters on PTB-XL folds 1-8.

Reference: Glasgow (Uni-G) lead-I QRS_Dur_I and QT_Int_I from PTB-XL+ 1.0.1 (an algorithm, not a human over-read).
Grid (fixed before running): QF in {.03,.05,.08,.12,.16} x QS in {5,9,13} samples (10/18/26 ms);
T end: tangent, or slope threshold TF in {.1,.2,.3}.
Criterion (fixed before running): lowest median absolute error vs Glasgow; ties (within 0.5 ms) -> higher Pearson r.
QRS is chosen first; T end is then chosen with the chosen QRS (QT runs from QRS onset).
Folds 9-10 are not read. Writes results/phase0b_features_dev.csv and results/phase0b_features_dev_choice.json.
Usage: .venv/Scripts/python -I src/phase0b_features_dev.py <project root> [n]
"""
import sys, glob, json, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb
from scipy.signal import butter, sosfiltfilt

R = Path(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
s = importlib.util.spec_from_file_location("features", R / "src/features.py"); F = importlib.util.module_from_spec(s); s.loader.exec_module(F)
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
p = pd.read_csv(X / "ptbxl_database.csv"); p = p[p.strat_fold <= 8].sample(N, random_state=20261204)
u = pd.read_csv(R / "data/raw/ptbxl_plus/features/unig_features.csv", usecols=["ecg_id", "QRS_Dur_I", "QT_Int_I"]).set_index("ecg_id")
p = p.join(u, on="ecg_id")

beats = []
for fn in p.filename_hr:
    x = wfdb.rdsamp(str(X / fn), channels=[0])[0][:, 0]
    k = F.rpeaks(x); mb = F.median_beat(x) if len(k) >= 5 else None
    if mb is None: beats.append(None); continue
    m, a, rr, A = mb; d = np.abs(np.gradient(sosfiltfilt(butter(2, 40, fs=F.FS, output="sos"), m)))
    beats.append((m, a, rr, d))
print(f"dev ECGs {N}, median beat available {sum(b is not None for b in beats)}")

def run(QF, QS, QT, TF, qrs_method="v1", qt_method="v1"):
    F.set_v1(QF, QS, QT, TF); out = []
    for b in beats:
        if b is None: out.append((np.nan, np.nan)); continue
        m, a, rr, d = b; on, off = F.qrs_bounds(d, a, qrs_method)
        base = np.median(m[on - 12:on - 2]) if on > 14 else np.nan
        te = F.t_end(m, off, base, "v0" if qt_method == "v0" else QT)
        qt = (te - on) * 2 if te == te and 220 < (te - on) * 2 < 650 else np.nan
        out.append(((off - on) * 2, qt))
    return np.array(out)

def score(est, ref):
    ok = np.isfinite(est) & np.isfinite(ref); e = est[ok] - ref[ok]
    return dict(n=int(ok.sum()), mae=float(np.median(np.abs(e))), bias=float(np.median(e)), r=float(np.corrcoef(est[ok], ref[ok])[0, 1]))

rows = []
v0 = run(None, None, None, None, "v0", "v0")
rows.append(dict(kind="QRS", method="v0") | score(v0[:, 0], p.QRS_Dur_I.values))
rows.append(dict(kind="QT", method="v0") | score(v0[:, 1], p.QT_Int_I.values))
for QF in (.03, .05, .08, .12, .16):
    for QS in (5, 9, 13):
        rows.append(dict(kind="QRS", method="v1", QF=QF, QS=QS) | score(run(QF, QS, "tangent", None)[:, 0], p.QRS_Dur_I.values))
T = pd.DataFrame(rows); q = T[(T.kind == "QRS") & (T.method == "v1")].copy()
best = q[q.mae <= q.mae.min() + .5].sort_values("r", ascending=False).iloc[0]; QF, QS = float(best.QF), int(best.QS)
for QT, TF in (("tangent", None), ("thr", .1), ("thr", .2), ("thr", .3)):
    rows.append(dict(kind="QT", method="v1", QF=QF, QS=QS, QT=QT, TF=TF) | score(run(QF, QS, QT, TF)[:, 1], p.QT_Int_I.values))
T = pd.DataFrame(rows); q = T[(T.kind == "QT") & (T.method == "v1")]
bt = q[q.mae <= q.mae.min() + .5].sort_values("r", ascending=False).iloc[0]
choice = dict(QF=QF, QS=QS, QT=bt.QT, TF=None if pd.isna(bt.TF) else float(bt.TF), dev_n=N, dev_seed=20261204, reference="Uni-G lead I (PTB-XL+ 1.0.1)")
pd.set_option("display.width", 200); print(T.round(3).to_string(index=False)); print("CHOICE", choice)
T.to_csv(R / "results/phase0b_features_dev.csv", index=False)
(R / "results/phase0b_features_dev_choice.json").write_text(json.dumps(choice, indent=1))
