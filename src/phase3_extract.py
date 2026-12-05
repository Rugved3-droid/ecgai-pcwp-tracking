"""Phase 3 window-level outputs on SCG-RHC (plan 2.1-2.5; deviations item 10). One scripted run per family (plan 7.8).
Run only after results/phase3_polarity.csv and results/phase3_pca.npz exist.
  Pairs: every window in results/step7_windows.csv (patch and Mac-Lab lead I, +/-120 s, clean flags from step 7):
         student logit (frozen student_base.pt; patch polarity applied) for all; QT, QRS amplitude (features v1) and
         ECGFounder PC1-4 for the +/-60 s patch windows.
  Dense: PA-like windows in [baseline wedge - 120 s, on-drug wedge + 300 s] (results/phase0b_pa_windows.csv): clean
         check (patch, c 0.54), HR, student logit, PAM and PAD.
  H1:    the 72 first procedures (results/phase3_h1_cohort.csv), +/-60 s around the baseline wedge: clean check (patch,
         with W literal and W-not-applied flags; Mac-Lab lead I), HR, student logit.
Usage: .venv/Scripts/python -I src/phase3_extract.py <project root>
"""
import sys, json, hashlib, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb, torch, torch.nn as nn
from scipy.signal import butter, sosfiltfilt, resample_poly

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc/processed_data"; FS = 500; torch.set_num_threads(8)
def mod(n):
    s = importlib.util.spec_from_file_location(n, R / f"src/{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
F, E = mod("features"), mod("encoder")
ch = json.loads((R / "results/phase0b_features_dev_choice.json").read_text()); F.set_v1(ch["QF"], ch["QS"], ch["QT"], ch["TF"])
src = (R / "src/prereg_clean_thresholds.py").read_text(encoding="utf-8")
ns = dict(np=np, F=F, FS=FS, BP=butter(2, [.5, 40], "band", fs=FS, output="sos"), sosfiltfilt=sosfiltfilt)
exec(compile(src[src.index("def flat_run_s"):src.index("# ---- PTB-XL")], "prereg_clean_thresholds", "exec"), ns)
flat_run_s, stats = ns["flat_run_s"], ns["stats"]
tr = (R / "src/phase2_train.py").read_text(encoding="utf-8")
nt = dict(np=np, torch=torch, nn=nn, butter=butter, sosfiltfilt=sosfiltfilt, resample_poly=resample_poly, FS=FS,
          SOS=butter(2, [.5, 40], "band", fs=FS, output="sos"), rng=np.random.default_rng(0))
exec(compile(tr[tr.index("def prep("):tr.index("class Block")], "phase2_train:prep", "exec"), nt)
exec(compile(tr[tr.index("class Block"):tr.index("def loss_fn")], "phase2_train:model", "exec"), nt)
WP = R / "models/student_base.pt"; assert hashlib.sha256(WP.read_bytes()).hexdigest().startswith("ca0e6d89f9b50f24")
net = nt["Student"](); net.load_state_dict(torch.load(WP, weights_only=True)); net.eval()
fm = E.load(R / "data/raw/ecgfounder/1_lead_ECGFounder.pth"); pca = np.load(R / "results/phase3_pca.npz")
FLIP = pd.read_csv(R / "results/phase3_polarity.csv").set_index("record").flip.to_dict()

def sig(rec, a, chan):
    x = wfdb.rdsamp(str(S / rec), sampfrom=int(round(a * FS)), sampto=int(round(a * FS)) + 10 * FS, channel_names=[chan])[0][:, 0]
    return x
def student(xs):
    with torch.no_grad(): return net(nt["prep"](np.array(xs))).numpy()[:, 1]
def founder(xs):
    with torch.no_grad(): f = fm(torch.from_numpy(np.array([E.prep(x) for x in xs]))[:, None])[1].numpy().astype(np.float64)
    return (((f - pca["mean"]) / pca["sd"]) - pca["center"]) @ pca["components"].T
def clean_stats(x, patch):
    if not np.isfinite(x).all(): return dict(nonfinite=True, flat_s=np.nan, n_beats=0, hr=np.nan, tcorr=np.nan, wrap=False)
    return dict(nonfinite=False, **stats(x, flat_run_s(x, FS)), wrap=bool(patch and np.abs(x).max() > 200))
def is_clean(d, c, wrap_col="wrap"):
    return (~d.nonfinite) & (d.flat_s <= 1.0) & (d.n_beats >= 4) & d.hr.between(30, 180) & (d.tcorr >= c) & (~d[wrap_col])

# ---------------- pairs ----------------
W = pd.read_csv(R / "results/step7_windows.csv")
X = [sig(r.record, r.start, "patch_ECG" if r.input == "patch" else "ECG_lead_I") for r in W.itertuples()]
X = [(-x if (r.input == "patch" and FLIP[r.record]) else x) for x, r in zip(X, W.itertuples())]
W["logit"] = np.concatenate([student([np.nan_to_num(x) for x in X[i:i + 256]]) for i in range(0, len(X), 256)])
arm = np.where((W.input == "patch") & W.in60)[0]
fe = pd.DataFrame([F.features(X[i]) for i in arm], index=arm); W.loc[arm, "qt"] = fe.qt; W.loc[arm, "qrs_ptp"] = fe.qrs_ptp
pcs = np.vstack([founder([X[i] for i in arm[j:j + 64]]) for j in range(0, len(arm), 64)])
for k in range(4): W.loc[arm, f"pc{k + 1}"] = pcs[:, k]
W.to_csv(R / "results/phase3_pair_windows.csv", index=False); print("pairs", len(W), flush=True)

# ---------------- dense ----------------
P = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id"); PA = pd.read_csv(R / "results/phase0b_pa_windows.csv")
Dn = pd.read_csv(R / "results/step7_dense.csv"); D = []
for rec in Dn.record:
    q = PA[(PA.id == rec) & PA.pa & (PA.t > P.loc[rec, "t_bl"] - 120) & (PA.t < P.loc[rec, "t_vi"] + 300)]
    for r in q.itertuples():
        x = sig(rec, r.t - 5, "patch_ECG"); x = -x if FLIP[rec] else x
        D.append(dict(record=rec, t=r.t, pam=r.pam, pad=r.pad, **clean_stats(x, True), x=x))
D = pd.DataFrame(D); D["clean054"] = is_clean(D, .54)
D["logit"] = np.concatenate([student([np.nan_to_num(x) for x in D.x.iloc[i:i + 256]]) for i in range(0, len(D), 256)])
D.drop(columns="x").to_csv(R / "results/phase3_dense_windows.csv", index=False); print("dense", len(D), flush=True)

# ---------------- H1 ----------------
H = pd.read_csv(R / "results/phase3_h1_cohort.csv"); Hw = []
for r in H.itertuples():
    if not np.isfinite(r.t_bl): continue
    h = wfdb.rdheader(str(S / r.record)); dur = h.sig_len / FS
    for k in range(12):
        a = r.t_bl - 60 + 10 * k
        if a < 0 or a + 10 > dur: continue
        for chan, inp in (("patch_ECG", "patch"), ("ECG_lead_I", "leadI")):
            if chan not in h.sig_name: continue
            x = sig(r.record, a, chan); x = -x if (inp == "patch" and FLIP.get(r.record, False)) else x
            Hw.append(dict(record=r.record, input=inp, start=a, **clean_stats(x, inp == "patch"), x=x))
Hw = pd.DataFrame(Hw); Hw["clean054"] = is_clean(Hw, .54); Hw["clean054_noW"] = is_clean(Hw.assign(wrap=False), .54)
Hw["logit"] = np.concatenate([student([np.nan_to_num(x) for x in Hw.x.iloc[i:i + 256]]) for i in range(0, len(Hw), 256)])
Hw.drop(columns="x").to_csv(R / "results/phase3_h1_windows.csv", index=False); print("h1", len(Hw), flush=True)
