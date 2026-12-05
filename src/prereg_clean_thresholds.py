"""Clean-window thresholds for prereg section 2.2, set on PTB-XL and checked on CODE-15% ONLY (no SCG-RHC / SJLIFE).

Components of a clean 10-s lead-I window (fixed in the prereg draft v2):
  F  no flat segment > 1 s: a run of identical consecutive samples (diff == 0) longer than 1 s, on the native signal
  W  no int32 wrap/saturation sample (|raw| > 2e8 counts) -- applies to the raw SCG-RHC patch only; not testable here
  H  R peaks by src/features.py rpeaks; ECG-derived HR (60 / median RR) within 30-180 bpm and >= 4 beats
  C  median correlation of beats to the window's median beat >= c   (beats: 0.5-40 Hz band, -340 ms to +min(600, 0.75 RR) ms)
Setting c (fixed in the draft): PTB-XL folds 1-8, lead I, ECGs with no noise flag in any of baseline_drift, static_noise,
burst_noise, electrodes_problems; among those passing F and H, c = the largest value at which >= 99% pass
(= the 1st percentile of the statistic, rounded DOWN to 0.01).
Reported: pass rates in unflagged / flagged PTB-XL folds 1-8 and in a fixed-seed sample of full-length CODE-15% exams
(parts 0-2, lead I, 400 Hz resampled to 500 Hz; zero padding trimmed; F checked at native 400 Hz).
Usage: .venv/Scripts/python -I src/prereg_clean_thresholds.py <project root> [n_code15]
"""
import sys, glob, json
from pathlib import Path
import numpy as np, pandas as pd, wfdb, h5py, importlib.util
from scipy.signal import butter, sosfiltfilt, resample_poly

R = Path(sys.argv[1]); NC = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
s = importlib.util.spec_from_file_location("features", R / "src/features.py"); F = importlib.util.module_from_spec(s); s.loader.exec_module(F)
FS = F.FS; BP = butter(2, [.5, 40], "band", fs=FS, output="sos")

def flat_run_s(x, fs):
    z = np.r_[False, np.diff(x) == 0, False]; d = np.diff(z.astype(int)); a, b = np.where(d == 1)[0], np.where(d == -1)[0]
    return ((b - a).max() + 1) / fs if len(a) else 0.0

def stats(x, flat_s):
    k = F.rpeaks(x); o = dict(flat_s=flat_s, n_beats=len(k), hr=np.nan, tcorr=np.nan)
    if len(k) >= 2: o["hr"] = 60 / (np.median(np.diff(k)) / FS)
    if len(k) >= 4:
        f = sosfiltfilt(BP, x); rr = np.median(np.diff(k)) / FS; a, b = int(.34 * FS), int(min(.6, .75 * rr) * FS)
        k = k[(k > a) & (k < len(x) - b)]
        if len(k) >= 4:
            B = np.array([f[i - a:i + b] for i in k]); t = np.median(B, 0)
            o["tcorr"] = float(np.median([np.corrcoef(q, t)[0, 1] for q in B]))
    return o

def comp(d, c=None):
    d = d.copy(); d["F"] = d.flat_s <= 1.0; d["H"] = (d.n_beats >= 4) & d.hr.between(30, 180)
    if c is not None: d["C"] = d.tcorr >= c; d["clean"] = d.F & d.H & d.C
    return d

# ---- PTB-XL folds 1-8 (set) ----
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
p = pd.read_csv(X / "ptbxl_database.csv"); p = p[p.strat_fold <= 8].reset_index(drop=True)
NF = ["baseline_drift", "static_noise", "burst_noise", "electrodes_problems"]; p["flagged"] = p[NF].notna().any(axis=1)
rows = []
for i, fn in enumerate(p.filename_hr):
    x = wfdb.rdsamp(str(X / fn), channels=[0])[0][:, 0]
    rows.append(stats(x, flat_run_s(x, FS)))
    if i % 2000 == 0: print("ptbxl", i, flush=True)
P = pd.concat([p[["ecg_id", "strat_fold", "flagged"] + NF], pd.DataFrame(rows)], axis=1); P = comp(P)
u = P[~P.flagged & P.F & P.H & P.tcorr.notna()]
c = float(np.floor(np.percentile(u.tcorr, 1) * 100) / 100)
P = comp(P, c)

# ---- CODE-15% parts 0-2 (check) ----
rng = np.random.default_rng(20261205); C = []
for k in (0, 1, 2):
    with h5py.File(R / f"data/raw/code15/part{k}/exams_part{k}.hdf5", "r") as h:
        ids = h["exam_id"][:]; T = h["tracings"]
        cand = np.where(ids > 0)[0]; pick = np.sort(rng.choice(cand, size=min(len(cand), NC // 3 * 3), replace=False))
        for j in pick:
            a = T[j]; nz = np.where(np.abs(a).sum(1) > 0)[0]
            if len(nz) < 4000: continue  # not full-length (prereg uses full-length records only)
            x4 = a[nz[0]:nz[-1] + 1, 0].astype(float)[:4000]
            x = resample_poly(x4, 5, 4)
            C.append(dict(part=k, exam_id=int(ids[j]), **stats(x, flat_run_s(x4, 400))))
            if len(C) >= NC: break
    print("code15 part", k, "full-length sampled so far", len(C), flush=True)
    if len(C) >= NC: break
Cd = comp(pd.DataFrame(C), c)

def rate(d, col): return f"{100 * d[col].mean():.2f}% (n {len(d)})"
L = [f"Clean-window thresholds, PTB-XL folds 1-8 (set) and CODE-15% (check). Seed 20261205.",
     f"Fixed components: F flat run <= 1.0 s; H >= 4 beats and HR 30-180 bpm; W (|raw| <= 2e8) not applicable outside SCG-RHC raw patch.",
     f"SET: c = {c:.2f}  (1st percentile of median beat-template correlation, rounded down, among unflagged PTB-XL folds 1-8 passing F and H; n {len(u)})",
     "", "PTB-XL folds 1-8, lead I:"]
for lab, d in (("unflagged", P[~P.flagged]), ("any noise flag", P[P.flagged])) + tuple((f"  {f}", P[P[f].notna()]) for f in NF):
    L.append(f"  {lab:22s} F {rate(d, 'F')} | H {rate(d, 'H')} | C {rate(d, 'C')} | all clean {rate(d, 'clean')}")
L += ["", f"CODE-15% full-length sample (parts {sorted(Cd.part.unique().tolist())}), lead I:",
      f"  all                    F {rate(Cd, 'F')} | H {rate(Cd, 'H')} | C {rate(Cd, 'C')} | all clean {rate(Cd, 'clean')}",
      "", "Statistic distributions (median, 1st, 5th percentile of beat-template correlation):"]
for lab, d in (("PTB-XL unflagged", P[~P.flagged]), ("PTB-XL flagged", P[P.flagged]), ("CODE-15%", Cd)):
    t = d.tcorr.dropna(); L.append(f"  {lab:18s} {t.median():.3f} {t.quantile(.01):.3f} {t.quantile(.05):.3f} (n {len(t)})")
print("\n".join(L)); (R / "results/prereg_clean_thresholds.txt").write_text("\n".join(L) + "\n")
P.to_csv(R / "results/prereg_clean_thresholds_ptbxl.csv", index=False); Cd.to_csv(R / "results/prereg_clean_thresholds_code15.csv", index=False)
json.dump(dict(c=c, flat_max_s=1.0, hr_min=30, hr_max=180, min_beats=4, wrap_abs=2e8, seed=20261205), open(R / "results/prereg_clean_thresholds.json", "w"), indent=1)
