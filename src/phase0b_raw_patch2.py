"""Phase 0b step 5 follow-up: second alignment of raw patch files whose ECG-envelope alignment failed (|r| < 0.9 in
results/phase0b_raw_patch.csv). Aligns on the patch barometric pressure instead (raw B_pres at 20 Hz vs processed
patch_Pre averaged to 20 Hz; both detrended by a 60-s moving median), then reports ECG r and in-span invalid samples /
gaps at that offset. No model; patch and pressure signals only.
Usage: .venv/Scripts/python -I src/phase0b_raw_patch2.py <project root>
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, wfdb, scipy.io as sio
from scipy.signal import butter, sosfiltfilt, fftconvolve
from scipy.ndimage import median_filter
warnings.filterwarnings("ignore", category=RuntimeWarning)

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc"
prev = pd.read_csv(R / "results/phase0b_raw_patch.csv"); todo = prev[prev.r_ecg_overlap.abs() < .9].id.tolist()
sos = butter(2, [5, 25], "band", fs=500, output="sos"); rows = []
z = lambda x: (x - np.nanmean(x)) / (np.nanstd(x) + 1e-12)
for i in todo:
    d = sio.loadmat(S / "raw_data/wearable_patch" / f"{i.replace('-', '.')}.mat", squeeze_me=True, struct_as_record=False)["data"]
    rec = wfdb.rdrecord(str(S / "processed_data" / i), channel_names=["patch_ECG", "patch_Pre"]); pe, pp = rec.p_signal[:, 0], rec.p_signal[:, 1]
    bt = d.B_time.astype(float); bp = d.B_pres.astype(float)
    g20 = np.arange(bt[0], bt[-1], .05); b20 = np.interp(g20, bt, bp)
    p20 = pp[:len(pp) // 25 * 25].reshape(-1, 25).mean(1)
    hp = lambda x: x - median_filter(x, 1201, mode="nearest")
    A, B = z(hp(b20)), z(hp(p20))
    o = dict(id=i, first_r=prev.set_index("id").r_ecg_overlap[i])
    if len(A) < len(B) or np.nanstd(pp) == 0:
        o["err"] = "raw baro shorter than processed or processed patch_Pre flat"; rows.append(o); print(o, flush=True); continue
    xc = fftconvolve(A, B[::-1], "valid") / len(B); k = int(np.argmax(xc)); t0 = g20[k]
    e = d.E_data.astype(float); t = d.E_time.astype(float); bad = np.abs(e) > 2e8; e[bad] = 0
    g = np.arange(t0, t0 + len(pe) / 500, 1 / 500)[:len(pe)]; er = np.interp(g, t, e)
    best = (0, 0)
    for s in range(-500, 501, 5):  # +-1 s refinement at 500 Hz
        a = np.roll(er, s)
        rr = np.corrcoef(sosfiltfilt(sos, a[600:-600]), sosfiltfilt(sos, np.nan_to_num(pe))[600:-600])[0, 1]
        if abs(rr) > abs(best[0]): best = (rr, s)
    t0 -= best[1] / 500; inside = (t >= t0) & (t < t0 + len(pe) / 500); gaps = np.diff(t[inside])
    o |= dict(baro_xcorr_peak=round(float(xc[k]), 3), processed_start_in_raw_s=round(t0 - t[0], 2), r_ecg_overlap=round(float(best[0]), 4),
              raw_invalid_pct_in_span=round(100 * float(bad[inside].mean()), 3) if inside.any() else np.nan,
              raw_gaps_gt_0p1s_in_span=int((gaps > .1).sum()), raw_longest_gap_in_span_s=round(float(gaps.max()), 3) if len(gaps) else np.nan,
              processed_patch_ecg_sd=round(float(np.nanstd(pe)), 4))
    rows.append(o); print(o, flush=True)
T = pd.DataFrame(rows); T.to_csv(R / "results/phase0b_raw_patch2.csv", index=False)
print(f"\nre-aligned {len(T)}; |r| >= 0.9 after baro alignment: {(T.r_ecg_overlap.abs() >= .9).sum()}; still < 0.9: {list(T.id[T.r_ecg_overlap.abs() < .9])}")
