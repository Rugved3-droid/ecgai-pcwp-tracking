"""Blinded rhythm over-read packet (plan section 6; section 7 step 7). Makes strips only: no clean-window check, no
polarity rule, no feature, no model output, no pressure value is computed or shown.

Version 2 (2026-12-05, prereg/deviations.md item 6; replaces the 1-strip-per-state packet of commit 1e44d1f).
Strips: three 10-s strips per state for each of the 24 candidate two-state pairs (plan 1.1), i.e. 144 strips:
  start = the first, end = the last 10-s window of the +/-60 s analysis window (plan 2.1) lying entirely inside the
  recording; middle = [wedge - 5 s, wedge + 5 s). Only TRM255 baseline (wedge at 32 s) is clipped: start [2, 12).
  Wedge timestamps: t_bl / t_vi in results/scg_vasodilator_pairs.csv (Phase 0, from the annotation files).
  Rows: the patch ECG, then every Mac-Lab ECG lead in the processed record (I, II, III, aVR, V1-V6 where present),
  shown as stored (no polarity change).
  Display: 25 mm/s, 10 mm/mV (units from the WFDB header), 1-mV x 200-ms calibration pulse on every row, 1/5-mm grid.
  Display filter only: 0.5 Hz order-2 zero-phase high-pass (removes baseline offset); no low-pass, so pacing spikes are
  not smoothed. Each row is centred on its median.
Blinding: file name = random 4-digit strip ID (seed 20261208); the image shows only the strip ID, lead names, scale and filter.
  Record, state, time and pressures are not shown. The key goes to overread/KEY_*.csv.
Reader 2: a random 20% of PAIRS (round(0.2 x 24) = 5 pairs; all 6 strips of each, 30 strips), seed 20261206,
  drawn here before reader 1 starts. Strip IDs are shuffled independently of the reader-2 sample.
Usage: .venv/Scripts/python -I src/overread_packet.py <project root>
Writes data/derived/overread/{reader1,reader2}/*.png and overread/{labels_reader1.csv, labels_reader2.csv,
  packet_manifest.csv, README.md, KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv}.
"""
import sys, hashlib
from pathlib import Path
import numpy as np, pandas as pd, wfdb
from scipy.signal import butter, sosfiltfilt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc/processed_data"
OUTI = R / "data/derived/overread"; OUTL = R / "overread"
for d in (OUTI / "reader1", OUTI / "reader2", OUTL): d.mkdir(parents=True, exist_ok=False if d != OUTL else True)
PAIRS = ["TRM152-RHC1", "TRM158-RHC2", "TRM163-RHC1", "TRM164-RHC1", "TRM198-RHC1", "TRM248-RHC1", "TRM254-RHC1",
         "TRM255-RHC1", "TRM268-RHC1", "TRM278-RHC1", "TRM166-RHC1", "TRM172-RHC1", "TRM181-RHC1", "TRM215-RHC1",
         "TRM234-RHC1", "TRM243-RHC1", "TRM267-RHC1", "TRM272-RHC1", "TRM273-RHC1", "TRM274-RHC1", "TRM276-RHC1",
         "TRM279-RHC1", "TRM203-RHC1", "TRM253-RHC1"]  # plan 1.1, n = 24
assert len(set(PAIRS)) == 24
ORDER = [("patch_ECG", "Patch"), ("ECG_lead_I", "I"), ("ECG_lead_II", "II"), ("ECG_lead_III", "III"), ("aVR", "aVR")] + \
        [(f"ECG_lead_V{k}", f"V{k}") for k in range(1, 7)]
FS = 500; HP = butter(2, .5, "high", fs=FS, output="sos"); PAD = 5.0
P = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")

def windows(t, dur):
    g = [t - 60 + 10 * k for k in range(12) if t - 60 + 10 * k >= 0 and t - 50 + 10 * k <= dur]
    assert g and t - 5 >= 0 and t + 5 <= dur, (t, dur)
    return {"start": g[0], "middle": t - 5.0, "end": g[-1]}

def strip(rec, a):
    h = wfdb.rdheader(str(S / rec)); dur = h.sig_len / FS
    b = a + 10.0; assert 0 <= a and b <= dur, (rec, a, dur)
    s0, s1 = int(max(0, a - PAD) * FS), int(min(dur, b + PAD) * FS)
    x, f = wfdb.rdsamp(str(S / rec), sampfrom=s0, sampto=s1); names = f["sig_name"]
    rows = []
    for ch, lab in ORDER:
        if ch not in names: continue
        assert f["units"][names.index(ch)] == "mV", (rec, ch, f["units"][names.index(ch)])
        y = x[:, names.index(ch)].astype(float); bad = ~np.isfinite(y); y[bad] = 0.0
        y = sosfiltfilt(HP, y); y[bad] = np.nan
        y = y[int(a * FS) - s0:int(a * FS) - s0 + 10 * FS]; y = y - np.nanmedian(y) if np.isfinite(y).any() else y
        rows.append((lab, y))
    return rows, a, b

def draw(rows, sid, path):
    L, W, RS, TOP, BOT = 22.0, 250.0, 25.0, 14.0, 10.0  # mm
    H = TOP + RS * len(rows) + BOT; Wt = L + W + 6
    fig = plt.figure(figsize=(Wt / 25.4, H / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, Wt); ax.set_ylim(0, H); ax.axis("off")
    for v in np.arange(0, W + .01, 1.0):
        ax.plot([L + v, L + v], [BOT - 2, H - TOP + 2], color="#f4c6c6" if v % 5 else "#e08a8a", lw=.25 if v % 5 else .6, zorder=0)
    for v in np.arange(BOT - 2, H - TOP + 2.01, 1.0):
        ax.plot([L, L + W], [v, v], color="#f4c6c6" if round(v - BOT + 2) % 5 else "#e08a8a", lw=.25 if round(v - BOT + 2) % 5 else .6, zorder=0)
    for k, (lab, y) in enumerate(rows):
        base = H - TOP - RS * (k + .5)
        ax.plot([L - 12, L - 9, L - 9, L - 4, L - 4, L - 1], [base, base, base + 10, base + 10, base, base], color="k", lw=.8)
        ax.text(L - 21, base + 2, lab, fontsize=9, va="bottom")
        ax.plot(L + np.arange(len(y)) / FS * 25.0, base + y * 10.0, color="k", lw=.6)
    ax.text(L, H - 6, f"Strip {sid}", fontsize=12, weight="bold", va="center")
    ax.text(L + W, H - 6, "25 mm/s   10 mm/mV   cal 1 mV x 200 ms", fontsize=8, ha="right", va="center")
    ax.text(L, 3.5, "10 s.  Display filter: 0.5 Hz high-pass only (no low-pass).  Leads as stored; patch polarity not changed.", fontsize=7, va="center")
    fig.savefig(path, dpi=200, metadata={"Software": None}); plt.close(fig)

rng = np.random.default_rng(20261208); items = []
for rec in PAIRS:
    dur = wfdb.rdheader(str(S / rec)).sig_len / FS
    for st in ("baseline", "on-drug"):
        t = float(P.loc[rec, "t_bl" if st == "baseline" else "t_vi"])
        for pos, a in windows(t, dur).items(): items.append((rec, st, t, pos, a))
assert len(items) == 144
ids = [f"S{v:04d}" for v in rng.choice(np.arange(1000, 10000), len(items), replace=False)]
key, man = [], []
for (rec, st, t, pos, a0), sid in zip(items, ids):
    rows, a, b = strip(rec, a0); p = OUTI / "reader1" / f"{sid}.png"; draw(rows, sid, p)
    key.append(dict(strip_id=sid, record=rec, state=st, position=pos, wedge_s=t, window_start_s=a, window_end_s=b, leads=" ".join(l for l, _ in rows),
                    rows_all_nan=" ".join(l for l, y in rows if not np.isfinite(y).any())))
    man.append(dict(strip_id=sid, sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
K = pd.DataFrame(key).sort_values("strip_id"); M = pd.DataFrame(man).sort_values("strip_id")
r2p = sorted(np.random.default_rng(20261206).choice(sorted(PAIRS), int(round(.2 * len(PAIRS))), replace=False))
r2 = sorted(K.strip_id[K.record.isin(r2p)]); assert len(r2) == 6 * len(r2p)
K["in_reader2"] = K.strip_id.isin(r2); M["in_reader2"] = M.strip_id.isin(r2)
for sid in r2: (OUTI / "reader2" / f"{sid}.png").write_bytes((OUTI / "reader1" / f"{sid}.png").read_bytes())
K.to_csv(OUTL / "KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv", index=False)
M.to_csv(OUTL / "packet_manifest.csv", index=False)
for n, sel in (("labels_reader1.csv", sorted(ids)), ("labels_reader2.csv", r2)):
    pd.DataFrame(dict(strip_id=sel, rhythm="", other_text="", comment="")).to_csv(OUTL / n, index=False)
print(f"strips {len(ids)} (records {len(PAIRS)} x 2 states x 3); reader2 {len(r2)} strips ({len(r2p)} pairs); images in {OUTI}")
