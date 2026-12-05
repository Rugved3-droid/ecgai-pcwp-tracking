"""Phase 0b step 5: raw vs processed, all 26 vasodilator records. Pressure and patch signals only; no model.

Mac-Lab (raw_data/macLabData/*.txt: headerless whitespace text, no time column; '-' read as missing):
  For each candidate raw rate (240 Hz, and rows / processed duration), 2-s medians of every raw column are compared with
  2-s medians of processed RHC_pressure at EVERY offset with >= 120 s overlap. The best (rate, column, offset) is kept.
  Reported: rows, columns, raw duration at that rate, offset, r, and coverage of the baseline-wedge -> on-drug-wedge
  interval (processed time) by valid raw pressure vs valid processed pressure.
Patch (raw_data/wearable_patch/*.mat: MATLAB v5 struct 'data', read with scipy.io.loadmat; no code is executed):
  ECG rate from E_time, raw span vs processed span, offset of processed patch_ECG within raw (QRS-energy envelope
  cross-correlation at 10 Hz, refined at 500 Hz), r over the overlap, invalid samples (|value| > 2e8; processed = raw x 1e-6) and time gaps
  > 0.1 s inside the processed span, raw ECG time outside the processed span.
Writes results/phase0b_raw_maclab.csv, results/phase0b_raw_patch.csv, results/phase0b_raw.txt.
Usage: .venv/Scripts/python -I src/phase0b_raw.py <project root>
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, wfdb, scipy.io as sio
from scipy.signal import butter, sosfiltfilt, fftconvolve
warnings.filterwarnings("ignore", category=RuntimeWarning)

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc"
W = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")
BIN, MINOV = 2.0, 60  # 2-s bins, >= 60 bins (120 s) overlap
out_m, out_p, log = [], [], []
def P(*a):
    s = " ".join(str(x) for x in a); log.append(s); print(s, flush=True)
def bins(x, fs):
    k = int(len(x) // (BIN * fs)); n = int(round(BIN * fs))
    idx = (np.arange(k)[:, None] * BIN * fs + np.arange(n)[None]).astype(int)
    return np.nanmedian(x[np.clip(idx, 0, len(x) - 1)], 1)
def badp(s): return ~np.isfinite(s) | (np.abs(s) > 1000) | (s < -5)

def best_offset(q, md):
    """offset o (bins): raw bin j aligns with processed bin j + o. Returns (r, o)."""
    best = (-2, None)
    for o in range(-(len(q) - MINOV), len(md) - MINOV + 1):
        a0, a1 = max(0, -o), min(len(q), len(md) - o)
        if a1 - a0 < MINOV: continue
        x, y = q[a0:a1], md[a0 + o:a1 + o]; u = np.isfinite(x) & np.isfinite(y)
        if u.sum() < MINOV or np.std(x[u]) == 0 or np.std(y[u]) == 0: continue
        r = np.corrcoef(x[u], y[u])[0, 1]
        if r > best[0]: best = (r, o)
    return best

for i, r in W.iterrows():
    stem = i.replace("-", ".")
    h = wfdb.rdheader(str(S / "processed_data" / i)); dur = h.sig_len / 500
    pr = wfdb.rdrecord(str(S / "processed_data" / i), channel_names=["RHC_pressure"]).p_signal[:, 0]
    prc = np.where(badp(pr), np.nan, pr); md = bins(prc, 500)
    # ---- Mac-Lab
    f = S / "raw_data/macLabData" / f"{stem}_macLabData.txt"; o = dict(id=i, drug=r.drug, dur_processed_s=round(dur, 1))
    a = pd.read_csv(f, sep=r"\s+", header=None, engine="c", na_values=["-"], dtype="float32").values if f.exists() else None
    if a is None:
        o["err"] = "raw file missing"
    else:
        n = len(a); o |= dict(rows=n, cols=a.shape[1], rows_per_processed_s=round(n / dur, 2))
        best = (-2, None, None, None)
        for fs in sorted({240.0, round(n / dur, 3)}):
            for c in range(a.shape[1]):
                x = a[:, c].astype(float); x[badp(x)] = np.nan
                if np.isfinite(x).sum() < 1000: continue
                rr, off = best_offset(bins(x, fs), md)
                if off is not None and rr > best[0]: best = (rr, c, off, fs)
        rr, c, off, fs = best
        if c is None:
            o["err"] = "no pressure-like raw column"
        else:
            x = a[:, c].astype(float); t_raw = np.arange(n) / fs + off * BIN  # raw sample times on the processed clock
            o |= dict(raw_fs_used=fs, raw_dur_s=round(n / fs, 1), pressure_col=c, offset_s=off * BIN, r_2s=round(rr, 4),
                      raw_starts_before_processed_s=round(max(0, -off * BIN), 1), raw_ends_after_processed_s=round(max(0, t_raw[-1] - dur), 1))
            if np.isfinite(r.t_bl) and np.isfinite(r.t_vi):
                m = (t_raw >= r.t_bl) & (t_raw < r.t_vi); L = (r.t_vi - r.t_bl) * fs
                o["raw_valid_bl_vi_pct"] = round(100 * float((~badp(x[m])).sum() / L), 2)
                seg = pr[int(r.t_bl * 500):int(r.t_vi * 500)]; o["processed_valid_bl_vi_pct"] = round(100 * float((~badp(seg)).mean()), 2)
    out_m.append(o); P("MACLAB", o)
    # ---- patch
    f = S / "raw_data/wearable_patch" / f"{stem}.mat"; o = dict(id=i)
    if not f.exists():
        o["err"] = "raw file missing"; out_p.append(o); P("PATCH", o); continue
    d = sio.loadmat(f, squeeze_me=True, struct_as_record=False)["data"]
    e = d.E_data.astype(float); t = d.E_time.astype(float); bad = np.abs(e) > 2e8  # processed patch_ECG = raw * 1e-6; |raw| > 2e8 is outside any processed value (wraps/saturation)
    pe = wfdb.rdrecord(str(S / "processed_data" / i), channel_names=["patch_ECG"]).p_signal[:, 0]
    e[bad] = 0; g = np.arange(t[0], t[-1], 1 / 500); er = np.interp(g, t, e)
    sos = butter(2, [5, 25], "band", fs=500, output="sos")
    def env(x):
        y = np.abs(np.diff(sosfiltfilt(sos, np.nan_to_num(x)), prepend=0)); y = y[:len(y) // 50 * 50].reshape(-1, 50).mean(1)
        return (y - y.mean()) / (y.std() + 1e-12)
    E1, E2 = env(er), env(pe)
    if len(E1) < len(E2):
        o["err"] = "raw ECG shorter than processed"; out_p.append(o); P("PATCH", o); continue
    off = int(np.argmax(fftconvolve(E1, E2[::-1], "valid"))) * 50; best = (0, off)
    pf = sosfiltfilt(sos, np.nan_to_num(pe))
    for s in range(-100, 101, 2):
        a0 = off + s
        if a0 < 0 or a0 + len(pe) > len(er): continue
        rr = np.corrcoef(sosfiltfilt(sos, er[a0:a0 + len(pe)]), pf)[0, 1]
        if abs(rr) > abs(best[0]): best = (rr, a0)
    a0 = best[1]; t0 = t[0] + a0 / 500; inside = (t >= t0) & (t < t0 + len(pe) / 500); gaps = np.diff(t[inside])
    o |= dict(ecg_fs_raw=round(1 / np.median(np.diff(t)), 1), raw_ecg_span_s=round(t[-1] - t[0], 1), processed_span_s=round(len(pe) / 500, 1),
              processed_start_in_raw_s=round(t0 - t[0], 2), r_ecg_overlap=round(float(best[0]), 4),
              raw_invalid_pct_overall=round(100 * float(bad.mean()), 3), raw_invalid_pct_in_span=round(100 * float(bad[inside].mean()), 3),
              raw_gaps_gt_0p1s_in_span=int((gaps > .1).sum()), raw_longest_gap_in_span_s=round(float(gaps.max()), 3) if len(gaps) else np.nan,
              raw_ecg_outside_span_s=round(float((t[-1] - t[0]) - len(pe) / 500), 1),
              acc_fs_raw=round(1 / np.median(np.diff(d.A_time)), 1), baro_fs_raw=round(1 / np.median(np.diff(d.B_time)), 1),
              processed_patch_nan_pct=round(100 * float(np.isnan(pe).mean()), 3), fields=",".join(d._fieldnames))
    out_p.append(o); P("PATCH", o)

M = pd.DataFrame(out_m); Pt = pd.DataFrame(out_p)
M.to_csv(R / "results/phase0b_raw_maclab.csv", index=False); Pt.to_csv(R / "results/phase0b_raw_patch.csv", index=False)
P("\nSUMMARY")
mm = M[M.r_2s.notna()] if "r_2s" in M else M.iloc[:0]
P(f"Mac-Lab: {len(M)} records; matched to processed pressure: {len(mm)}; r_2s >= 0.99: {(mm.r_2s >= .99).sum()}; offset 0: {(mm.offset_s == 0).sum()}; "
  f"raw at 240 Hz: {(mm.raw_fs_used == 240).sum()}")
odd = mm[(mm.r_2s < .99) | (mm.offset_s != 0) | (mm.raw_fs_used != 240)]
P("  not identical:", odd[["id", "raw_fs_used", "raw_dur_s", "dur_processed_s", "offset_s", "r_2s"]].to_string(index=False) if len(odd) else "none")
dv = (mm.raw_valid_bl_vi_pct - mm.processed_valid_bl_vi_pct)
P(f"  raw minus processed valid-pressure share of the baseline->drug interval (points): median {dv.median():.2f}; records where raw adds > 1 point: "
  f"{list(mm.id[dv > 1])}; where raw has less by > 1 point: {list(mm.id[dv < -1])}")
P("  unmatched:", list(M.id[~M.id.isin(mm.id)]))
pp = Pt[Pt.r_ecg_overlap.notna()] if "r_ecg_overlap" in Pt else Pt.iloc[:0]
if len(pp):
    P(f"Patch: {len(Pt)} records, aligned {len(pp)}; ECG fs median {pp.ecg_fs_raw.median()}; |r| overlap median {pp.r_ecg_overlap.abs().median():.3f}, "
      f"min {pp.r_ecg_overlap.abs().min():.3f} ({pp.id[pp.r_ecg_overlap.abs().idxmin()]}); raw ECG outside processed span median {pp.raw_ecg_outside_span_s.median():.0f} s; "
      f"records with gaps > 0.1 s in span: {(pp.raw_gaps_gt_0p1s_in_span > 0).sum()}; invalid samples in span median {pp.raw_invalid_pct_in_span.median():.3f}%")
P("  not aligned / missing:", list(Pt.id[~Pt.id.isin(pp.id)]))
(R / "results/phase0b_raw.txt").write_text("\n".join(log) + "\n", encoding="utf8")
