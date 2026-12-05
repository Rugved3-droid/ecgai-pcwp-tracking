"""Handcrafted single-lead features from a median beat (500 Hz). Polarity-agnostic QRS detection.

features(x)                    -> method v1 (Phase 0b fix; default once set_v1() has been called)
features(x, qrs="v0", qt="v0") -> the original Phase 0b method, kept to reproduce the 'before' numbers

QRS boundaries (both versions: walk outward from the steepest QRS point on |d/dt| of the 40 Hz low-passed median beat
until a sustained run of samples is below a threshold):
  v0: threshold = 12% of the peak slope; sustained 9 samples (18 ms).
  v1: threshold = floor + QF * (peak - floor), floor = 20th percentile of |slope| over the whole beat window (the
      isoelectric slope level, so the threshold is referenced to noise rather than to the peak alone); sustained QS samples.
T end:
  v0: tangent at the steepest post-peak T slope crossing the pre-QRS baseline.
  v1 with QT="thr": first point after the steepest post-peak T slope where the slope falls below TF * that slope;
     with QT="tangent": as v0.
QF, QS, QT, TF are chosen on PTB-XL folds 1-8 only (src/phase0b_features_dev.py) against Glasgow (Uni-G) lead-I values.
"""
import numpy as np
from scipy.signal import butter, sosfiltfilt, find_peaks
FS = 500
V1 = dict(QF=None, QS=None, QT=None, TF=None)

def set_v1(QF, QS, QT, TF):
    V1.update(QF=QF, QS=QS, QT=QT, TF=TF)

def rpeaks(x):
    v = np.abs(sosfiltfilt(butter(3, [5, 25], "band", fs=FS, output="sos"), x)); v = np.convolve(v, np.ones(40) / 40, "same")
    k, _ = find_peaks(v, height=.35 * np.percentile(v, 98), distance=140); return k

def median_beat(x):
    """Returns (median beat m, fiducial index a, rr seconds, aligned beats A) or None."""
    f = sosfiltfilt(butter(2, [.5, 40], "band", fs=FS, output="sos"), x); k = rpeaks(x)
    rr = np.median(np.diff(k)) / FS; a, b = int(.34 * FS), int(min(.6, .75 * rr) * FS)
    k = k[(k > a) & (k < len(x) - b)]
    if len(k) < 4: return None
    B = np.array([f[i - a:i + b] for i in k]); t = np.median(B, 0)
    r = np.array([np.corrcoef(q, t)[0, 1] for q in B]); B = B[r > .85]
    if len(B) < 3: return None
    A = []
    for q in B:  # realign beats to the template (+-20 ms) before taking the median
        s = max(range(-10, 11), key=lambda s: np.dot(np.roll(q, s)[20:-20], t[20:-20])); A.append(np.roll(q, s))
    return np.median(A, 0), a, rr, A

def qrs_bounds(d, a, method):
    pk = np.max(d[a - 50:a + 50]); c = a - 50 + int(np.argmax(d[a - 50:a + 50]))
    if method == "v0":
        thr, w = .12 * pk, 9
    else:
        fl = np.percentile(d, 20); thr, w = fl + V1["QF"] * (pk - fl), V1["QS"]
    i = c
    while i > a - 90 and d[max(0, i - w + 1):i + 1].max() > thr: i -= 1
    j = c
    while j < a + 100 and d[j:j + w].max() > thr: j += 1
    return i, j

def t_end(m, off, base, method):
    s0 = off + 40; seg = m[s0:] - base
    if len(seg) <= 60: return np.nan
    z = np.convolve(seg, np.ones(11) / 11, "same"); tp = int(np.argmax(np.abs(z[:-30]))); sg = np.sign(z[tp]); g = -sg * np.gradient(z)[tp:]
    if len(g) <= 15: return np.nan
    q = int(np.argmax(g[:min(len(g), 80)]))
    if g[q] <= 0: return np.nan
    if method in ("v0", "tangent"):
        return s0 + tp + q + (sg * z[tp + q]) / g[q]
    below = np.flatnonzero(g[q:len(g) - 5] < V1["TF"] * g[q])
    return s0 + tp + q + below[0] if len(below) else np.nan

def features(x, qrs="v1", qt="v1"):
    """x: 1-D lead. Returns dict (NaN where not measurable): hr, pr, qrs, qt, qtc_f, p_dur, p_amp, qrs_ptp."""
    o = dict.fromkeys(("hr", "pr", "qrs", "qt", "qtc_f", "p_dur", "p_amp", "qrs_ptp"), np.nan); x = np.asarray(x, float)
    k = rpeaks(x)
    if len(k) < 5: return o
    o["hr"] = 60 / (np.median(np.diff(k)) / FS)
    mb = median_beat(x)
    if mb is None: return o
    m, a, rr, A = mb
    d = np.abs(np.gradient(sosfiltfilt(butter(2, 40, fs=FS, output="sos"), m)))
    on, off = qrs_bounds(d, a, qrs)
    o["qrs"] = (off - on) * 1000 / FS; base = np.median(m[on - 12:on - 2]) if on > 14 else np.nan; o["qrs_ptp"] = np.ptp(m[on:off + 1])
    te = t_end(m, off, base, "v0" if qt == "v0" else V1["QT"])
    if te == te and 220 < (te - on) * 1000 / FS < 650: o["qt"] = (te - on) * 1000 / FS; o["qtc_f"] = o["qt"] / rr ** (1 / 3)
    # P wave: search 60-260 ms before QRS onset (unchanged between v0 and v1; depends on the QRS onset)
    w0 = max(5, on - 130); w = m[w0:on - 12]
    if len(w) > 40:
        l = np.linspace(w[:6].mean(), w[-6:].mean(), len(w)); p = np.convolve(w - l, np.ones(9) / 9, "same"); i = int(np.argmax(np.abs(p))); amp = p[i]
        sd = np.std(np.array(A)[:, w0:on - 12] - w, axis=0).mean() / np.sqrt(len(A))
        if 8 < i < len(p) - 8 and abs(amp) > 4 * sd:
            h = np.abs(p) > .2 * abs(amp); u = i
            while u > 0 and h[u]: u -= 1
            v = i
            while v < len(p) - 1 and h[v]: v += 1
            o.update(p_amp=amp, p_dur=(v - u) * 1000 / FS, pr=(on - (w0 + u)) * 1000 / FS)
    return o
