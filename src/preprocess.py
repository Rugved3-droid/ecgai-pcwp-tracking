"""Shared ECG preprocessing (Phase 1 step 1). Teacher input contract (RHCNet): (5000, 12), 10 s at 500 Hz,
lead order I, II, III, aVR, aVL, aVF, V1-V6, normalized per ECG by the mean and SD over all samples and leads jointly.

Variants: "raw" (no filter; the pipeline that reproduced the published RHCNet example in Phase 0, used as primary)
and "bp" (0.5-40 Hz zero-phase Butterworth, order 2, applied per lead before normalization).
"""
import numpy as np
from scipy.signal import butter, sosfiltfilt, resample_poly

FS = 500; N = 5000
LEADS = ["I", "II", "III", "AVR", "AVL", "AVF", "V1", "V2", "V3", "V4", "V5", "V6"]
_BP = butter(2, [.5, 40], "band", fs=FS, output="sos")

def check_leads(names):
    """True if the lead names match RHCNet's order (case-insensitive)."""
    return [n.upper() for n in names] == LEADS

def einthoven_r(x):
    """Correlation of lead III with II - I (a lead-order / sign check). x: (n, 12)."""
    return float(np.corrcoef(x[:, 2], x[:, 1] - x[:, 0])[0, 1])

def code15_to_500(a):
    """CODE-15% tracing (4096, 12) at 400 Hz, zero-padded at both ends -> (5000, 12) at 500 Hz, or None if the
    non-zero span is shorter than 10 s (4000 samples). Takes the first 4000 non-padded samples."""
    nz = np.where(np.abs(a).sum(1) > 0)[0]
    if len(nz) == 0 or nz[-1] - nz[0] + 1 < 4000: return None
    x = np.asarray(a[nz[0]:nz[0] + 4000], dtype=np.float64)
    return resample_poly(x, 5, 4, axis=0)[:N]

def variant(x, kind):
    x = np.asarray(x, dtype=np.float64)
    if kind == "raw": return x
    if kind == "bp": return sosfiltfilt(_BP, x, axis=0)
    raise ValueError(kind)

def normalize(x):
    """Per-ECG mean/SD over ALL samples and leads jointly, as RHCNet does (same as src/teacher.py normalize)."""
    x = np.asarray(x, dtype=np.float64)
    return ((x - x.mean()) / x.std()).astype(np.float32)
