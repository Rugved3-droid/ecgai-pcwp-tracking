"""Sensitivity threshold for the clean-window rule (prereg 2.2), added 2026-12-05 AFTER seeing the PTB-XL/CODE-15% output of
src/prereg_clean_thresholds.py and BEFORE any SCG-RHC data were read for this purpose.
c_sens = 5th percentile of the median beat-template correlation among unflagged PTB-XL folds 1-8 ECGs passing F and H
(the same set used for the primary c), rounded down to 0.01. Reads only the per-ECG CSVs written by that script.
Usage: .venv/Scripts/python -I src/prereg_clean_thresholds_sens.py <project root>
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd

R = Path(sys.argv[1]); P = pd.read_csv(R / "results/prereg_clean_thresholds_ptbxl.csv"); C = pd.read_csv(R / "results/prereg_clean_thresholds_code15.csv")
u = P[~P.flagged & P.F & P.H & P.tcorr.notna()]
c1, c5 = (float(np.floor(np.percentile(u.tcorr, q) * 100) / 100) for q in (1, 5))
L = [f"set: n {len(u)}; primary c (1st pct) = {c1:.2f}; sensitivity c (5th pct) = {c5:.2f} (unrounded {np.percentile(u.tcorr, 5):.4f})",
     "all-component pass rate at primary / sensitivity c:"]
for lab, d in (("PTB-XL folds 1-8 unflagged", P[~P.flagged]), ("PTB-XL folds 1-8 any noise flag", P[P.flagged]), ("CODE-15% full-length sample", C)):
    L.append(f"  {lab}: {100 * (d.F & d.H & (d.tcorr >= c1)).mean():.2f}% / {100 * (d.F & d.H & (d.tcorr >= c5)).mean():.2f}% (n {len(d)})")
L.append(f"flat check (F) failures: PTB-XL {int((~P.F).sum())} of {len(P)}; CODE-15% {int((~C.F).sum())} of {len(C)}")
print("\n".join(L)); (R / "results/prereg_clean_thresholds_sens.txt").write_text("\n".join(L) + "\n")
j = json.loads((R / "results/prereg_clean_thresholds.json").read_text()); j["c_sensitivity"] = c5
(R / "results/prereg_clean_thresholds.json").write_text(json.dumps(j, indent=1))
