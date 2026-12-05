"""Plan 2.3 patch polarity (deviations item 10 C2), before any model output on SCG-RHC.
For every patch recording used in Phase 3 (24 two-state pairs, which include the dense patients, and the 72 H1 first
procedures): whole-recording median beat (src/features.py median_beat on the processed patch, non-finite -> 0);
largest |value| within +/-100 ms of the fiducial; flip = that value is negative. Uses no outcome and no model output.
Also writes the H1 cohort with baseline wedge times (results/phase3_h1_cohort.csv).
Usage: .venv/Scripts/python -I src/phase3_polarity.py <project root>
"""
import sys, json, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc"
s_ = importlib.util.spec_from_file_location("features", R / "src/features.py"); F = importlib.util.module_from_spec(s_); s_.loader.exec_module(F)
FS = 500
PAIRS = pd.read_csv(R / "results/step7_pairs.csv").record.tolist()

# H1 cohort: identical selection to src/prereg_h1_cohort.py, minus TRM199-RHC1
v = pd.read_csv(S / "meta_information/RHC_values.csv", encoding="utf-8-sig")
v = v[v["RHC Phase"].str.strip().str.lower() == "baseline"].copy()
v["id"] = v["Study ID"].str.strip().str.replace(".", "-", regex=False); v["pcwp"] = pd.to_numeric(v.PCWM, errors="coerce")
v = v.drop_duplicates("id").set_index("id").sort_index()
demo = {f.stem: json.loads(f.read_text(encoding="utf-8")) for f in sorted((S / "processed_data").glob("*.json"))}
fp = v.assign(p=v.index.str[:6]).groupby("p").head(1); fp = fp[fp.pcwp.notna() & fp.index.isin(demo.keys())].drop("TRM199-RHC1")
A = pd.read_csv(R / "results/scg_annotations.csv"); bl = A[(A.kind == "BL") & A.pcw_s.notna()].groupby("id").pcw_s.first()
H1 = pd.DataFrame(dict(record=fp.index, pcwp=fp.pcwp.values, age=[pd.to_numeric(demo[i].get("age"), errors="coerce") for i in fp.index],
                       male=[int(str(demo[i].get("gender")).strip().lower() == "male") for i in fp.index], t_bl=bl.reindex(fp.index).values))
assert len(H1) == 72; H1.to_csv(R / "results/phase3_h1_cohort.csv", index=False)

rows = []
for rec in sorted(set(PAIRS) | set(H1.record)):
    x = wfdb.rdrecord(str(S / "processed_data" / rec), channel_names=["patch_ECG"]).p_signal[:, 0]
    nonfin = int((~np.isfinite(x)).sum()); x = np.where(np.isfinite(x), x, 0.0)
    mb = F.median_beat(x)
    if mb is None: rows.append(dict(record=rec, flip=False, note="no median beat; not flipped", nonfinite=nonfin)); continue
    m, a, rr, Ab = mb; w = m[max(0, a - 50):a + 51]; j = int(np.argmax(np.abs(w)))
    rows.append(dict(record=rec, flip=bool(w[j] < 0), peak_mV=float(w[j]), beats_used=len(Ab), nonfinite=nonfin, note=""))
P = pd.DataFrame(rows); P["in_pairs"] = P.record.isin(PAIRS); P["in_h1"] = P.record.isin(H1.record)
P.to_csv(R / "results/phase3_polarity.csv", index=False)
L = [f"Patch polarity (plan 2.3): recordings {len(P)} (pairs {int(P.in_pairs.sum())}, H1 {int(P.in_h1.sum())}, both {int((P.in_pairs & P.in_h1).sum())})",
     f"flipped: all {int(P.flip.sum())}; among the 24 pairs {int(P[P.in_pairs].flip.sum())}; among H1 {int(P[P.in_h1].flip.sum())}",
     f"no median beat: {int((P.note != '').sum())}; H1 without a baseline wedge time: {int(H1.t_bl.isna().sum())}",
     "", P.to_string(index=False)]
print("\n".join(L[:4])); (R / "results/phase3_polarity.txt").write_text("\n".join(L) + "\n")
