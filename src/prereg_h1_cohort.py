"""H1 cohort for the preregistration draft: first procedure per patient, baseline PCWP (RHC_values.csv, already seen in
Phase 0), age and sex from the per-record processed_data/<record>.json ('age', 'gender'). No ECG is read.
Usage: .venv/Scripts/python -I src/prereg_h1_cohort.py <project root>
"""
import sys, json
from pathlib import Path
import pandas as pd

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc"
v = pd.read_csv(S / "meta_information/RHC_values.csv", encoding="utf-8-sig")
v = v[v["RHC Phase"].str.strip().str.lower() == "baseline"].copy()
v["id"] = v["Study ID"].str.strip().str.replace(".", "-", regex=False); v["pcwp"] = pd.to_numeric(v.PCWM, errors="coerce")
v = v.drop_duplicates("id").set_index("id").sort_index()
demo = {}
for f in sorted((S / "processed_data").glob("*.json")):
    j = json.loads(f.read_text(encoding="utf-8")); demo[f.stem] = (pd.to_numeric(j.get("age"), errors="coerce"), j.get("gender"))
lines = [f"records with json: {len(demo)}; age missing: {sum(pd.isna(a) for a, _ in demo.values())}; "
         f"gender: {pd.Series([g for _, g in demo.values()]).value_counts().to_dict()}"]
fp = v.assign(p=v.index.str[:6]).groupby("p").head(1)
fp = fp[fp.pcwp.notna() & fp.index.isin(demo.keys())]
for lab, d in (("first procedure per patient", fp), ("excluding TRM199-RHC1", fp.drop("TRM199-RHC1", errors="ignore"))):
    ag = pd.Series([demo[i][0] for i in d.index]); sx = pd.Series([demo[i][1] for i in d.index])
    lines.append(f"{lab}: n {len(d)}; PCWP>15 {(d.pcwp > 15).sum()} vs {(d.pcwp <= 15).sum()}; >18 {(d.pcwp > 18).sum()} vs {(d.pcwp <= 18).sum()}; "
                 f"age median {ag.median():.0f} (range {ag.min():.0f}-{ag.max():.0f}), missing {ag.isna().sum()}; sex {sx.value_counts().to_dict()}")
lines.append(f"TRM199-RHC1 is a first procedure: {'TRM199-RHC1' in fp.index}")
print("\n".join(lines)); (R / "results/prereg_h1_cohort.txt").write_text("\n".join(lines) + "\n")
