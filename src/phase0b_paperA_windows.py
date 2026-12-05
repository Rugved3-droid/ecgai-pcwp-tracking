"""Which SCG-RHC ECG windows did Paper A (ecg-cpo-papi) feed to ECGFounder, relative to the vasodilator timeline?
Reads Paper A's ecg_features.csv (windows_used_s, ecg_window_rule) and this project's vasodilator pair table
(t_bl = baseline wedge time, t_vi = on-drug wedge time, s from record start). Nothing in Paper A is rerun.
Usage: .venv/Scripts/python -I src/phase0b_paperA_windows.py <ecg-cpo-papi/ecg_features.csv> results/scg_vasodilator_pairs.csv
"""
import sys
import pandas as pd

f = pd.read_csv(sys.argv[1]); p = pd.read_csv(sys.argv[2]).rename(columns={"id": "record"})
m = p[["record", "drug", "t_bl", "t_vi"]].merge(
    f[["record", "ecg_window_rule", "in_primary_set", "in_leadII_set", "windows_used_s"]], on="record", how="left")
def last_end(s):
    return max(float(v) for v in str(s).split(";")) + 10 if isinstance(s, str) and s else float("nan")
m["paperA_window"] = m.record.isin(f.record)
m["last_window_end_s"] = m.windows_used_s.map(last_end)
m["ends_before_bl_wedge"] = m.last_window_end_s <= m.t_bl
m["ends_before_drug_wedge"] = m.last_window_end_s <= m.t_vi
pd.set_option("display.width", 200)
print(m.to_string(index=False))
used = m[m.windows_used_s.notna()]
print(f"\nvasodilator records: {len(m)}; with Paper A ECG windows: {len(used)}; "
      f"all windows end before the baseline wedge: {int(used.ends_before_bl_wedge.sum())}; "
      f"before the on-drug wedge: {int(used.ends_before_drug_wedge.sum())}")
m.to_csv("results/phase0b_paperA_windows.csv", index=False)
