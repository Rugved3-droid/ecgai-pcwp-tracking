"""6a, nitroprusside only: pressure continuity from baseline wedge to on-drug wedge (from results/phase0b_pa_coverage.csv).
Pressure only; no ECG, no model. Usage: .venv/Scripts/python -I src/phase0b_nitroprusside.py <project root>
"""
import sys
from pathlib import Path
import pandas as pd

R = Path(sys.argv[1]); c = pd.read_csv(R / "results/phase0b_pa_coverage.csv")
n = c[c.drug.str.contains("Nipride", na=False)].copy()
cols = dict(id="record", bl_vi_min="baseline-to-drug wedge (min)", valid_between_pct="valid pressure in interval (%)",
            max_invalid_gap_min="longest invalid gap (min)", pa_between_min="PA-like time in interval (min)",
            max_pa_gap_min="longest gap between PA-like windows (min)", n_pa_2min_bins="2-min bins with PA", bins_total="2-min bins")
t = n[list(cols)].rename(columns=cols).round(1)
lines = ["Nitroprusside procedures (Mac-Lab pressure at 500 Hz in processed_data; raw Mac-Lab is 240 Hz)", t.to_string(index=False), ""]
m = n[n.bl_vi_min.notna()]; k = m[m.id != "TRM199-RHC1"]
lines += [f"procedures listed: {len(n)}; with both wedge times: {len(m)}; excluding TRM199: {len(k)}",
          f"valid pressure >= 95% of the interval: {(k.valid_between_pct >= 95).sum()} of {len(k)}",
          f"PA-like >= 10 min in the interval: {(k.pa_between_min >= 10).sum()} of {len(k)}; >= 5 min: {(k.pa_between_min >= 5).sum()}",
          f"PA in >= 50% of 2-min bins: {(k.n_pa_2min_bins >= .5 * k.bins_total).sum()} of {len(k)}",
          f"longest PA gap > 10 min: {', '.join(k[k.max_pa_gap_min > 10].id)}",
          "Drug start and titration times are not documented in the dataset; the interval is wedge-to-wedge."]
print("\n".join(lines)); (R / "results/phase0b_nitroprusside.txt").write_text("\n".join(lines) + "\n", encoding="utf8")
