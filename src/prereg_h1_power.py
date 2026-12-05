"""H1 power note for the preregistration draft: smallest AUROC detectable against 0.5 with 80% power, using the
Hanley-McNeil (1982) variance at the alternative (a normal approximation; no data are read).
Group sizes are the first-procedure-per-patient counts from reports/phase0.md (n = 73; and n = 72 without TRM199, from results/prereg_h1_cohort.txt).
Usage: .venv/Scripts/python -I src/prereg_h1_power.py <project root>
"""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import norm

def se(A, m, n):
    q1, q2 = A / (2 - A), 2 * A * A / (1 + A)
    return np.sqrt((A * (1 - A) + (m - 1) * (q1 - A * A) + (n - 1) * (q2 - A * A)) / (m * n))

R = Path(sys.argv[1]); lines = ["threshold  positives  negatives  minAUROC(alpha=0.05)  minAUROC(alpha=0.025)"]
for lab, m, n in (("PCWP>15, n 73", 40, 33), ("PCWP>18, n 73", 31, 42), ("PCWP>15, n 72 (TRM199 out)", 39, 33), ("PCWP>18, n 72 (TRM199 out)", 30, 42)):
    out = []
    for a in (.05, .025):
        z = norm.ppf(1 - a / 2) + norm.ppf(.8)
        out.append(next(A for A in np.arange(.5, 1, .001) if (A - .5) >= z * se(A, m, n)))
    lines.append(f"{lab}  {m}  {n}  {out[0]:.2f}  {out[1]:.2f}")
print("\n".join(lines)); (R / "results/prereg_h1_power.txt").write_text("\n".join(lines) + "\n")
