"""Two-state H2: minimum detectable partial correlation (80% power, Fisher z) with 3 covariates
(baseline PCWP, elapsed time, change in HR): z = (z_alpha/2 + z_0.80) / sqrt(n - 3 - 3).
Usage: .venv/Scripts/python -I src/phase0b_twostate_mde.py <project root>
"""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import norm

R = Path(sys.argv[1]); lines = ["n  MDE(alpha=0.05)  MDE(alpha=0.025)"]
for n in (24, 22, 18, 16, 10, 9):
    m = [np.tanh((norm.ppf(1 - a / 2) + norm.ppf(.8)) / np.sqrt(n - 6)) for a in (.05, .025)]
    lines.append(f"{n}  {m[0]:.2f}  {m[1]:.2f}")
print("\n".join(lines)); (R / "results/phase0b_twostate_mde.txt").write_text("\n".join(lines) + "\n")
