"""POST HOC analyses requested at GATE 3 (prereg/deviations.md item 11). Not prespecified; reported separately.
 PH1  H1 with Mac-Lab lead I at baseline vs HR + age + sex: read from results/phase3_h1.csv (the prespecified H1 lead-I
      sensitivity rows use exactly these methods; nothing is re-run).
 PH2  Student baseline logits by rhythm class: SCG-RHC 24 pairs, baseline state (reader-1 v2 class), patch (polarity applied)
      and Mac-Lab lead I (median over >= 3 clean +/-60 s windows, c 0.54), vs the student on PTB-XL folds 9-10
      (results/phase2_eval_predictions.csv). PTB-XL classes from scp_codes: paced = PACE; AF/flutter = AFIB or AFLT
      (and not PACE); sinus = SR (and neither); other = none of these.
 PH3  H2 primary CI in interpretable units: delta-logit for a 10 mmHg PCWP fall at the CI bounds of b, divided by
      (a) the between-patient SD of baseline patch logits (primary set, n 22) and (b) the SD of the student's logits on
      PTB-XL folds 9-10 NORM reference ECGs (NORM and none of the 5 H4 labels).
 PH4  H1 with the wrap rule not applied to the 3 records that fail only W (steady DC offset): read from phase3_h1.csv.
Usage: .venv/Scripts/python -I src/posthoc_gate3.py <project root>
"""
import sys, ast
from pathlib import Path
import numpy as np, pandas as pd

R = Path(sys.argv[1]); out = []; say = lambda *a: out.append(" ".join(str(x) for x in a)); sig = lambda v: 1 / (1 + np.exp(-v))
H1 = pd.read_csv(R / "results/phase3_h1.csv")
say("PH1 / PH4: H1 rows (from the prespecified run, results/phase3_h1.csv)"); say(H1.round(3).to_string(index=False))

# PH2
W = pd.read_csv(R / "results/phase3_pair_windows.csv"); T = pd.read_csv(R / "results/step7_pairs.csv").set_index("record")
def base(inp):
    d = W[(W.input == inp) & W.clean054 & W.in60 & (W.state == "baseline")].groupby("record").logit.agg(["size", "median"])
    return d[d["size"] >= 3]["median"]
S = pd.DataFrame({"cls": T.cls_bl, "patch": base("patch"), "leadI": base("leadI")})
S["class"] = S.cls.map(lambda c: "AF/flutter" if c == "AF/flutter" else "ventricular-paced" if c == "ventricular-paced" else "sinus" if c == "sinus" else "other")
M = pd.read_csv(R / "results/phase2_eval_predictions.csv"); codes = M.scp_codes.map(ast.literal_eval)
M["class"] = ["ventricular-paced" if "PACE" in c else "AF/flutter" if ("AFIB" in c or "AFLT" in c) else "sinus" if "SR" in c else "other" for c in codes]
def summ(v):
    v = pd.Series(v).dropna()
    return pd.Series(dict(n=len(v), median=v.median(), q25=v.quantile(.25), q75=v.quantile(.75), share_above_thr=(sig(v) > .46).mean())) if len(v) else pd.Series(dtype=float)
rows = []
for cl in ("sinus", "ventricular-paced", "AF/flutter", "other"):
    for lab, v in (("SCG-RHC patch", S.patch[S["class"] == cl]), ("SCG-RHC Mac-Lab lead I", S.leadI[S["class"] == cl]),
                   ("PTB-XL folds 9-10 student", M.loc[M["class"] == cl, "s_base_PCWP>15"]), ("PTB-XL folds 9-10 teacher", M.loc[M["class"] == cl, "t_PCWP>15"])):
        rows.append(dict(rhythm=cl, source=lab, **summ(v)))
PH2 = pd.DataFrame(rows); PH2.to_csv(R / "results/posthoc_ph2_rhythm.csv", index=False)
say("", "PH2: baseline student logits by rhythm class (logit for PCWP > 15; threshold P > 0.46 = logit -0.16)"); say(PH2.round(3).to_string(index=False))
say("SCG-RHC other =", ", ".join(f"{r[:6]} {c}" for r, c in S.cls[S["class"] == "other"].items()))
S.to_csv(R / "results/posthoc_ph2_scg_baseline.csv")

# PH3
prim = pd.read_csv(R / "results/phase3_h2_primary_rows.csv", index_col=0); Sx = pd.read_csv(R / "results/phase3_h2_sets.csv").set_index("set")
b, lo, hi = Sx.loc["primary", ["b", "lo", "hi"]]
sd_scg = prim.logit_bl.std(ddof=1); ref = M[M.NORMref]; sd_ref = ref["s_base_PCWP>15"].std(ddof=1); sd_ref_t = ref["t_PCWP>15"].std(ddof=1)
say("", f"PH3: H2 primary b {b:.4f} (95% CI {lo:.4f} to {hi:.4f}) logit/mmHg. For a 10 mmHg PCWP fall, delta-logit = -10 b:")
say(f"  at the point estimate {-10 * b:+.3f}; at the upper bound of b (largest fall consistent with the CI) {-10 * hi:+.3f}; at the lower bound {-10 * lo:+.3f}")
for nm, sd in (("SCG-RHC baseline between-patient SD (patch, n %d)" % len(prim), sd_scg), ("PTB-XL folds 9-10 NORM-reference SD, student (n %d)" % len(ref), sd_ref),
               ("PTB-XL folds 9-10 NORM-reference SD, teacher (n %d)" % len(ref), sd_ref_t)):
    say(f"  {nm}: SD {sd:.3f} logit -> upper-bound fall {10 * hi / sd:.2f} SD; point estimate {-10 * b / sd:+.2f} SD; lower bound {-10 * lo / sd:+.2f} SD")
print("\n".join(out)); (R / "results/posthoc_gate3.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
