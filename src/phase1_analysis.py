"""Phase 1 steps 3-4 (teacher only), per prereg/analysis_plan.md (frozen at bb2510a) for H4.

H4 construct check, PTB-XL, teacher logit for PCWP>15:
  label groups LVH, LAO/LAE, AFIB, CLBBB, LVOLT (code present in scp_codes at ANY likelihood; no likelihood filter);
  reference = NORM present and none of the 5 labels. Per label: OLS logit ~ group + age + sex on (label U reference);
  age coded 300 -> 90; ECGs with missing age or sex dropped (n reported).
  Effect = group coefficient / SD of the reference logit; 95% CI by patient bootstrap (2,000, seed 20261205);
  p from OLS with patient-clustered SEs; Holm across the 5 labels. Primary variant raw; bp reported alongside.
Noise floor: PTB-XL patients with >= 2 ECGs; first two ECGs by recording_date; ICC(3,1) and ICC(1,1) of the logit,
  SD of differences, Bland-Altman limits, and kappa at P > 0.46; patient bootstrap CIs (2,000); strata by gap
  <= 7 d, 8-365 d, > 365 d.
Consistency: restored logits vs results/phase0b_heads_ptbxl.csv (n = 1,000).
Usage: .venv/Scripts/python -I src/phase1_analysis.py <project root>
"""
import sys, glob, ast
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

R = Path(sys.argv[1]); NB = 2000; SEED = 20261205; THR = .46
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
db = pd.read_csv(X / "ptbxl_database.csv", usecols=["ecg_id", "patient_id", "age", "sex", "recording_date", "scp_codes", "strat_fold"])
L = pd.read_csv(R / "results/phase1_logits_ptbxl.csv").drop(columns="patient_id").merge(db, on="ecg_id")
codes = L.scp_codes.map(ast.literal_eval)
LAB = {"LVH": ["LVH"], "LAO/LAE": ["LAO/LAE"], "AFIB": ["AFIB"], "CLBBB": ["CLBBB"], "LVOLT": ["LVOLT"]}
for k, cs in LAB.items(): L[k] = codes.map(lambda d: any(c in d for c in cs))
L["NORMref"] = codes.map(lambda d: "NORM" in d) & ~L[list(LAB)].any(axis=1)
L["age_c"] = L.age.where(L.age < 300, 90.0)
out = [f"Phase 1 analysis. Logits: results/phase1_logits_ptbxl.csv (n {len(L)} ECGs, {L.patient_id.nunique()} patients)."]

# ---- consistency with Phase 0b ----
q = pd.read_csv(R / "results/phase0b_heads_ptbxl.csv").merge(L[["ecg_id", "raw_PCWP>15", "raw_mPAP>20"]], on="ecg_id")
out.append(f"Consistency vs Phase 0b restored head (n {len(q)}): max |diff| PCWP>15 {np.abs(q['restored_PCWP>15'] - q['raw_PCWP>15']).max():.2e}, "
           f"mPAP>20 {np.abs(q['restored_mPAP>20'] - q['raw_mPAP>20']).max():.2e}")

# ---- distributions ----
sig = lambda v: 1 / (1 + np.exp(-v))
C = pd.read_csv(R / "data/derived/phase1_logits_code15.csv")
out.append("\nDistribution of teacher P(PCWP>15) (raw / bp):")
for lab, d in (("PTB-XL all", L), ("PTB-XL NORM reference", L[L.NORMref]), ("CODE-15% full-length", C)):
    out.append(f"  {lab} (n {len(d)}): median {sig(d['raw_PCWP>15']).median():.3f} / {sig(d['bp_PCWP>15']).median():.3f}; "
               f"share > {THR} {np.mean(sig(d['raw_PCWP>15']) > THR):.3f} / {np.mean(sig(d['bp_PCWP>15']) > THR):.3f}")
out.append(f"  raw vs bp logit, PTB-XL: Pearson {np.corrcoef(L['raw_PCWP>15'], L['bp_PCWP>15'])[0, 1]:.3f}; "
           f"CODE-15%: {np.corrcoef(C['raw_PCWP>15'], C['bp_PCWP>15'])[0, 1]:.3f}")

# ---- H4 ----
rng = np.random.default_rng(SEED); H = []
for v in ("raw", "bp"):
    y = f"{v}_PCWP>15"
    for k in LAB:
        d = L[(L[k] | L.NORMref)].dropna(subset=["age_c", "sex"]).copy(); d["g"] = d[k].astype(float)
        n_drop = int((L[k] | L.NORMref).sum() - len(d))
        Xm = sm.add_constant(d[["g", "age_c", "sex"]].astype(float)); sd = d.loc[d.g == 0, y].std()
        f = sm.OLS(d[y], Xm).fit(cov_type="cluster", cov_kwds={"groups": d.patient_id})
        pats = d.patient_id.unique(); idx = d.groupby("patient_id").indices; bs = []
        Xa, ya = Xm.values, d[y].values
        for _ in range(NB):
            s = np.concatenate([idx[p_] for p_ in rng.choice(pats, len(pats))])
            g0 = Xa[s, 1] == 0
            if g0.all() or (~g0).all(): continue
            b = np.linalg.lstsq(Xa[s], ya[s], rcond=None)[0][1]; bs.append(b / ya[s][g0].std(ddof=1))
        H.append(dict(variant=v, label=k, n_label=int(d.g.sum()), n_ref=int((d.g == 0).sum()), n_dropped_missing_age_sex=n_drop,
                      patients=len(pats), median_logit_label=d.loc[d.g == 1, y].median(), median_logit_ref=d.loc[d.g == 0, y].median(),
                      coef=f.params["g"], effect_sd=f.params["g"] / sd, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p_cluster=f.pvalues["g"]))
H = pd.DataFrame(H)
for v in ("raw", "bp"):
    m = H.variant == v; H.loc[m, "p_holm"] = multipletests(H.loc[m, "p_cluster"], method="holm")[1]
H.to_csv(R / "results/phase1_h4.csv", index=False)
out.append("\nH4 (teacher, PCWP>15 logit vs NORM reference, adjusted for age and sex; effect in reference-SD units):")
out.append(H.round({"median_logit_label": 2, "median_logit_ref": 2, "coef": 3, "effect_sd": 3, "lo": 3, "hi": 3}).to_string(index=False, formatters={"p_cluster": "{:.1e}".format, "p_holm": "{:.1e}".format}))

# ---- noise floor ----
def icc(a, b):
    Y = np.c_[a, b]; n, k = Y.shape; gm = Y.mean(); rm = Y.mean(1); cm = Y.mean(0)
    msr = k * ((rm - gm) ** 2).sum() / (n - 1); msc = n * ((cm - gm) ** 2).sum() / (k - 1)
    sse = ((Y - rm[:, None] - cm[None] + gm) ** 2).sum(); mse = sse / ((n - 1) * (k - 1)); msw = ((Y - rm[:, None]) ** 2).sum() / (n * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse), (msr - msw) / (msr + (k - 1) * msw)
def kappa(a, b):
    a, b = sig(a) > THR, sig(b) > THR; po = np.mean(a == b); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()); return (po - pe) / (1 - pe)
L["date"] = pd.to_datetime(L.recording_date); s = L.sort_values(["patient_id", "date", "ecg_id"]).groupby("patient_id").head(2)
s = s[s.patient_id.map(s.patient_id.value_counts()) == 2]
A, B2 = s.groupby("patient_id").nth(0).set_index("patient_id"), s.groupby("patient_id").nth(1).set_index("patient_id")
gap = (B2.date - A.date).dt.days
NF = []
for v in ("raw", "bp"):
    y = f"{v}_PCWP>15"
    for lab, m in (("all", gap >= 0), ("<= 7 d", gap <= 7), ("8-365 d", (gap > 7) & (gap <= 365)), ("> 365 d", gap > 365)):
        a, b = A.loc[m, y].values, B2.loc[m, y].values; dd = b - a
        i3, i1 = icc(a, b); bi3, bk = [], []
        for _ in range(NB):
            j = rng.integers(0, len(a), len(a)); bi3.append(icc(a[j], b[j])[0]); bk.append(kappa(a[j], b[j]))
        NF.append(dict(variant=v, gap=lab, n_patients=len(a), ICC31=i3, ICC31_lo=np.percentile(bi3, 2.5), ICC31_hi=np.percentile(bi3, 97.5),
                       ICC11=i1, mean_diff=dd.mean(), sd_diff=dd.std(ddof=1), loa_lo=dd.mean() - 1.96 * dd.std(ddof=1), loa_hi=dd.mean() + 1.96 * dd.std(ddof=1),
                       kappa=kappa(a, b), kappa_lo=np.percentile(bk, 2.5), kappa_hi=np.percentile(bk, 97.5), median_gap_d=float(np.median(gap[m]))))
NF = pd.DataFrame(NF); NF.to_csv(R / "results/phase1_noise_floor.csv", index=False)
out.append(f"\nNoise floor (first two ECGs per patient; {len(A)} patients with >= 2 ECGs; logit PCWP>15; kappa at P > {THR}):")
out.append(NF.round(3).to_string(index=False))
print("\n".join(out)); (R / "results/phase1_analysis.txt").write_text("\n".join(out) + "\n")
