"""Phase 2 ONE-TIME evaluation on held-out PTB-XL folds 9-10 (refuses to run if results/phase2_eval.txt exists).
Student variants base (primary) and flip; HR-only comparator. Target = teacher bp PCWP>15 logit.
Agreement: ICC(3,1), Pearson, Spearman, kappa at P > 0.46, mean difference and Bland-Altman limits; 95% CIs by patient
bootstrap (2,000, seed 20261205). Sets: folds 9-10; folds 9-10 without AF (AFIB code at any likelihood); fold 10; fold 9.
Reference: teacher repeat-ECG noise floor (results/phase1_noise_floor.csv, bp, all gaps).
H4 (frozen plan): student base on fold 10, same model as Phase 1 (logit ~ group + age + sex vs NORM reference,
effect / reference SD, patient bootstrap CI, patient-clustered p, Holm across 5), next to the teacher (bp) on the same
fold-10 ECGs and the teacher on all PTB-XL (results/phase1_h4.csv).
Usage: .venv/Scripts/python -I src/phase2_eval.py <project root>
"""
import sys, glob, ast, json, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, torch, statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

R = Path(sys.argv[1]); OUTF = R / "results/phase2_eval.txt"
if OUTF.exists(): sys.exit("phase2_eval already run once; refusing to re-evaluate the held-out folds")
# Use the exact prep() and Student definitions from the training script (text segments, executed with the same globals).
import torch.nn as nn
from scipy.signal import butter, sosfiltfilt, resample_poly
src = (R / "src/phase2_train.py").read_text(encoding="utf-8")
ns = dict(np=np, torch=torch, nn=nn, butter=butter, sosfiltfilt=sosfiltfilt, resample_poly=resample_poly, FS=500,
          SOS=butter(2, [.5, 40], "band", fs=500, output="sos"), rng=np.random.default_rng(0))
exec(compile(src[src.index("def prep("):src.index("class Block")], "phase2_train:prep", "exec"), ns)
exec(compile(src[src.index("class Block"):src.index("def loss_fn")], "phase2_train:model", "exec"), ns)
prep, Student = ns["prep"], ns["Student"]
torch.set_num_threads(8); rng = np.random.default_rng(20261205); NB = 2000; THR = .46; sig = lambda v: 1 / (1 + np.exp(-v))

D = R / "data/derived"; X = np.load(D / "phase2_test.npz")["x"]; M = pd.read_csv(D / "phase2_test_meta.csv")
Xp = torch.cat([prep(X[i:i + 512]) for i in range(0, len(X), 512)])
for v in ("base", "flip"):
    net = Student(); net.load_state_dict(torch.load(R / f"models/student_{v}.pt", weights_only=True)); net.eval()
    with torch.no_grad(): P = torch.cat([net(Xp[i:i + 512]) for i in range(0, len(Xp), 512)]).numpy()
    for j, o in enumerate(["mPAP>20", "PCWP>15", "PVR>3", "CO"]): M[f"s_{v}_{o}"] = P[:, j]
hm = json.load(open(R / "results/phase2_hr_model.json")); M["hr_model"] = hm["intercept"] + hm["slope_per_bpm"] * M.hr
Xdb = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
db = pd.read_csv(Xdb / "ptbxl_database.csv", usecols=["ecg_id", "patient_id", "age", "sex", "scp_codes"]).rename(columns={"ecg_id": "id"})
M = M.merge(db, on="id"); codes = M.scp_codes.map(ast.literal_eval)
LAB = ["LVH", "LAO/LAE", "AFIB", "CLBBB", "LVOLT"]
for k in LAB: M[k] = codes.map(lambda d: k in d)
M["NORMref"] = codes.map(lambda d: "NORM" in d) & ~M[LAB].any(axis=1); M["AFLT"] = codes.map(lambda d: "AFLT" in d)
M["age_c"] = M.age.where(M.age < 300, 90.0); M.to_csv(R / "results/phase2_eval_predictions.csv", index=False)

def icc31(a, b):
    Y = np.c_[a, b]; n, k = Y.shape; gm = Y.mean(); rm = Y.mean(1); cm = Y.mean(0)
    msr = k * ((rm - gm) ** 2).sum() / (n - 1); mse = ((Y - rm[:, None] - cm[None] + gm) ** 2).sum() / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse)
def kap(a, b):
    a, b = sig(a) > THR, sig(b) > THR; po = np.mean(a == b); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()); return (po - pe) / (1 - pe)
def spear(a, b): return pd.Series(a).corr(pd.Series(b), method="spearman")
def agree(d, col):
    d = d[np.isfinite(d[col])]; a, b = d[col].values, d["t_PCWP>15"].values; g = d.groupby("patient").indices; pats = list(g)
    bs = {"icc": [], "sp": [], "k": []}
    for _ in range(NB):
        s = np.concatenate([g[p] for p in rng.choice(pats, len(pats))]); bs["icc"].append(icc31(a[s], b[s])); bs["sp"].append(spear(a[s], b[s])); bs["k"].append(kap(a[s], b[s]))
    ci = lambda k: (np.percentile(bs[k], 2.5), np.percentile(bs[k], 97.5)); dd = a - b
    return dict(n=len(d), patients=len(pats), ICC31=icc31(a, b), ICC_lo=ci("icc")[0], ICC_hi=ci("icc")[1], pearson=np.corrcoef(a, b)[0, 1],
                spearman=spear(a, b), sp_lo=ci("sp")[0], sp_hi=ci("sp")[1], kappa=kap(a, b), k_lo=ci("k")[0], k_hi=ci("k")[1],
                mean_diff=dd.mean(), loa_lo=dd.mean() - 1.96 * dd.std(ddof=1), loa_hi=dd.mean() + 1.96 * dd.std(ddof=1),
                share_pos_teacher=np.mean(sig(b) > THR), share_pos_model=np.mean(sig(a) > THR))
sets = {"folds 9-10": M, "folds 9-10 without AF": M[~M.AFIB], "fold 10": M[M.fold == 10], "fold 9": M[M.fold == 9]}
A = []
for sn, d in sets.items():
    for col, lab in (("s_base_PCWP>15", "student base (primary)"), ("s_flip_PCWP>15", "student flip"), ("hr_model", "HR-only model")):
        A.append(dict(set=sn, model=lab, **agree(d, col)))
A = pd.DataFrame(A); A.to_csv(R / "results/phase2_agreement.csv", index=False)
nf = pd.read_csv(R / "results/phase1_noise_floor.csv"); nf = nf[(nf.variant == "bp") & (nf.gap == "all")].iloc[0]

H = []
d10 = M[M.fold == 10]
for col, lab in (("s_base_PCWP>15", "student base, fold 10"), ("t_PCWP>15", "teacher bp, fold 10")):
    for k in LAB:
        d = d10[(d10[k] | d10.NORMref)].dropna(subset=["age_c", "sex"]).copy(); d["g"] = d[k].astype(float)
        Xm = sm.add_constant(d[["g", "age_c", "sex"]].astype(float)); sd = d.loc[d.g == 0, col].std()
        f = sm.OLS(d[col], Xm).fit(cov_type="cluster", cov_kwds={"groups": d.patient_id}); Xa, ya = Xm.values, d[col].values
        idx = d.groupby("patient_id").indices; pats = list(idx); bs = []
        for _ in range(NB):
            s = np.concatenate([idx[p] for p in rng.choice(pats, len(pats))]); g0 = Xa[s, 1] == 0
            if g0.all() or (~g0).all(): continue
            bs.append(np.linalg.lstsq(Xa[s], ya[s], rcond=None)[0][1] / ya[s][g0].std(ddof=1))
        H.append(dict(model=lab, label=k, n_label=int(d.g.sum()), n_ref=int((d.g == 0).sum()), effect_sd=f.params["g"] / sd,
                      lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p_cluster=f.pvalues["g"]))
H = pd.DataFrame(H)
for m_ in H.model.unique(): k = H.model == m_; H.loc[k, "p_holm"] = multipletests(H.loc[k, "p_cluster"], method="holm")[1]
T = pd.read_csv(R / "results/phase1_h4.csv"); T = T[T.variant == "bp"][["label", "effect_sd", "lo", "hi"]].assign(model="teacher bp, all PTB-XL")
H = pd.concat([H, T]); H.to_csv(R / "results/phase2_h4_student.csv", index=False)

aux = {o: np.corrcoef(M[f"s_base_{o}"], M[f"t_{o}"])[0, 1] for o in ["mPAP>20", "PVR>3", "CO"]}
L = [f"Phase 2 one-time evaluation, PTB-XL folds 9-10 (n {len(M)} ECGs, {M.patient.nunique()} patients; AFIB {int(M.AFIB.sum())}, AFLT {int(M.AFLT.sum())}).",
     f"Teacher repeat-ECG noise floor (bp, first two ECGs, {int(nf.n_patients)} patients): ICC(3,1) {nf.ICC31:.3f} ({nf.ICC31_lo:.3f}-{nf.ICC31_hi:.3f}); kappa {nf.kappa:.3f} ({nf.kappa_lo:.3f}-{nf.kappa_hi:.3f}).",
     "", "Agreement with the teacher PCWP>15 logit (bp):", A.round(3).to_string(index=False),
     "", f"Auxiliary heads, student base vs teacher, Pearson (folds 9-10): " + ", ".join(f"{k} {v:.3f}" for k, v in aux.items()),
     "", "H4 (effect in reference-SD units; student and teacher on fold 10, teacher also on all PTB-XL):",
     H.round(3).to_string(index=False, formatters={"p_cluster": "{:.1e}".format, "p_holm": "{:.1e}".format})]
print("\n".join(L)); OUTF.write_text("\n".join(L) + "\n")
