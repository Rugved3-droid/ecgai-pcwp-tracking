"""Collect every number used in the PMEA manuscript and supplement from committed result files.
Study 2 = this repository (results/); Study 1 = D:/ecg-cpo-papi/paper/crc/build/numbers.json (its own committed build).
Usage: .venv/Scripts/python -I submission/pmea/build/numbers.py <project root> <ecg-cpo-papi root>
Writes submission/pmea/build/numbers.json.
"""
import sys, re, json, ast, glob
from pathlib import Path
import numpy as np, pandas as pd

R = Path(sys.argv[1]); P1 = Path(sys.argv[2]); RS = R / "results"; N = {}
def f(x, d=2): return f"{x:.{d}f}".replace("-", "−")
def ci(a, b, d=2): return f"{f(a, d)} to {f(b, d)}"
def pfmt(p): return "<0.001" if p < .001 else f"{p:.2f}" if p >= .01 else f"{p:.3f}"

# ---- Study 1 (copied verbatim from its committed numbers.json) ----
S1 = json.load(open(P1 / "paper/crc/build/numbers.json", encoding="utf-8"))
for k in ["scg_p_n", "scg_l_n", "scg_p_ci22", "scg_p_ci18", "scg_p_male", "scg_l_male", "scg_p_age", "scg_l_age", "mim_co_total_pat", "mim_co_pat", "mim_co_ev",
          "mimdev_co_pat", "mimdev_co_ev", "mim_gap_test", "mim_co_ECG_mae", "mim_co_HR_lin_mae", "mim_co_dmae_full", "mim_co_dtr_full", "mim_papi_dmae_full",
          "mim_papi_pat", "mim_papi_total_pat", "vdb_co_cases", "vdb_papi_cases", "vdb_co_anch", "vdb_co_E_r", "vdb_co_B_r", "vdb_co_dr_full", "vdb_co_holm", "vdb_papi_dr_full",
          "vdb_co_T_r_full", "vdb_co_ETvT_full", "vdb_cpo_ETvT_full", "vdb_A_vs_E_full", "k3_THRECGvT_r_full", "k3_THRECGvT_mae_full", "k3_THRECGvT_dir_full",
          "nd_vdb_co_ok", "nd_vdb_co_leak", "nd_mim_co_ok", "nd_mim_co_leak", "scg_lopo_ci22_E_full", "lpo_primary_CIlt22_E", "lpo_primary_CIlt22_B",
          "lpoc_primary_CIlt22_EvsB_AUROC_LPO_full", "scg_papi_dmae_full", "vdb_male", "vdb_age", "lad_co_dmae_full", "vdb_B_medpt", "mim_co_ECG_pe", "mim_co_HR_lin_pe",
          "lpo_primary_CIlt18_E_full", "lpo_leadII_CIlt18_E2_full", "sim1_lopo_lo", "sim1_lopo_hi", "sim1_lpo", "perm_lo", "perm_hi", "perm_mean"]:
    N["s1_" + k] = S1[k]
fm = (P1 / "outputs/fm/fm_results.md").read_text(encoding="utf-8")
for tag in ("P5", "P6"):
    m = re.search(rf"\| {tag} [^|]*\| ([−\-\d.]+) \(([−\-\d.]+) to ([−\-\d.]+)\)", fm); N[f"s1_fm_{tag}"] = f"{f(float(m[1]), 3)} (95% CI {ci(float(m[2]), float(m[3]), 3)})"

# ---- Study 2: sets and flow ----
T = pd.read_csv(RS / "step7_pairs.csv").set_index("record")
for c in T.columns:
    if c == "primary" or (c.startswith("S") and c[1].isdigit()): N["n_" + c.split(" ")[0]] = int(T[c].sum())
txt = (RS / "step7_final_n.txt").read_text(encoding="utf-8")
m = re.search(r"primary\s+patch c=0\.54: baseline ([\d.]+)% \(n (\d+)\), on-drug ([\d.]+)% \(n (\d+)\), diff ([+\-][\d.]+)", txt)
N.update(pass_bl=m[1], pass_bl_n=m[2], pass_vi=m[3], pass_vi_n=m[4], pass_diff=m[5].replace("-", "−"))
D = pd.read_csv(RS / "step7_dense.csv"); N.update(n_dense=int(D.dense.sum()), n_D1=int(D["D1 nitroprusside"].sum()), n_D2=int(D["D2 traceable patch"].sum()))
pol = pd.read_csv(RS / "phase3_polarity.csv"); N.update(flip_pairs=int(pol[pol.in_pairs].flip.sum()), flip_h1=int(pol[pol.in_h1].flip.sum()))
rh = T.cls_bl.value_counts(); N.update(rh_sinus=int((T.cls_bl == "sinus").sum()), rh_vp=int((T.cls_bl == "ventricular-paced").sum()), rh_af=int((T.cls_bl == "AF/flutter").sum()))

# ---- H2 ----
S = pd.read_csv(RS / "phase3_h2_sets.csv").set_index("set")
for nm, r in S.iterrows():
    k = nm.split(" ")[0]; N[f"b_{k}"] = f(r.b, 4); N[f"bci_{k}"] = ci(r.lo, r.hi, 4); N[f"bp_{k}"] = pfmt(r.p); N[f"pr_{k}"] = f(r.partial_r, 2)
res = (RS / "phase3_results.txt").read_text(encoding="utf-8")
m = re.search(r"partial r ([\-\d.]+) \(bootstrap 95% CI ([\-\d.]+) to ([\-\d.]+)", res); N.update(h2_pr=f(float(m[1])), h2_pr_ci=ci(float(m[2]), float(m[3])))
m = re.search(r"HC3 SE ([\d.]+), p ([\d.]+)", res); N.update(h2_hc3_se=m[1], h2_hc3_p=f(float(m[2])))
m = re.search(r"rho\(dlogit, dPCWP\) ([\-\d.]+); .*?= rho\(dHR, dPCWP\) ([\-\d.]+); difference ([\-\d.]+) \(paired bootstrap 95% CI ([\-\d.]+) to ([\-\d.]+)\)", res)
N.update(rho_logit=f(float(m[1])), rho_hr=f(float(m[2])), rho_diff=f(float(m[3]), 3), rho_diff_ci=ci(float(m[4]), float(m[5])))
m = re.search(r"PCWP coef ([\-\d.]+) \(95% CI ([\-\d.]+) to ([\-\d.]+)\)", res); N.update(mm_b=f(float(m[1]), 4), mm_ci=ci(float(m[2]), float(m[3]), 4))
pr = pd.read_csv(RS / "phase3_h2_primary_rows.csv", index_col=0)
N.update(dpcwp_mean=f(pr.dpcwp.mean(), 1), dpcwp_sd=f(pr.dpcwp.std(), 1), dlogit_mean=f(pr.d_logit.mean(), 2), dlogit_sd=f(pr.d_logit.std(), 2),
         dhr_mean=f(pr.d_hr.mean(), 1), dhr_sd=f(pr.d_hr.std(), 1), dpcwp_min=f(pr.dpcwp.min(), 0), dpcwp_max=f(pr.dpcwp.max(), 0),
         elapsed_med=f(((pr.elapsed)).median(), 0), elapsed_min=f(pr.elapsed.min(), 0), elapsed_max=f(pr.elapsed.max(), 0),
         pcwp_bl_med=f(pr.pcwp_bl.median(), 0), logit_bl_med=f(pr.logit_bl.median(), 2), logit_bl_q1=f(pr.logit_bl.quantile(.25), 2), logit_bl_q3=f(pr.logit_bl.quantile(.75), 2))
rows = (RS / "posthoc2.txt").read_text(encoding="utf-8")
m = re.search(r"H2 without dHR \(n \d+\): b ([\-\d.]+) \(95% CI ([\-\d.]+) to ([\-\d.]+)\), p ([\d.]+)", rows); N.update(b_nohr=f(float(m[1]), 4), bci_nohr=ci(float(m[2]), float(m[3]), 4), bp_nohr=f(float(m[4])))
m = re.search(r"unadjusted \(dPCWP only\): b ([\-\d.]+) \(95% CI ([\-\d.]+) to ([\-\d.]+)\), p ([\d.]+)", rows); N.update(b_unadj=f(float(m[1]), 4), bci_unadj=ci(float(m[2]), float(m[3]), 4), bp_unadj=f(float(m[4])))
m = re.search(r"fell (\d+), rose (\d+), unchanged (\d+); student logit \(post minus pre\): fell (\d+), rose (\d+); both fell \(concordant\) (\d+)", rows)
N.update(pcwp_fell=m[1], pcwp_rose=m[2], pcwp_same=m[3], logit_fell=m[4], logit_rose=m[5], both_fell=m[6])
L = pd.read_csv(RS / "posthoc2_p3_loo.csv"); N.update(loo_min=f(L.b.min(), 4), loo_max=f(L.b.max(), 4), loo_neg=int((L.b < 0).sum()), loo_sig=int(((L.lo > 0) | (L.hi < 0)).sum()))
ph = (RS / "posthoc_gate3.txt").read_text(encoding="utf-8")
m = re.search(r"SCG-RHC baseline between-patient SD \(patch, n \d+\): SD ([\d.]+) logit -> upper-bound fall ([\d.]+) SD; point estimate [+\-][\d.]+ SD; lower bound \+([\d.]+) SD", ph)
N.update(sd_scg=m[1], ub_sd_scg=m[2], lb_sd_scg=m[3])
m = re.search(r"NORM-reference SD, student \(n (\d+)\): SD ([\d.]+) logit -> upper-bound fall ([\d.]+) SD; point estimate [+\-][\d.]+ SD; lower bound \+([\d.]+) SD", ph)
N.update(n_normref=f"{int(m[1]):,}", sd_ref=m[2], ub_sd_ref=m[3], lb_sd_ref=m[4])
hi = float(S.loc["primary", "hi"]); lo = float(S.loc["primary", "lo"]); N.update(fall10=f(10 * hi, 2), rise10=f(-10 * lo, 2))
mde = dict(l.split()[0:2] for l in (RS / "phase0b_twostate_mde.txt").read_text().splitlines()[1:]); N["mde22"] = mde["22"]

# ---- arm, dense, H1 ----
A = pd.read_csv(RS / "phase3_arm_primary.csv", index_col=0)
N.update(qt_b=f(A.loc["qt", "b"], 2), qt_ci=ci(A.loc["qt", "lo"], A.loc["qt", "hi"], 2), qt_p=f(A.loc["qt", "p"]), qt_n=int(A.loc["qt", "n"]),
         qrs_b=f(A.loc["qrs_ptp", "b"], 3), qrs_ci=ci(A.loc["qrs_ptp", "lo"], A.loc["qrs_ptp", "hi"], 3), qrs_p=f(A.loc["qrs_ptp", "p"]), qrs_n=int(A.loc["qrs_ptp", "n"]),
         fm_F=f(A.loc["ecgfounder_4pc", "F"], 2), fm_df=A.loc["ecgfounder_4pc", "df"], fm_p=f(A.loc["ecgfounder_4pc", "p"]), holm_max=f(A.p_holm.max()))
Dd = pd.read_csv(RS / "phase3_dense.csv").set_index("analysis")
for k, lab in (("dense", "dense primary (PAM, spline)"), ("dq", "quadratic time"), ("dpad", "PAD"), ("d1", "D1 nitroprusside"), ("d2", "D2 traceable patch")):
    r = Dd.loc[lab]; N[f"{k}_b"] = f(r.mean_beta, 3); N[f"{k}_ci"] = ci(r.lo, r.hi, 3); N[f"{k}_p"] = f(r.p); N[f"{k}_np"] = int(r.n_patients); N[f"{k}_nw"] = f"{int(r.n_windows):,}"
H = pd.read_csv(RS / "phase3_h1.csv")
for inp, k in (("patch (primary)", "h1"), ("patch, W not applied", "h1w"), ("Mac-Lab lead I (sensitivity)", "h1i")):
    for thr, t in ((">15", "15"), (">18", "18")):
        r = H[(H.input == inp) & (H.threshold == thr)].iloc[0]
        N.update({f"{k}_{t}_n": int(r.n), f"{k}_{t}_pos": int(r.n_pos), f"{k}_{t}_auc": f(r.auroc), f"{k}_{t}_ci": ci(r.lo, r.hi), f"{k}_{t}_p": f(r.p_mw),
                  f"{k}_{t}_holm": f(r.p_holm), f"{k}_{t}_hr": f(r.auroc_hr), f"{k}_{t}_has": f(r.auroc_hr_age_sex), f"{k}_{t}_d": f(r.d_auroc_vs_hr_age_sex), f"{k}_{t}_dci": ci(r.d_lo, r.d_hi)})

# ---- Phase 1/2/4 ----
nf = pd.read_csv(RS / "phase1_noise_floor.csv"); nf = nf[(nf.variant == "bp") & (nf.gap == "all")].iloc[0]
N.update(nf_icc=f(nf.ICC31, 3), nf_ci=ci(nf.ICC31_lo, nf.ICC31_hi, 3), nf_k=f(nf.kappa, 3), nf_pat=f"{int(nf.n_patients):,}")
Ag = pd.read_csv(RS / "phase2_agreement.csv")
for s_, k in (("folds 9-10", "ag"), ("folds 9-10 without AF", "agnoaf")):
    r = Ag[(Ag.set == s_) & (Ag.model == "student base (primary)")].iloc[0]
    N.update({f"{k}_n": f"{int(r.n):,}", f"{k}_icc": f(r.ICC31, 3), f"{k}_ci": ci(r.ICC_lo, r.ICC_hi, 3), f"{k}_sp": f(r.spearman, 3), f"{k}_k": f(r.kappa, 3), f"{k}_kci": ci(r.k_lo, r.k_hi, 3)})
    r = Ag[(Ag.set == s_) & (Ag.model == "HR-only model")].iloc[0]; N[f"{k}_hr_icc"] = f(r.ICC31, 3); N[f"{k}_hr_sp"] = f(r.spearman, 2)
N["ag_pat"] = f"{int(Ag[Ag.set == 'folds 9-10'].patients.iloc[0]):,}"
Hs = pd.read_csv(RS / "phase2_h4_student.csv")
for _, r in Hs.iterrows():
    k = {"student base, fold 10": "h4s", "teacher bp, fold 10": "h4t", "teacher bp, all PTB-XL": "h4a"}[r.model]; lab = r.label.replace("/", "")
    N[f"{k}_{lab}"] = f"{f(r.effect_sd, 2)} ({ci(r.lo, r.hi, 2)})"
    if k != "h4a": N[f"{k}_{lab}_n"] = int(r.n_label)
N["h4_ref_n"] = int(Hs.n_ref.dropna().iloc[0])
st = json.load(open(RS / "phase2_student_base.json")); N.update(student_params=f"{st['parameters']:,}", student_sha=st["sha256"][:12], student_epochs=st["epochs"])
p2 = pd.read_csv(R / "data/derived/phase2_pool_meta.csv", usecols=["src"]); N.update(pool_n=f"{len(p2):,}", pool_code=f"{int((p2.src == 'code15').sum()):,}", pool_ptb=f"{int((p2.src == 'ptbxl').sum()):,}")
H3 = pd.read_csv(RS / "phase4_h3.csv").set_index("comparison")
for lab, k in (("student clinical lead I vs teacher", "h3c"), ("student watch vs teacher", "h3w"), ("student watch vs student clinical lead I", "h3wc")):
    r = H3.loc[lab]; N.update({f"{k}_icc": f(r.ICC31, 3), f"{k}_ci": ci(r.ICC_lo, r.ICC_hi, 3), f"{k}_k": f(r.kappa, 2), f"{k}_kci": ci(r.k_lo, r.k_hi, 2), f"{k}_md": f(r.mean_diff, 2),
                                    f"{k}_loa": ci(r.loa_lo, r.loa_hi, 2), f"{k}_pos": int(r.pos_first)})
V = pd.read_csv(RS / "phase4_h3_values.csv"); N.update(h3_n=len(V), h3_pos=int((1 / (1 + np.exp(-V.teacher)) > .46).sum()), h3_male=int((V.sex == "Male").sum()), h3_female=int((V.sex == "Female").sum()),
                                                      h3_age=f"{V.age.median():.0f} ({V.age.min():.0f}–{V.age.max():.0f})", h3_gap=f"{V.gap_min.median():.0f}")
P1t = pd.read_csv(RS / "posthoc2_p1_sinus_structural.csv").set_index("group")
for g, k in (("NORM only (no H4 label)", "sin_norm"), ("any structural H4 label", "sin_struct"), ("CLBBB", "sin_clbbb"), ("all sinus", "sin_all"), ("SCG-RHC sinus, patch", "sin_scg"), ("SCG-RHC sinus, Mac-Lab lead I", "sin_scgI")):
    N[k] = f(P1t.loc[g, "student_median"]); N[k + "_n"] = f"{int(P1t.loc[g, 'n']):,}"
fx = json.load(open(RS / "rhcnet_fixture.json")); N["rhc_commit"] = fx["pinned_commit"][:7]

# ---- sex counts per cohort ----
S_ = R / "data/raw/scg_rhc/processed_data"
def sexes(recs):
    g = [json.load(open(S_ / f"{r}.json", encoding="utf-8")).get("gender", "").strip().lower() for r in recs]; return sum(x == "male" for x in g), sum(x == "female" for x in g)
N["sex_h2"] = "%d male, %d female" % sexes(T.index[T.primary]); N["sex_dense"] = "%d male, %d female" % sexes(D.record[D.dense])
Hw = pd.read_csv(RS / "phase3_h1_windows.csv"); g = Hw[(Hw.input == "patch") & Hw.clean054].groupby("record").size(); h1r = g[g >= 3].index
N["sex_h1"] = "%d male, %d female" % sexes(h1r); allj = [p.stem for p in S_.glob("*.json")]; N["sex_scg_all_proc"] = "%d male, %d female" % sexes(allj)
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]); db = pd.read_csv(X, usecols=["patient_id", "sex"]).drop_duplicates("patient_id")
N["sex_ptbxl"] = f"{int((db.sex == 0).sum()):,} male, {int((db.sex == 1).sum()):,} female (patients)"
ex = pd.read_csv(R / "data/raw/code15/exams.csv", usecols=["exam_id", "is_male"]); pm = pd.read_csv(R / "data/derived/phase2_pool_meta.csv"); pm = pm[pm.src == "code15"]
e = ex.set_index("exam_id").reindex(pm.id); N["sex_code15"] = f"{int(e.is_male.sum()):,} male, {int((~e.is_male.astype(bool)).sum()):,} female (exams)"
N["dpcwp_mean_abs"] = f(abs(pr.dpcwp.mean()), 1); N["h4_max"] = f(Hs[Hs.model == "student base, fold 10"].effect_sd.max(), 1)
def ages(recs):
    a = pd.Series([pd.to_numeric(json.load(open(S_ / f"{r}.json", encoding="utf-8")).get("age"), errors="coerce") for r in recs]); return f"{a.median():.0f} ({a.quantile(.25):.0f}–{a.quantile(.75):.0f})"
N["age_h2"] = ages(T.index[T.primary]); N["age_h1"] = ages(h1r); N["age_dense"] = ages(D.record[D.dense])
dbf = pd.read_csv(X, usecols=["ecg_id", "patient_id", "age", "sex", "strat_fold"]); ag_ = dbf.age.where(dbf.age < 300, 90)
N["age_ptbxl"] = f"{ag_.median():.0f} ({ag_.quantile(.25):.0f}–{ag_.quantile(.75):.0f})"; N["ptbxl_ecgs"] = f"{len(dbf):,}"; N["ptbxl_pat"] = f"{dbf.patient_id.nunique():,}"
ea = pd.read_csv(R / "data/raw/code15/exams.csv", usecols=["exam_id", "age"]).set_index("exam_id").reindex(pm.id).age
N["age_code15"] = f"{ea.median():.0f} ({ea.quantile(.25):.0f}–{ea.quantile(.75):.0f})"; N["code15_n"] = f"{len(pm):,}"
json.dump(N, open(R / "submission/pmea/build/numbers.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False); print(len(N), "numbers")
