"""Phase 3 analyses on SCG-RHC exactly as in prereg/analysis_plan.md section 3 (H2, H2-arm, dense, H1), with the
implementation details of prereg/deviations.md item 10. Seeds 20261205 (deviations 10 C1).
Inputs: results/phase3_pair_windows.csv, phase3_dense_windows.csv, phase3_h1_windows.csv, phase3_h1_cohort.csv,
results/step7_pairs.csv, step7_dense.csv, scg_vasodilator_pairs.csv.
Usage: .venv/Scripts/python -I src/phase3_analysis.py <project root>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

R = Path(sys.argv[1]); SEED = 20261205; NB = 2000; NP = 10000
W = pd.read_csv(R / "results/phase3_pair_windows.csv"); T = pd.read_csv(R / "results/step7_pairs.csv").set_index("record")
P = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")
out = []; say = lambda *a: out.append(" ".join(str(x) for x in a))

# ---------------- state values ----------------
def states(inp, col, win, cols=("logit", "hr")):
    d = W[(W.input == inp) & W[col] & (W.in60 if win == "in60" else True)]
    g = d.groupby(["record", "state"])[list(cols)].median().unstack()
    o = pd.DataFrame({f"d_{c}": g[c]["on-drug"] - g[c]["baseline"] for c in cols})
    for c in cols: o[f"{c}_bl"], o[f"{c}_vi"] = g[c]["baseline"], g[c]["on-drug"]
    return o
def design(rec, sv):
    d = sv.reindex(rec).copy(); d["dpcwp"] = P.loc[rec, "d"].values; d["pcwp_bl"] = P.loc[rec, "bl"].values
    d["elapsed"] = ((P.loc[rec, "t_vi"] - P.loc[rec, "t_bl"]) / 60).values; return d
COV = ["d_hr", "pcwp_bl", "elapsed"]
def h2(d, y="d_logit"):
    X = sm.add_constant(d[["dpcwp"] + COV]); f = sm.OLS(d[y], X).fit(); ci = f.conf_int().loc["dpcwp"]
    return f, dict(n=len(d), b=f.params["dpcwp"], lo=ci[0], hi=ci[1], p=f.pvalues["dpcwp"], se_hc3=f.get_robustcov_results("HC3").bse[1],
                   p_hc3=f.get_robustcov_results("HC3").pvalues[1])
def partial_r(d, y="d_logit"):
    Xc = sm.add_constant(d[COV]).values
    ry = d[y].values - Xc @ np.linalg.lstsq(Xc, d[y].values, rcond=None)[0]; rx = d.dpcwp.values - Xc @ np.linalg.lstsq(Xc, d.dpcwp.values, rcond=None)[0]
    return np.corrcoef(ry, rx)[0, 1]
def boot(d, fn):
    rng = np.random.default_rng(SEED); v = []
    for _ in range(NB):
        s = d.iloc[rng.integers(0, len(d), len(d))]
        try: v.append(fn(s))
        except Exception: pass
    v = np.array(v, float); v = v[np.isfinite(v)]; return np.percentile(v, 2.5), np.percentile(v, 97.5), len(v)

SETS = {"primary": ("patch", "clean054", "in60"), "S3 Mac-Lab lead I": ("leadI", "clean054", "in60"), "S4 +/-120 s": ("patch", "clean054", "all"),
        "S8 c = 0.82": ("patch", "clean082", "in60"), "S11 literal wrap rule": ("patch", "clean054_literal", "in60")}
SV = {k: states(*v) for k, v in SETS.items()}
names = ["primary"] + [c for c in T.columns if c.startswith("S") and c[1].isdigit()]

# ---------------- H2 primary ----------------
prim = design(T.index[T.primary], SV["primary"]); assert prim[["d_logit", "d_hr"]].notna().all().all()
f, r0 = h2(prim); pr = partial_r(prim); pr_ci = boot(prim, partial_r)
say("=== H2 primary (patch, primary set, +/-60 s, c 0.54) ===")
say(f"n {r0['n']}; b {r0['b']:.4f} logit/mmHg, 95% CI {r0['lo']:.4f} to {r0['hi']:.4f} (t, df {r0['n'] - 5}); p {r0['p']:.4f}; HC3 SE {r0['se_hc3']:.4f}, p {r0['p_hc3']:.4f}")
say(f"partial r {pr:.3f} (bootstrap 95% CI {pr_ci[0]:.3f} to {pr_ci[1]:.3f}; {pr_ci[2]} valid resamples)")
say(f.summary().tables[1].as_text())
claim = r0["lo"] > 0
say("Tracking claim (b > 0 with 95% CI excluding 0):", "MET" if claim else ("NOT MET: significant NEGATIVE b ('changes opposite to pressure')" if r0["hi"] < 0 else "NOT MET: not detected at this n"))
rho = lambda d, a: stats.spearmanr(d[a], d.dpcwp)[0]
rl, rh = rho(prim, "d_logit"), rho(prim, "d_hr"); dci = boot(prim, lambda s: rho(s, "d_logit") - rho(s, "d_hr"))
say(f"HR-only comparison: rho(dlogit, dPCWP) {rl:.3f}; rho(d HR-only model, dPCWP) = rho(dHR, dPCWP) {rh:.3f}; difference {rl - rh:.3f} (paired bootstrap 95% CI {dci[0]:.3f} to {dci[1]:.3f})",
    "-> superiority over HR shown" if (dci[0] > 0 or dci[1] < 0) and rl - rh > 0 else "-> superiority over HR not shown")
# mixed model
st = []
for rec in prim.index:
    for s_, pc, el in (("bl", P.loc[rec, "bl"], 0.0), ("vi", P.loc[rec, "vi"], prim.loc[rec, "elapsed"])):
        st.append(dict(patient=rec, logit=prim.loc[rec, f"logit_{s_}"], hr=prim.loc[rec, f"hr_{s_}"], pcwp=pc, elapsed=el))
st = pd.DataFrame(st); mm = smf.mixedlm("logit ~ pcwp + hr + elapsed", st, groups=st.patient).fit(reml=True)
ci = mm.conf_int().loc["pcwp"]; say(f"Mixed model (REML, 2 rows x {len(prim)}): PCWP coef {mm.params['pcwp']:.4f} (95% CI {ci[0]:.4f} to {ci[1]:.4f}); converged {mm.converged}")
say(f"Descriptive: dPCWP mean {prim.dpcwp.mean():.2f} (SD {prim.dpcwp.std():.2f}); dlogit mean {prim.d_logit.mean():.3f} (SD {prim.d_logit.std():.3f}); dHR mean {prim.d_hr.mean():.2f} bpm (SD {prim.d_hr.std():.2f})")
prim.round(4).to_csv(R / "results/phase3_h2_primary_rows.csv")

# ---------------- sensitivity sets ----------------
rows = []
for nm in names:
    sv = SV.get(nm, SV["primary"]) if nm != "primary" else SV["primary"]
    for k in SETS:
        if nm.startswith(k.split(" ")[0] + " ") and k != "primary": sv = SV[k]
    d = design(T.index[T[nm]], sv); d = d.dropna(subset=["d_logit", "d_hr"])
    _, r = h2(d); rows.append(dict(set=nm, **r, partial_r=partial_r(d), rho_dlogit=rho(d, "d_logit"), rho_dhr=rho(d, "d_hr")))
Sx = pd.DataFrame(rows); Sx.to_csv(R / "results/phase3_h2_sets.csv", index=False)
say("", "=== H2 sensitivity sets (primary model) ===", Sx.round(4).to_string(index=False))
sg = np.sign(r0["b"]); keep = {k: np.sign(Sx.set_index("set").loc[k, "b"]) == sg for k in ("S1 traceable patch", "S2 systemic only", "S3 Mac-Lab lead I", "S4 +/-120 s")}
say("Robustness (b keeps its sign in S1, S2, S3, S4):", keep, "->", "ROBUST" if all(keep.values()) else "NOT ROBUST")

# ---------------- H2-arm ----------------
say("", "=== H2-arm (patch, +/-60 s, c 0.54) ===")
def arm(setname):
    rec = T.index[T[setname]]; A = states("patch", "clean054", "in60", cols=("hr", "qt", "qrs_ptp", "pc1", "pc2", "pc3", "pc4"))
    d = design(rec, A); res = {}
    for ftr in ("qt", "qrs_ptp"):
        dd = d.dropna(subset=[f"d_{ftr}", "d_hr"]); _, r = h2(dd, f"d_{ftr}"); res[ftr] = dict(n=r["n"], b=r["b"], lo=r["lo"], hi=r["hi"], p=r["p"], missing=", ".join(set(rec) - set(dd.index)))
    dd = d.dropna(subset=[f"d_pc{k}" for k in range(1, 5)] + ["d_hr"]); n = len(dd)
    Xr = sm.add_constant(dd[COV]).values; Xf = np.c_[Xr, dd[[f"d_pc{k}" for k in range(1, 5)]].values]; y = dd.dpcwp.values
    def Fstat(yy):
        rr = yy - Xr @ np.linalg.lstsq(Xr, yy, rcond=None)[0]; rf = yy - Xf @ np.linalg.lstsq(Xf, yy, rcond=None)[0]
        return ((rr @ rr - rf @ rf) / 4) / ((rf @ rf) / (n - Xf.shape[1]))
    F0 = Fstat(y); fit = Xr @ np.linalg.lstsq(Xr, y, rcond=None)[0]; e = y - fit; rng = np.random.default_rng(SEED)
    Fp = np.array([Fstat(fit + rng.permutation(e)) for _ in range(NP)])
    res["ecgfounder_4pc"] = dict(n=n, F=F0, df=f"4, {n - Xf.shape[1]}", p=(1 + (Fp >= F0).sum()) / (1 + NP), p_param=1 - stats.f.cdf(F0, 4, n - Xf.shape[1]), missing=", ".join(set(rec) - set(dd.index)))
    R_ = pd.DataFrame(res).T; R_["p_holm"] = multipletests(R_.p.astype(float), method="holm")[1]; return R_
for nm in ("primary", "S1 traceable patch"):
    a = arm(nm); a.to_csv(R / f"results/phase3_arm_{nm.split(' ')[0]}.csv"); say(f"-- {nm}"); say(a.to_string())

# ---------------- dense ----------------
say("", "=== Dense PA-pressure tracking (student, patch; secondary) ===")
D = pd.read_csv(R / "results/phase3_dense_windows.csv"); Dn = pd.read_csv(R / "results/step7_dense.csv").set_index("record")
def ns_basis(x, knots):
    K = len(knots); dk = lambda k: (np.clip(x - knots[k], 0, None) ** 3 - np.clip(x - knots[-1], 0, None) ** 3) / (knots[-1] - knots[k])
    return np.c_[x, np.column_stack([dk(k) - dk(K - 2) for k in range(K - 2)])]
def dense(keep_col, press="pam", time="spline"):
    B = []
    for rec in Dn.index[Dn[keep_col]]:
        d = D[(D.record == rec) & D.clean054 & D[press].notna()].sort_values("t"); tm = (d.t.values - d.t.values.mean()) / 60
        z = (d[press] - d[press].mean()) / d[press].std()
        Tb = ns_basis(tm, np.quantile(tm, [0, .25, .5, .75, 1])) if time == "spline" else np.c_[tm, tm ** 2]
        X = np.c_[np.ones(len(d)), z, d.hr.values, Tb]; b = np.linalg.lstsq(X, d.logit.values, rcond=None)[0]
        B.append(dict(record=rec, n_windows=len(d), beta=b[1]))
    B = pd.DataFrame(B); t_ = stats.ttest_1samp(B.beta, 0); m, se = B.beta.mean(), B.beta.std(ddof=1) / np.sqrt(len(B))
    q = stats.t.ppf(.975, len(B) - 1)
    return B, dict(n_patients=len(B), n_windows=int(B.n_windows.sum()), mean_beta=m, lo=m - q * se, hi=m + q * se, t=t_.statistic, p=t_.pvalue)
dres = []
for lab, kc, pr_, tm_ in (("dense primary (PAM, spline)", "dense", "pam", "spline"), ("quadratic time", "dense", "pam", "quad"), ("PAD", "dense", "pad", "spline"),
                         ("D1 nitroprusside", "D1 nitroprusside", "pam", "spline"), ("D2 traceable patch", "D2 traceable patch", "pam", "spline")):
    B, r = dense(kc, pr_, tm_); dres.append(dict(analysis=lab, **r))
    if lab.startswith("dense primary"): B.to_csv(R / "results/phase3_dense_betas.csv", index=False)
dres = pd.DataFrame(dres); dres.to_csv(R / "results/phase3_dense.csv", index=False); say(dres.round(4).to_string(index=False))

# ---------------- H1 ----------------
say("", "=== H1 baseline discrimination (secondary) ===")
H = pd.read_csv(R / "results/phase3_h1_cohort.csv").set_index("record"); Hw = pd.read_csv(R / "results/phase3_h1_windows.csv")
def h1vals(inp, col):
    d = Hw[(Hw.input == inp) & Hw[col]]; g = d.groupby("record").agg(n=("logit", "size"), logit=("logit", "median"), hr=("hr", "median"))
    return g[g.n >= 3]
def lopo(d, feats):
    p = np.empty(len(d))
    for i in range(len(d)):
        tr = d.drop(d.index[i]); m = sm.Logit(tr.y, sm.add_constant(tr[feats], has_constant="add")).fit(disp=0)
        p[i] = m.predict(sm.add_constant(d[feats], has_constant="add").iloc[[i]]).iloc[0]
    return p
def auc_ci(y, s, rng):
    v = []
    for _ in range(NB):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() != y[i].max(): v.append(roc_auc_score(y[i], s[i]))
    return np.percentile(v, [2.5, 97.5])
h1rows = []
for lab, inp, col in (("patch (primary)", "patch", "clean054"), ("patch, W not applied", "patch", "clean054_noW"), ("Mac-Lab lead I (sensitivity)", "leadI", "clean054")):
    g = h1vals(inp, col); d = H.join(g, how="inner").dropna(subset=["logit", "hr", "age", "pcwp"])
    say(f"-- {lab}: n {len(d)} of {len(H)}; missing: {', '.join(sorted(set(H.index) - set(d.index)))}")
    say(f"   Spearman rho(logit, PCWP) {stats.spearmanr(d.logit, d.pcwp)[0]:.3f}")
    ps = []
    for thr in (15, 18):
        d = d.assign(y=(d.pcwp > thr).astype(int)); y = d.y.values; rng = np.random.default_rng(SEED)
        a = roc_auc_score(y, d.logit); ci = auc_ci(y, d.logit.values, rng); p = stats.mannwhitneyu(d.logit[y == 1], d.logit[y == 0], alternative="two-sided").pvalue
        ph, pd_ = lopo(d, ["hr"]), lopo(d, ["hr", "age", "male"]); a_h, a_d = roc_auc_score(y, ph), roc_auc_score(y, pd_)
        rng = np.random.default_rng(SEED); dv = []
        for _ in range(NB):
            i = rng.integers(0, len(y), len(y))
            if y[i].min() != y[i].max(): dv.append(roc_auc_score(y[i], d.logit.values[i]) - roc_auc_score(y[i], pd_[i]))
        h1rows.append(dict(input=lab, threshold=f">{thr}", n=len(d), n_pos=int(y.sum()), auroc=a, lo=ci[0], hi=ci[1], p_mw=p,
                           auroc_hr=a_h, auroc_hr_age_sex=a_d, d_auroc_vs_hr_age_sex=a - a_d, d_lo=np.percentile(dv, 2.5), d_hi=np.percentile(dv, 97.5)))
H1r = pd.DataFrame(h1rows)
for lab in H1r.input.unique():
    k = H1r.input == lab; H1r.loc[k, "p_holm"] = multipletests(H1r.loc[k, "p_mw"], method="holm")[1]
H1r.to_csv(R / "results/phase3_h1.csv", index=False); say(H1r.round(4).to_string(index=False))
print("\n".join(out)); (R / "results/phase3_results.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
