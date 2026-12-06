"""Figures for the PMEA manuscript (vector PDF + PNG for the Word file). Greyscale-safe: marker shape/fill and line style
carry every distinction; no colour-only encoding. Usage: .venv/Scripts/python -I submission/pmea/build/make_figs.py <project root>"""
import sys, ast, json, re
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

R = Path(sys.argv[1]); RS = R / "results"; OUT = R / "submission/pmea"; N = json.load(open(OUT / "build/numbers.json", encoding="utf-8"))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": .6, "pdf.fonttype": 42})
CM = 1 / 2.54
J = lambda *lines: "\n".join(lines)
def save(fig, n):
    fig.savefig(OUT / f"figure{n}.pdf", bbox_inches="tight"); fig.savefig(OUT / f"build/figure{n}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------- Figure 1: flow ----------
fig, ax = plt.subplots(figsize=(17 * CM, 13 * CM)); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
def box(x, y, w, h, t, bold=False, fill="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fill, ec="black", lw=.7))
    ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=5.8, weight="bold" if bold else "normal")
def arr(x1, y1, x2, y2): ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", lw=.6, color="black", shrinkA=0, shrinkB=0))
nS = [N[k] for k in N if re.fullmatch(r"n_S\d+", k)]
box(25, 92, 50, 6, "SCG-RHC (PhysioNet): 73 patients, 83 right-heart catheterizations", True, "#e6e6e6")
box(1, 76, 30, 9, J("Study 2, paired (H2)", "26 vasodilator procedures")); arr(50, 92, 16, 85)
box(1, 61, 30, 11, J("Excluded before ECG read: 2", "TRM199: coarse alignment,", "implausible PCWP", "TRM235: no on-drug PCWP")); arr(16, 76, 16, 72)
box(1, 49, 30, 8, J("24 candidate pairs", "(rhythm over-read: 144 strips)")); arr(16, 61, 16, 57)
box(1, 35, 30, 10, J("Excluded: 2", "rhythm class changed (TRM166)", "<3 clean windows (TRM243)")); arr(16, 49, 16, 45)
box(1, 22, 30, 9, J(f"H2 primary: {N['n_primary']} patients", f"({N['sex_h2']})"), True, "#e6e6e6"); arr(16, 35, 16, 31)
box(1, 3, 30, 14, J(f"Sensitivity sets S1–S12:", f"n {min(nS)}–{max(nS)}", "Dense PA-pressure set:", f"20 eligible, 1 excluded (rhythm) -> {N['n_dense']}")); arr(16, 22, 16, 17)
box(35, 76, 30, 9, J("Study 2, baseline (H1)", "73 first procedures", "TRM199 excluded -> 72")); arr(50, 92, 50, 85)
box(35, 60, 30, 12, J("Missing: 10", "no baseline wedge timestamp: 3", "<3 clean patch windows: 7")); arr(50, 76, 50, 72)
box(35, 46, 30, 9, J(f"H1: {N['h1_15_n']} patients", f"({N['sex_h1']})"), True, "#e6e6e6"); arr(50, 60, 50, 55)
box(69, 76, 30, 9, J("Study 1 (flow), SCG-RHC arm", "73 first procedures")); arr(50, 92, 84, 85)
box(69, 61, 30, 11, J("Excluded: 2", "ventricular assist device: 1", "systemic right ventricle: 1")); arr(84, 76, 84, 72)
box(69, 47, 30, 9, J(f"Lead II cohort: {N['s1_scg_l_n']}", "(no usable lead II: 10)")); arr(84, 61, 84, 56)
box(69, 32, 30, 10, J(f"Primary cohort (I, II, V1): {N['s1_scg_p_n']}", "(lead I or V1 missing", "or failing QC: 24)")); arr(84, 47, 84, 42)
box(35, 3, 64, 24, J("Overlap between studies (same patients; not independent replication)",
                     "H2 primary (22): 20 also in Study 1 lead II cohort, 14 in its primary cohort",
                     "H1 (62): 52 in Study 1 lead II cohort, 32 in its primary cohort",
                     "Dense (19): 17 in Study 1 lead II cohort, 13 in its primary cohort",
                     "Study 1 used the Mac-Lab ECG at catheterization;", "Study 2 used the chest patch.",
                     "Pressure (Study 2) and flow (Study 1) effects are not pooled."))
save(fig, 1)

# ---------- Figure 2: (a) diagnosis contrasts, (b) paired change ----------
fig = plt.figure(figsize=(17 * CM, 8.5 * CM)); a = fig.add_axes([.08, .3, .38, .62]); b = fig.add_axes([.6, .3, .38, .62])
H = pd.read_csv(RS / "phase2_h4_student.csv"); labs = ["LVH", "LAO/LAE", "AFIB", "CLBBB", "LVOLT"]
sty = {"student base, fold 10": ("o", "black", "Student (lead I), fold 10"), "teacher bp, fold 10": ("s", "white", "Teacher (12-lead), fold 10"),
       "teacher bp, all PTB-XL": ("^", "#888888", "Teacher (12-lead), all PTB-XL")}
for j, (m, (mk, fc, lab)) in enumerate(sty.items()):
    d = H[H.model == m].set_index("label").reindex(labs); y = np.arange(len(labs))[::-1] + (1 - j) * .22
    a.errorbar(d.effect_sd, y, xerr=[d.effect_sd - d.lo, d.hi - d.effect_sd], fmt=mk, mfc=fc, mec="black", ecolor="black", elinewidth=.6, capsize=1.5, ms=4, label=lab)
a.axvline(0, color="black", lw=.5, ls=":"); a.set_yticks(np.arange(len(labs))[::-1]); a.set_yticklabels(labs)
a.set_xlabel(J("Difference from NORM reference", "(SD of each model's output in NORM ECGs)")); a.set_title("(a) Diagnosis contrasts, PTB-XL", loc="left", fontsize=8)
a.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(.5, -.3), ncol=2)
S = pd.read_csv(RS / "posthoc2_p3_scatter.csv", index_col=0); cls = pd.read_csv(RS / "step7_pairs.csv").set_index("record").cls_bl.reindex(S.index)
mk = {"sinus": ("o", "white"), "ventricular-paced": ("s", "black"), "AF/flutter": ("^", "#888888")}
for c_, (m_, fc) in mk.items():
    k = cls == c_; b.scatter(S.dpcwp[k], S.d_logit[k], marker=m_, facecolor=fc, edgecolor="black", s=22, lw=.6, label=c_, zorder=3)
k = ~cls.isin(mk); b.scatter(S.dpcwp[k], S.d_logit[k], marker="D", facecolor="white", edgecolor="black", s=18, lw=.6, label="other", zorder=3)
f0 = sm.OLS(S.d_logit, sm.add_constant(S.dpcwp)).fit(); xs = np.linspace(S.dpcwp.min(), S.dpcwp.max(), 50); pr = f0.get_prediction(sm.add_constant(xs)).summary_frame(alpha=.05)
b.plot(xs, pr["mean"], color="black", lw=.8); b.fill_between(xs, pr.mean_ci_lower, pr.mean_ci_upper, color="#cccccc", lw=0, zorder=1)
b.axhline(0, color="black", lw=.4, ls=":"); b.axvline(0, color="black", lw=.4, ls=":")
b.set_xlabel("ΔPCWP, on-drug minus baseline (mmHg)"); b.set_ylabel(J("Δ score, on-drug minus baseline", "(logit)"))
b.set_title(f"(b) Paired change, H2 primary set (n = {N['n_primary']})", loc="left", fontsize=8)
b.legend(fontsize=6, frameon=False, loc="upper left", title="Rhythm", title_fontsize=6)
b.text(.5, -.3, J("Line and band: unadjusted OLS with 95% CI.", f"Adjusted slope (primary model) b = {N['b_primary']} logit/mmHg", f"(95% CI {N['bci_primary']})"),
       transform=b.transAxes, ha="center", va="top", fontsize=6)
save(fig, 2)

# ---------- Figure 3: (a) score by rhythm/structure, (b) dense betas ----------
fig = plt.figure(figsize=(17 * CM, 8.5 * CM)); a = fig.add_axes([.08, .34, .5, .56]); b = fig.add_axes([.68, .34, .3, .56])
M = pd.read_csv(RS / "phase2_eval_predictions.csv"); c = M.scp_codes.map(ast.literal_eval)
sin = c.map(lambda d: "SR" in d and not ({"PACE", "AFIB", "AFLT"} & set(d)))
grp = [(J("PTB-XL", "sinus,", "NORM"), M.loc[sin & M.NORMref, "s_base_PCWP>15"]),
       (J("PTB-XL", "sinus,", "structural"), M.loc[sin & M[["LVH", "LAO/LAE", "CLBBB", "LVOLT"]].any(axis=1), "s_base_PCWP>15"]),
       (J("PTB-XL", "AF/", "flutter"), M.loc[c.map(lambda d: ("AFIB" in d or "AFLT" in d) and "PACE" not in d), "s_base_PCWP>15"]),
       (J("PTB-XL", "paced", ""), M.loc[c.map(lambda d: "PACE" in d), "s_base_PCWP>15"])]
Sb = pd.read_csv(RS / "posthoc_ph2_scg_baseline.csv", index_col=0)
grp += [(J("SCG-RHC", "patch,", "sinus"), Sb.patch[Sb["class"] == "sinus"].dropna()), (J("SCG-RHC", "patch,", "AF/flutter"), Sb.patch[Sb["class"] == "AF/flutter"].dropna()),
        (J("SCG-RHC", "patch,", "V-paced"), Sb.patch[Sb["class"] == "ventricular-paced"].dropna())]
a.boxplot([g[1].values for g in grp[:4]], positions=range(4), widths=.5, showfliers=False, medianprops=dict(color="black"), whiskerprops=dict(lw=.6), boxprops=dict(lw=.6), capprops=dict(lw=.6))
rng = np.random.default_rng(1)
for i, (_, v) in enumerate(grp[4:], start=4):
    a.scatter(i + rng.uniform(-.12, .12, len(v)), v, marker="o", facecolor="white", edgecolor="black", s=14, lw=.6); a.hlines(np.median(v), i - .25, i + .25, color="black", lw=1.2)
a.axhline(np.log(.46 / .54), color="black", lw=.6, ls="--"); a.text(6.45, np.log(.46 / .54) + .05, "threshold", fontsize=6, ha="right")
a.set_xticks(range(len(grp))); a.set_xticklabels([J(g[0], f"(n {len(g[1]):,})") for g in grp], fontsize=5.6)
a.set_ylabel(J("Student score at rest", "(logit, PCWP > 15 mmHg)")); a.set_title("(a) Score by rhythm and structural label (post hoc)", loc="left", fontsize=8)
B = pd.read_csv(RS / "phase3_dense_betas.csv").sort_values("beta"); y = np.arange(len(B))
b.scatter(B.beta, y, marker="o", facecolor="white", edgecolor="black", s=14, lw=.6); b.axvline(0, color="black", lw=.5, ls=":")
m_, lo, hi = [float(v.replace("−", "-")) for v in [N["dense_b"]] + N["dense_ci"].split(" to ")]
b.errorbar(m_, -1.5, xerr=[[m_ - lo], [hi - m_]], fmt="D", color="black", ms=4, capsize=2, lw=.8); b.set_yticks([]); b.set_ylim(-3, len(B))
b.set_xlabel(J("β per patient", "(logit per within-patient SD of PAM)")); b.set_title(J("(b) Dense PA-pressure tracking", f"({N['dense_np']} patients; diamond: mean, 95% CI)"), loc="left", fontsize=8)
save(fig, 3)

# ---------- Figure 4: Study 1 condensed ----------
def parse(s): v = [float(x.replace("−", "-")) for x in re.findall(r"[−\-]?\d+\.?\d*", s)]; return v[0], v[2], v[3]
fig = plt.figure(figsize=(17 * CM, 6 * CM)); a = fig.add_axes([.22, .2, .28, .68]); b = fig.add_axes([.7, .2, .28, .68])
rows = [("CO, ECG vs HR (L/min)", N["s1_mim_co_dmae_full"], .10), ("log(PAPi), ECG vs HR", N["s1_mim_papi_dmae_full"], .05)]
for i, (lab, s, ses) in enumerate(rows):
    e, l, h = parse(s); a.errorbar(e, i, xerr=[[e - l], [h - e]], fmt="o", color="black", ms=4, capsize=2, lw=.8); a.vlines(ses, i - .3, i + .3, color="black", lw=.8, ls="--")
a.axvline(0, color="black", lw=.5, ls=":"); a.set_yticks(range(2)); a.set_yticklabels([r[0] for r in rows]); a.set_ylim(-.7, 1.7)
a.set_xlabel("MAE improvement (positive = ECG better)"); a.set_title(f"(a) MIMIC-III locked test ({N['s1_mim_co_pat']} patients, CO)", loc="left", fontsize=8)
a.text(.98, .02, "dashed: retrospective benchmark", transform=a.transAxes, ha="right", fontsize=5.5)
rows = [("ECG vs HR", N["s1_vdb_co_dr_full"]), ("ECG + time vs time", N["s1_vdb_co_ETvT_full"]), ("ECG + arterial vs ECG", N["s1_vdb_A_vs_E_full"])]
for i, (lab, s) in enumerate(rows):
    e, l, h = parse(s); b.errorbar(e, i, xerr=[[e - l], [h - e]], fmt=["o", "s", "^"][i], mfc=["black", "white", "#888888"][i], mec="black", ecolor="black", ms=4, capsize=2, lw=.8)
b.axvline(0, color="black", lw=.5, ls=":"); b.set_yticks(range(3)); b.set_yticklabels([r[0] for r in rows]); b.set_ylim(-.7, 2.7); b.invert_yaxis()
b.set_xlabel("Δ within-patient trend r, CO"); b.set_title(f"(b) VitalDB ({N['s1_vdb_co_cases']} cases)", loc="left", fontsize=8)
save(fig, 4); print("figures 1-4 written")
