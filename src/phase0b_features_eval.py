"""Phase 0b step 2, EVALUATION: v0 (before) vs v1 (after) lead-I features on PTB-XL folds 9-10, run once.

v1 parameters come from results/phase0b_features_dev_choice.json (chosen on folds 1-8 only).
References (PTB-XL+ 1.0.1, algorithms, not human over-reads): Glasgow (Uni-G) lead-I QRS_Dur_I, QT_Int_I, P_DurFull_I,
P_Amp_I; Glasgow and GE 12SL 12-lead (global) QRS, QT, PR; GE 12SL RR for QTc of the references.
Usability rule, fixed before this script was first run: a feature is usable as a within-subject measure only if
Pearson r vs the Glasgow lead-I value >= 0.70 (where a lead-I reference exists) AND split-half ICC(3,1) >= 0.70.
QTc check: every PTB-XL ECG (all folds) with NORM or LNGQT, plus folds 9-10 separately (QT was tuned on folds 1-8).
Usage: .venv/Scripts/python -I src/phase0b_features_eval.py <project root>
"""
import sys, glob, json, ast, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb
from sklearn.metrics import roc_auc_score

R = Path(sys.argv[1])
s = importlib.util.spec_from_file_location("features", R / "src/features.py"); F = importlib.util.module_from_spec(s); s.loader.exec_module(F)
ch = json.loads((R / "results/phase0b_features_dev_choice.json").read_text()); F.set_v1(ch["QF"], ch["QS"], ch["QT"], ch["TF"])
print("v1 parameters:", ch)
X = Path(glob.glob(str(R / "data/raw/ptbxl/x/*/ptbxl_database.csv"))[0]).parent
p = pd.read_csv(X / "ptbxl_database.csv"); p["s"] = p.scp_codes.map(ast.literal_eval)
P = R / "data/raw/ptbxl_plus/features"
ug = pd.read_csv(P / "unig_features.csv", usecols=["ecg_id", "QRS_Dur_I", "QT_Int_I", "P_DurFull_I", "P_Amp_I", "QRS_Dur_Global", "QT_Int_Global", "PR_Int_Global"]).set_index("ecg_id").add_prefix("ug_")
sl = pd.read_csv(P / "12sl_features.csv", usecols=["ecg_id", "QRS_Dur_Global", "QT_Int_Global", "PR_Int_Global", "RR_Mean_Global"]).set_index("ecg_id").add_prefix("sl_")
p = p.join(ug, on="ecg_id").join(sl, on="ecg_id")
has = lambda c: p.s.map(lambda k: c in k)
p["NORM"], p["CRBBB"], p["CLBBB"], p["1AVB"], p["LNGQT"] = has("NORM"), has("CRBBB"), has("CLBBB"), has("1AVB"), has("LNGQT")
rd = lambda fn: wfdb.rdsamp(str(X / fn), channels=[0])[0][:, 0]
FE = ["hr", "pr", "qrs", "qt", "qtc_f", "p_dur", "p_amp", "qrs_ptp"]

def feats(sub, halves=False):
    rows = []
    for fn in sub.filename_hr:
        x = rd(fn); r = {}
        for v in ("v0", "v1"):
            r |= {f"{k}_{v}": val for k, val in F.features(x, v, v).items()}
            if halves:
                r |= {f"{k}_{v}_a": val for k, val in F.features(x[:2500], v, v).items()}
                r |= {f"{k}_{v}_b": val for k, val in F.features(x[2500:], v, v).items()}
        rows.append(r)
    return pd.concat([sub.reset_index(drop=True), pd.DataFrame(rows)], axis=1)

def agree(a, b):
    ok = a.notna() & b.notna(); e = (a - b)[ok]
    return dict(n=int(ok.sum()), bias=e.median(), mae=e.abs().median(), r=np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 10 else dict(n=int(ok.sum()))

def icc31(a, b):
    ok = a.notna() & b.notna(); Y = np.c_[a[ok], b[ok]]; n = len(Y)
    if n < 10: return np.nan, n
    gm = Y.mean(); msr = 2 * ((Y.mean(1) - gm) ** 2).sum() / (n - 1); mse = ((Y - Y.mean(1, keepdims=True) - Y.mean(0) + gm) ** 2).sum() / (n - 1)
    return (msr - mse) / (msr + mse), n

T = feats(p[p.strat_fold >= 9], halves=True)
T["rr_ref"] = T.sl_RR_Mean_Global / 1000
T["ug_qtc_f"] = T.ug_QT_Int_I / T.rr_ref ** (1 / 3)
out = []; L = lambda *a: out.append(" ".join(str(x) for x in a)) or print(*a)
L(f"\nfolds 9-10: {len(T)} ECGs; NORM {T.NORM.sum()}, CRBBB {T.CRBBB.sum()}, CLBBB {T.CLBBB.sum()}, 1AVB {T['1AVB'].sum()}, LNGQT {T.LNGQT.sum()}")
L("\n== QRS duration, NORM median (ms) and why lead I is shorter")
for c in ("qrs_v0", "qrs_v1", "ug_QRS_Dur_I", "ug_QRS_Dur_Global", "sl_QRS_Dur_Global"):
    L(f"  {c}: NORM median {T.loc[T.NORM, c].median():.0f}, all {T[c].median():.0f}, n {T[c].notna().sum()}")
d = (T.ug_QRS_Dur_I - T.ug_QRS_Dur_Global); L(f"  Glasgow lead I minus Glasgow 12-lead: median {d.median():.0f} ms, IQR [{d.quantile(.25):.0f}, {d.quantile(.75):.0f}] (NORM median {d[T.NORM].median():.0f})")
d = (T.ug_QRS_Dur_I - T.sl_QRS_Dur_Global); L(f"  Glasgow lead I minus 12SL 12-lead: median {d.median():.0f} ms, IQR [{d.quantile(.25):.0f}, {d.quantile(.75):.0f}]")
L("\n== Agreement with Glasgow lead-I (or 12-lead where no lead-I value exists)")
AG = {}
for k, ref in (("qrs", "ug_QRS_Dur_I"), ("qt", "ug_QT_Int_I"), ("qtc_f", "ug_qtc_f"), ("p_dur", "ug_P_DurFull_I"), ("p_amp", "ug_P_Amp_I"), ("pr", "ug_PR_Int_Global"), ("hr", None)):
    for v in ("v0", "v1"):
        if ref is None:
            a = agree(T[f"hr_{v}"], 60 / T.rr_ref); ref_ = "60/12SL RR"
        else:
            a = agree(T[f"{k}_{v}"], T[ref]); ref_ = ref
        AG[(k, v)] = a; L(f"  {k} {v} vs {ref_}: " + ", ".join(f"{m} {x:.3f}" if isinstance(x, float) else f"{m} {x}" for m, x in a.items()))
L("\n== Diagnostic separation, folds 9-10 (label vs NORM, AUROC; label median vs NORM median)")
for lab, k in (("CRBBB", "qrs"), ("CLBBB", "qrs"), ("1AVB", "pr"), ("LNGQT", "qtc_f")):
    for c in (f"{k}_v0", f"{k}_v1") + (("ug_QRS_Dur_I",) if k == "qrs" else ()) + (("ug_qtc_f",) if k == "qtc_f" else ()):
        u = (T[lab] | T.NORM) & T[c].notna(); y = T.loc[u, lab]
        L(f"  {lab} {c}: n+ {y.sum()}, NORM {(~y).sum()}, median {T.loc[u & T[lab], c].median():.0f} vs {T.loc[u & T.NORM & ~T[lab], c].median():.0f}, AUROC {roc_auc_score(y, T.loc[u, c]):.3f}" if y.sum() >= 4 else f"  {lab} {c}: n+ {y.sum()} (<4)")
L("\n== Split-half agreement (two 5-s halves of the same recording), folds 9-10")
SH = {}
for k in FE:
    for v in ("v0", "v1"):
        a, b = T[f"{k}_{v}_a"], T[f"{k}_{v}_b"]; ic, n = icc31(a, b); dd = (a - b).dropna()
        SH[(k, v)] = ic; L(f"  {k} {v}: n {n}, ICC(3,1) {ic:.3f}, median |diff| {dd.abs().median():.3f}, SD of diff {dd.std():.3f}, missing (full 10 s) {T[f'{k}_{v}'].isna().mean()*100:.1f}%")
L("\n== QTc (Fridericia) on every PTB-XL ECG with NORM or LNGQT (all folds), v1")
Q = feats(p[p.NORM | p.LNGQT])
Q["ug_qtc_f"] = Q.ug_QT_Int_I / (Q.sl_RR_Mean_Global / 1000) ** (1 / 3)
for nm, sub in (("all folds", Q), ("folds 9-10", Q[Q.strat_fold >= 9]), ("folds 1-8 (QT parameters tuned here)", Q[Q.strat_fold <= 8])):
    for c in ("qtc_f_v0", "qtc_f_v1", "ug_qtc_f"):
        u = sub[c].notna(); y = sub.loc[u, "LNGQT"]
        L(f"  {nm} {c}: NORM median {sub.loc[u & ~sub.LNGQT, c].median():.0f} (n {(~y).sum()}), LNGQT median {sub.loc[u & sub.LNGQT, c].median():.0f} (n {y.sum()}), AUROC {roc_auc_score(y, sub.loc[u, c]):.3f}, missing {(~u).mean()*100:.1f}%")
    a = agree(sub.qtc_f_v1, sub.ug_qtc_f); L(f"  {nm} qtc_f_v1 vs Glasgow lead-I QTc: " + ", ".join(f"{m} {x:.3f}" if isinstance(x, float) else f"{m} {x}" for m, x in a.items()))
L("\n== Usability verdict (rule fixed before first run: r vs Glasgow lead I >= 0.70 where a lead-I reference exists, AND split-half ICC >= 0.70), v1")
for k in FE:
    r = AG.get((k, "v1"), {}).get("r", np.nan); ic = SH[(k, "v1")]
    lead_ref = k in ("qrs", "qt", "qtc_f", "p_dur", "p_amp")
    ok = (ic >= .7) and ((r >= .7) if lead_ref else True)
    L(f"  {k}: r {r:.2f}{'' if lead_ref else ' (no lead-I reference; 12-lead or RR reference only)'}, ICC {ic:.2f} -> {'USABLE' if ok else 'NOT USABLE'}")
T.drop(columns=["s"]).to_csv(R / "results/phase0b_features_eval_folds9_10.csv", index=False)
(R / "results/phase0b_features_eval.txt").write_text("\n".join(out) + "\n", encoding="utf8")
