"""Plan section 7 step 7 (after reader-1 labels were committed at a5bf4d9): join the over-read key, apply the rhythm
rules (plan section 6; deviations items 6, 8, 9), run the frozen clean-window check (plan 2.2) on SCG-RHC ECG windows,
and fix the final n of every pair set. NO model, feature or embedding is computed; no pressure value is used except the
PA-like window flags already computed in Phase 0b (results/phase0b_pa_windows.csv) for the dense set.

Clean-window check: the exact functions of src/prereg_clean_thresholds.py (flat_run_s, stats, comp; executed from that
file's text), on the processed 500 Hz signal of each window, as stored (no filter, no polarity change):
  F flat run <= 1.0 s; H >= 4 R peaks (src/features.py v1) and HR 30-180; C median beat-template r >= c (0.54; 0.82 S8);
  W (patch only): no |sample| > 200 mV (processed = raw counts x 1e-6, so this is |raw| > 2e8 counts; Phase 0b).
  A window containing any non-finite sample fails (the frozen code cannot evaluate it; count reported).
Deviations item 10A: W is not applied to TRM267 (steady DC offset); S11 applies it literally.
Windows (plan 2.1): the 12 non-overlapping 10-s windows [t-60+10k, t-50+10k) around wedge time t, kept only if entirely
inside the recording; S4: the 24 windows of +/-120 s. A state needs >= 3 clean windows.
Rhythm: state class = majority of its 3 strips' labels (labels_reader1_v2.csv; "other" class = other + other_text),
  uninterpretable strips ignored; no majority or no interpretable strip -> uninterpretable. A pair is rhythm-concordant
  if both states are interpretable and equal.
Usage: .venv/Scripts/python -I src/step7_final_n.py <project root>
Writes results/step7_pairs.csv, results/step7_windows.csv, results/step7_dense.csv, results/step7_final_n.txt.
"""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, wfdb
from scipy.signal import butter, sosfiltfilt

R = Path(sys.argv[1]); S = R / "data/raw/scg_rhc/processed_data"
s_ = importlib.util.spec_from_file_location("features", R / "src/features.py"); F = importlib.util.module_from_spec(s_); s_.loader.exec_module(F)
src = (R / "src/prereg_clean_thresholds.py").read_text(encoding="utf-8")
ns = dict(np=np, F=F, FS=F.FS, BP=butter(2, [.5, 40], "band", fs=F.FS, output="sos"), sosfiltfilt=sosfiltfilt)
exec(compile(src[src.index("def flat_run_s"):src.index("# ---- PTB-XL")], "prereg_clean_thresholds", "exec"), ns)
flat_run_s, stats = ns["flat_run_s"], ns["stats"]; FS = 500

PAIRS = ["TRM152-RHC1", "TRM158-RHC2", "TRM163-RHC1", "TRM164-RHC1", "TRM198-RHC1", "TRM248-RHC1", "TRM254-RHC1",
         "TRM255-RHC1", "TRM268-RHC1", "TRM278-RHC1", "TRM166-RHC1", "TRM172-RHC1", "TRM181-RHC1", "TRM215-RHC1",
         "TRM234-RHC1", "TRM243-RHC1", "TRM267-RHC1", "TRM272-RHC1", "TRM273-RHC1", "TRM274-RHC1", "TRM276-RHC1",
         "TRM279-RHC1", "TRM203-RHC1", "TRM253-RHC1"]
DROP = {"S1": ["TRM158", "TRM234", "TRM243", "TRM267", "TRM276", "TRM279"], "S2": ["TRM203", "TRM253"],
        "S3list": ["TRM166", "TRM215", "TRM234", "TRM267", "TRM278", "TRM279"], "S5": ["TRM163", "TRM158", "TRM267"], "S6": ["TRM203"]}
DENSE = ["TRM152", "TRM158", "TRM163", "TRM164", "TRM198", "TRM254", "TRM255", "TRM268", "TRM278",
         "TRM166", "TRM172", "TRM181", "TRM215", "TRM234", "TRM243", "TRM272", "TRM273", "TRM274", "TRM276", "TRM279"]
NIPRIDE = ["TRM152", "TRM158", "TRM163", "TRM164", "TRM198", "TRM254", "TRM255", "TRM268", "TRM278"]
D2DROP = ["TRM158", "TRM234", "TRM243", "TRM276", "TRM279"]
pt = lambda r: r[:6]

# ---------------- rhythm ----------------
K = pd.read_csv(R / "overread/KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv")
L = pd.read_csv(R / "overread/labels_reader1_v2.csv", dtype=str); C1 = pd.read_csv(R / "overread/reader1_confidence.csv", dtype=str)
X2 = pd.read_csv(R / "overread/changes_v2.csv", dtype=str)
conf = C1.set_index("strip_id").confidence.copy(); conf.update(X2.set_index("strip_id").confidence)
K = K.merge(L, on="strip_id"); K["conf"] = K.strip_id.map(conf)
K["cls"] = np.where(K.rhythm == "other", "other: " + K.other_text.fillna("").str.strip().str.lower(), K.rhythm)
assert len(K) == 144 and K.conf.isin(["high", "low"]).all()
def state_class(g):
    c = g.cls[g.cls != "uninterpretable"]; vc = c.value_counts()
    if len(c) == 0: return pd.Series(dict(state_cls="uninterpretable", mixed=False, no_interp=True))
    top = vc.index[0] if (len(vc) == 1 or vc.iloc[0] > vc.iloc[1]) else "uninterpretable"
    return pd.Series(dict(state_cls=top, mixed=c.nunique() > 1, no_interp=False))
ST = K.groupby(["record", "state"]).apply(state_class).reset_index()
ST = ST.merge(K.groupby(["record", "state"]).agg(strips=("cls", lambda s: " | ".join(s)), any_low=("conf", lambda s: (s == "low").any())).reset_index())

# ---------------- clean windows ----------------
P = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")
def win_stats(rec, a, chan, patch):
    x = wfdb.rdsamp(str(S / rec), sampfrom=int(a * FS), sampto=int(a * FS) + 10 * FS, channel_names=[chan])[0][:, 0]
    o = dict(nonfinite=not np.isfinite(x).all())
    if o["nonfinite"]: return o | dict(flat_s=np.nan, n_beats=0, hr=np.nan, tcorr=np.nan, wrap=False)
    return o | stats(x, flat_run_s(x, FS)) | dict(wrap=bool(patch and np.abs(x).max() > 200))
W = []
for rec in PAIRS:
    h = wfdb.rdheader(str(S / rec)); dur = h.sig_len / FS
    for st, col in (("baseline", "t_bl"), ("on-drug", "t_vi")):
        t = float(P.loc[rec, col])
        for k in range(24):
            a = t - 120 + 10 * k
            if a < 0 or a + 10 > dur: continue
            for chan, inp in (("patch_ECG", "patch"), ("ECG_lead_I", "leadI")):
                if chan not in h.sig_name: continue
                W.append(dict(record=rec, state=st, input=inp, start=a, in60=(a >= t - 60) and (a + 10 <= t + 60), **win_stats(rec, a, chan, inp == "patch")))
W = pd.DataFrame(W); W["wrap_literal"] = W.wrap
W.loc[W.record == "TRM267-RHC1", "wrap"] = False  # deviations item 10A: W rule not applied to TRM267
def clean(d, c): return (~d.nonfinite) & (d.flat_s <= 1.0) & (d.n_beats >= 4) & d.hr.between(30, 180) & (d.tcorr >= c) & (~d.wrap)
W["clean054"], W["clean082"] = clean(W, .54), clean(W, .82); W["clean054_literal"] = clean(W.assign(wrap=W.wrap_literal), .54); W.to_csv(R / "results/step7_windows.csv", index=False)
def nclean(inp, col, win):
    d = W[(W.input == inp) & (W[win] if win == "in60" else True)]
    return d.groupby(["record", "state"])[col].sum().unstack().reindex(PAIRS).fillna(0)

# ---------------- pair table and sets ----------------
T = pd.DataFrame(index=PAIRS); T.index.name = "record"
sc = ST.pivot(index="record", columns="state", values="state_cls"); T["cls_bl"], T["cls_vi"] = sc["baseline"], sc["on-drug"]
T["rhythm_concordant"] = (T.cls_bl == T.cls_vi) & (T.cls_bl != "uninterpretable")
T["mixed_or_noninterp"] = ST.groupby("record").apply(lambda g: (g.mixed | g.no_interp).any())
T["any_low_conf"] = ST.groupby("record").any_low.any()
T["af_or_vpaced"] = T[["cls_bl", "cls_vi"]].isin(["AF/flutter", "ventricular-paced"]).any(axis=1)
for nm, inp, col, win in (("patch60_054", "patch", "clean054", "in60"), ("patch60_082", "patch", "clean082", "in60"),
                          ("patch120_054", "patch", "clean054", "all"), ("leadI60_054", "leadI", "clean054", "in60"), ("patch60_054lit", "patch", "clean054_literal", "in60")):
    n = nclean(inp, col, win); T[f"n_{nm}_bl"], T[f"n_{nm}_vi"] = n["baseline"], n["on-drug"]
    T[f"ok_{nm}"] = (T[f"n_{nm}_bl"] >= 3) & (T[f"n_{nm}_vi"] >= 3)
T["primary"] = T.rhythm_concordant & T.ok_patch60_054
notin = lambda key: ~T.index.map(pt).isin(DROP[key])
sets = {"primary": T.primary, "S1 traceable patch": T.primary & notin("S1"), "S2 systemic only": T.primary & notin("S2"),
        "S3 Mac-Lab lead I": T.rhythm_concordant & notin("S3list") & T.ok_leadI60_054,
        "S4 +/-120 s": T.rhythm_concordant & T.ok_patch120_054, "S5 no co-treatment": T.primary & notin("S5"),
        "S6 TRM203 dropped": T.primary & notin("S6"), "S7 no AF / V-paced": T.primary & ~T.af_or_vpaced,
        "S8 c = 0.82": T.rhythm_concordant & T.ok_patch60_082, "S9 rhythm stability": T.primary & ~T.mixed_or_noninterp,
        "S10 no low-confidence strip": T.primary & ~T.any_low_conf,
        "S11 literal wrap rule": T.rhythm_concordant & T.ok_patch60_054lit, "S12 primary + TRM166": T.primary | (T.index == "TRM166-RHC1")}
for k, v in sets.items(): T[k] = v
T.to_csv(R / "results/step7_pairs.csv")

# ---------------- dense ----------------
PA = pd.read_csv(R / "results/phase0b_pa_windows.csv"); Dn = []
for rec in [r for r in PAIRS if pt(r) in DENSE]:
    q = PA[(PA.id == rec) & PA.pa & (PA.t > P.loc[rec, "t_bl"] - 120) & (PA.t < P.loc[rec, "t_vi"] + 300)]
    ok = 0
    for t in q.t:
        s_ = win_stats(rec, t - 5, "patch_ECG", True); s_ = pd.DataFrame([s_]); ok += int(clean(s_, .54).iloc[0])
    Dn.append(dict(record=rec, pa_windows=len(q), pa_and_clean=ok, rhythm_concordant=bool(T.loc[rec, "rhythm_concordant"])))
Dn = pd.DataFrame(Dn); Dn["dense"] = (Dn.pa_and_clean >= 12) & Dn.rhythm_concordant
Dn["D1 nitroprusside"] = Dn.dense & Dn.record.map(pt).isin(NIPRIDE); Dn["D2 traceable patch"] = Dn.dense & ~Dn.record.map(pt).isin(D2DROP)
Dn.to_csv(R / "results/step7_dense.csv", index=False)

# ---------------- report ----------------
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 60)
out = [f"Step 7 final n. Candidate pairs {len(PAIRS)}; strips {len(K)}; reader-1 labels = labels_reader1_v2.csv.", "",
       "Rhythm by state (majority of 3 strips):", ST.to_string(index=False), "",
       f"rhythm-concordant pairs {int(T.rhythm_concordant.sum())}; pairs with >=3 clean patch windows (+/-60 s, c 0.54) at both states {int(T.ok_patch60_054.sum())}", "",
       "Pair table:", T[["cls_bl", "cls_vi", "rhythm_concordant", "n_patch60_054_bl", "n_patch60_054_vi", "n_patch60_082_bl", "n_patch60_082_vi",
                          "n_patch120_054_bl", "n_patch120_054_vi", "n_leadI60_054_bl", "n_leadI60_054_vi", "mixed_or_noninterp", "any_low_conf", "af_or_vpaced", "primary"]].to_string(), "",
       "Final n per set:"] + [f"  {k}: {int(v.sum())}   excluded vs 24: {', '.join(pt(r) for r in T.index[~v])}" for k, v in sets.items()] + \
      ["", "Dense:", Dn.to_string(index=False), f"  dense n {int(Dn.dense.sum())}; D1 {int(Dn['D1 nitroprusside'].sum())}; D2 {int(Dn['D2 traceable patch'].sum())}", "",
       "Clean-window pass rates by state (window level, +/-60 s windows, pairs in each set before the >=3-window minimum; T-3 flag if |diff| > 10 pp):"]
base = {"primary": T.rhythm_concordant, "S1 traceable patch": T.rhythm_concordant & notin("S1"), "S2 systemic only": T.rhythm_concordant & notin("S2"),
        "S3 Mac-Lab lead I": T.rhythm_concordant & notin("S3list"), "S5 no co-treatment": T.rhythm_concordant & notin("S5"),
        "S6 TRM203 dropped": T.rhythm_concordant & notin("S6"), "S7 no AF / V-paced": T.rhythm_concordant & ~T.af_or_vpaced,
        "S9 rhythm stability": T.rhythm_concordant & ~T.mixed_or_noninterp, "S10 no low-confidence strip": T.rhythm_concordant & ~T.any_low_conf,
        "all 24 candidates": pd.Series(True, index=T.index)}
for k, m in base.items():
    inp = "leadI" if k.startswith("S3") else "patch"; d = W[(W.input == inp) & W.in60 & W.record.isin(T.index[m])]
    for c in ("clean054", "clean082"):
        r = d.groupby("state")[c].mean() * 100; n = d.groupby("state").size()
        if len(r) < 2: continue
        diff = r["on-drug"] - r["baseline"]
        out.append(f"  {k:28s} {inp:5s} c={c[-3]}.{c[-2:]}: baseline {r['baseline']:.1f}% (n {n['baseline']}), on-drug {r['on-drug']:.1f}% (n {n['on-drug']}), diff {diff:+.1f} pp{'  FLAG' if abs(diff) > 10 else ''}")
d = W[(W.input == "patch") & W.in60]
out += ["", f"Patch windows (+/-60 s): {len(d)}; non-finite {int(d.nonfinite.sum())}; wrap {int(d.wrap.sum())}; flat>1 s {int((d.flat_s > 1).sum())}; "
        f"HR/beats fail {int((~((d.n_beats >= 4) & d.hr.between(30, 180)) & ~d.nonfinite).sum())}; tcorr<0.54 {int((d.tcorr < .54).sum())}"]
print("\n".join(out)); (R / "results/step7_final_n.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
