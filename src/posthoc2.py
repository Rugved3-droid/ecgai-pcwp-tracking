"""POST HOC items requested 2026-12-05 after GATE 3 (prereg/deviations.md item 14). Not prespecified.
 P1  PTB-XL folds 9-10 sinus-rhythm ECGs (SR; not PACE, AFIB, AFLT): student and teacher logits by structural label
     (NORM only; each H4 structural label LVH, LAO/LAE, CLBBB, LVOLT; any of them), vs SCG-RHC sinus baseline (patch, lead I).
 P2  SCG-RHC: Mac-Lab ECG channels present per procedure; procedures (and two-state pairs) with all 12 standard leads
     available (aVL/aVF derivable from I and II; V1-V6 must each be present and non-flat at both states).
 P3  H2 primary rows: (a) model without dHR; (b) falls vs rises of PCWP and of the student logit; (c) leave-one-patient-out
     b; (d) per-patient table for the scatter figure.
 P4  RHCNet fixture: pinned commit, file blob hashes, as-released vs reconstructed outputs on the repository's example ECG
     and on 1,000 PTB-XL ECGs (from results/phase0_teacher.json and reports/rhcnet_bug_note.md, Phase 0).
Usage: .venv/Scripts/python -I src/posthoc2.py <project root>
"""
import sys, ast, json
from pathlib import Path
import numpy as np, pandas as pd, wfdb, statsmodels.api as sm

R = Path(sys.argv[1]); out = []; say = lambda *a: out.append(" ".join(str(x) for x in a)); sig = lambda v: 1 / (1 + np.exp(-v))

# P1
M = pd.read_csv(R / "results/phase2_eval_predictions.csv"); c = M.scp_codes.map(ast.literal_eval)
sinus = c.map(lambda d: "SR" in d and not ({"PACE", "AFIB", "AFLT"} & set(d)))
LAB = ["LVH", "LAO/LAE", "CLBBB", "LVOLT"]; anyl = M[LAB].any(axis=1)
groups = {"NORM only (no H4 label)": sinus & M.NORMref, **{k: sinus & M[k] for k in LAB}, "any structural H4 label": sinus & anyl, "all sinus": sinus}
rows = [dict(group=g, n=int(m.sum()), student_median=M.loc[m, "s_base_PCWP>15"].median(), student_q25=M.loc[m, "s_base_PCWP>15"].quantile(.25),
             student_q75=M.loc[m, "s_base_PCWP>15"].quantile(.75), teacher_median=M.loc[m, "t_PCWP>15"].median(), share_above=(sig(M.loc[m, "s_base_PCWP>15"]) > .46).mean()) for g, m in groups.items()]
S = pd.read_csv(R / "results/posthoc_ph2_scg_baseline.csv", index_col=0); s = S[S["class"] == "sinus"]
rows += [dict(group="SCG-RHC sinus, patch", n=int(s.patch.notna().sum()), student_median=s.patch.median(), student_q25=s.patch.quantile(.25), student_q75=s.patch.quantile(.75)),
         dict(group="SCG-RHC sinus, Mac-Lab lead I", n=int(s.leadI.notna().sum()), student_median=s.leadI.median(), student_q25=s.leadI.quantile(.25), student_q75=s.leadI.quantile(.75))]
P1 = pd.DataFrame(rows); P1.to_csv(R / "results/posthoc2_p1_sinus_structural.csv", index=False)
say("P1 PTB-XL folds 9-10 sinus rhythm by structural label vs SCG-RHC sinus (student logit for PCWP>15)"); say(P1.round(3).to_string(index=False))

# P2
S_ = R / "data/raw/scg_rhc/processed_data"; T = pd.read_csv(R / "results/step7_pairs.csv").set_index("record"); P = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")
PREC = [f"ECG_lead_V{k}" for k in range(1, 7)]; rows = []
for h in sorted(S_.glob("*.hea")):
    hd = wfdb.rdheader(str(h.with_suffix(""))); nm = hd.sig_name
    rows.append(dict(record=h.stem, has_I_II=("ECG_lead_I" in nm and "ECG_lead_II" in nm), n_precordial=sum(p in nm for p in PREC), all12_channels=("ECG_lead_I" in nm and "ECG_lead_II" in nm and all(p in nm for p in PREC))))
C = pd.DataFrame(rows); C.to_csv(R / "results/posthoc2_p2_leads.csv", index=False)
pairs = C[C.record.isin(T.index)]
say("", f"P2 SCG-RHC procedures {len(C)}: with I and II {int(C.has_I_II.sum())}; with all six precordial channels {int((C.n_precordial == 6).sum())}; "
        f"all 12 standard leads available (channels present) {int(C.all12_channels.sum())} ({', '.join(C.record[C.all12_channels])}).")
say(f"   Among the 24 two-state pair candidates: all 12 available in {int(pairs.all12_channels.sum())}; precordial channels present: {pairs.set_index('record').n_precordial.to_dict()}")
say("   -> the 12-lead teacher check on the same patients and windows as the student is not possible (fewer than the 3 pairs needed even for a description)." if pairs.all12_channels.sum() < 3 else "   -> enough for a teacher check")

# P3
p = pd.read_csv(R / "results/phase3_h2_primary_rows.csv", index_col=0)
f0 = sm.OLS(p.d_logit, sm.add_constant(p[["dpcwp", "pcwp_bl", "elapsed"]])).fit(); ci = f0.conf_int().loc["dpcwp"]
say("", f"P3a H2 without dHR (n {len(p)}): b {f0.params['dpcwp']:.4f} (95% CI {ci[0]:.4f} to {ci[1]:.4f}), p {f0.pvalues['dpcwp']:.3f}")
f1 = sm.OLS(p.d_logit, sm.add_constant(p[["dpcwp"]])).fit(); ci1 = f1.conf_int().loc["dpcwp"]
say(f"     unadjusted (dPCWP only): b {f1.params['dpcwp']:.4f} (95% CI {ci1[0]:.4f} to {ci1[1]:.4f}), p {f1.pvalues['dpcwp']:.3f}")
say(f"P3b PCWP (post minus pre): fell {int((p.dpcwp < 0).sum())}, rose {int((p.dpcwp > 0).sum())}, unchanged {int((p.dpcwp == 0).sum())}; "
    f"student logit (post minus pre): fell {int((p.d_logit < 0).sum())}, rose {int((p.d_logit > 0).sum())}; "
    f"both fell (concordant) {int(((p.dpcwp < 0) & (p.d_logit < 0)).sum())}")
X = sm.add_constant(p[["dpcwp", "d_hr", "pcwp_bl", "elapsed"]]); L = []
for r in p.index:
    k = p.index != r; fr = sm.OLS(p.d_logit[k], X[k]).fit(); L.append(dict(left_out=r, b=fr.params["dpcwp"], lo=fr.conf_int().loc["dpcwp"][0], hi=fr.conf_int().loc["dpcwp"][1]))
L = pd.DataFrame(L); L.to_csv(R / "results/posthoc2_p3_loo.csv", index=False)
say(f"P3c leave-one-patient-out b: min {L.b.min():.4f} ({L.left_out[L.b.idxmin()]}), max {L.b.max():.4f} ({L.left_out[L.b.idxmax()]}); "
    f"CI excludes 0 in {int(((L.lo > 0) | (L.hi < 0)).sum())} of {len(L)}; b > 0 in {int((L.b > 0).sum())}")
p[["dpcwp", "d_logit", "d_hr", "pcwp_bl", "elapsed"]].to_csv(R / "results/posthoc2_p3_scatter.csv")

# P4
J = json.loads((R / "results/phase0_teacher.json").read_text())
fx = dict(repository="https://github.com/daphneschles/RHCnet", pinned_commit="9c6bc33e9568b5d991854af07e4335293cd77364", commit_date="2023-05-18",
          refactor_commit="787aacae50d8e854a6262aa23e7bee7ac8a6959c (2023-05-18, 'corrected dropout bug')",
          git_blob_sha1={"Models/hnet.py": "10d855cf763faa6c261987fa3d527c96b7f5633b", "SavedModels/ecg_supervised_416.h5": "cfe4e6b354dd861996bea5992021ae0d08296006",
                         "SavedModels/trained_model/best_val_weights.pkl": "de4dfa88faed5001a338414fc155cad2077a253b", "Examples/model_loading_demo.ipynb": "3ba3e5fd452bb0527dcb0fd1f3a710b879cf8604"},
          sha256={"ecg_supervised_416.h5": "12fc435c21aa3204c1ce3044154e2dd3abbeb5c1a57ae4ce1ec2d9308696b046", "best_val_weights.pkl": "38414bf44a50b32957c376978435104f49de729d54518abb2db507b79349eed3"},
          license="MIT (Copyright (c) 2021 Daphne Schlesinger): permits use, modification and redistribution, including of derived weights, provided the copyright and permission notice is included. This project redistributes no RHCNet weights; it reconstructs the architecture in src/teacher.py.",
          example_outputs_order=J["outputs"], demo_notebook_published=J["published"], reconstructed_relu_restored=J["p"], reconstructed_maxdiff=J["maxdiff"],
          as_released_main=[0.93742, 0.99627, 0.99166, 0.99923],
          ptbxl_1000={"PCWP>15 above threshold": {"reconstructed": "28.9%", "as_released": "99.9%"}, "Spearman of logits reconstructed vs as released": {"mPAP>20": 0.202, "PCWP>15": 0.735, "PVR>3": 0.299, "CO": 0.824},
                      "source": "reports/rhcnet_bug_note.md (Phase 0, seed 20261201)"})
(R / "results/rhcnet_fixture.json").write_text(json.dumps(fx, indent=1)); say("", "P4 RHCNet fixture written: results/rhcnet_fixture.json")
print("\n".join(out)); (R / "results/posthoc2.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
