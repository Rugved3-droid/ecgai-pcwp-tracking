# Phase 4 report: H3 on SJLIFE, plus further post hoc items (2026-12-05)

- **Implementation of H3:** fixed in `prereg/deviations.md` item 13 (`17ace35`) before any model was run on SJLIFE.
- **Post hoc items:** deviation 14.
- **Scripts:** `src/phase4_teacher.py`, `src/phase4_h3.py` and `src/posthoc2.py`, each run once.
- **Framing:** every agreement below is agreement with the teacher, not accuracy for PCWP (plan framing rule).

## 1. H3: device transfer on SJLIFE (secondary; estimation only) [results/phase4_h3.txt, phase4_h3.csv]

- **Sample:** 243 pairs, one per participant (122 male, 121 female); age median 35 (range 22–69).
- **Timing:** the watch and clinical ECGs were a median of 66 min apart; 4 pairs were more than 2 h apart.
- **Range restriction:** the teacher's PCWP logit has median −1.33 (IQR −1.76 to −0.77; range −2.84 to 1.27). Only **11 of 243** are above the threshold.

| Comparison | ICC(3,1) (95% CI) | Spearman | κ at P > 0.46 (95% CI) | Mean difference (limits of agreement) | Positive, first vs second |
|---|---|---|---|---|---|
| Student, clinical lead I vs teacher | **0.835** (0.782–0.876) | 0.80 | 0.52 (0.19–0.76) | −0.07 (−0.81 to 0.68) | 11 vs 11 |
| Student, watch vs teacher | **0.646** (0.530–0.736) | 0.62 | 0.34 (0.17–0.50) | +0.43 (−0.72 to 1.57) | 41 vs 11 |
| Student, watch vs student, clinical lead I | **0.678** (0.576–0.763) | 0.64 | 0.38 (0.20–0.53) | +0.49 (−0.57 to 1.55) | 41 vs 11 |

**Reference:** the teacher's repeat-ECG noise floor on PTB-XL is ICC(3,1) 0.755 (0.730–0.778), κ 0.608.

**Reading (estimation only):**
- **Clinical lead I:** the student's agreement with the teacher (0.84) is above the noise floor.
- **Watch:** agreement is below it (0.65), and the watch reads **+0.43 to +0.49 logit higher** than the clinical ECG. The watch calls 41 positive against the teacher's 11.
- **Why κ is uncertain:** with only 11 positives, the κ intervals are wide.
- **Polarity:** no polarity correction was applied to the watch (deviation 13).

## 2. Further post hoc items (deviation 14) [results/posthoc2.txt]

**P1. PTB-XL sinus rhythm by structural label** (folds 9–10; student logit for PCWP > 15):

| Group | n | Median (IQR) |
|---|---|---|
| NORM only | 1,640 | −1.46 (−1.77 to −1.00) |
| LVH | 298 | −0.22 (−1.03 to 0.30) |
| LAO/LAE | 67 | 0.15 (−0.51 to 0.58) |
| CLBBB | 66 | 0.64 (0.38 to 0.88) |
| LVOLT | 23 | −0.58 (−1.00 to −0.36) |
| Any H4 structural label | 424 | −0.05 (−0.86 to 0.44) |
| All sinus | 3,342 | −1.03 (−1.58 to −0.34) |
| SCG-RHC sinus, patch | 11 | 0.62 (0.07 to 0.88) |
| SCG-RHC sinus, Mac-Lab lead I | 9 | 0.59 (0.11 to 0.69) |

SCG-RHC sinus ECGs sit within the range of PTB-XL sinus ECGs that carry structural labels. The shift is therefore not explained by rhythm and is not patch-specific. Structural case mix is possible but not shown, so the cause remains unresolved.

**P2. 12-lead teacher check:**
- 4 of 83 SCG-RHC procedures have all 12 standard leads (TRM137, TRM159, TRM201, TRM222); none is a pair candidate. Most pairs have only V1 among the precordial leads.
- **Not possible:** the teacher cannot be run on the same patients and windows as the student.

**P3. H2 primary, further analyses** (n 22; post minus pre):

| Analysis | b (95% CI) | p |
|---|---|---|
| Without ΔHR (baseline PCWP and elapsed time kept) | −0.0108 (−0.0316 to 0.0101) | 0.29 |
| Unadjusted (ΔPCWP only) | −0.0036 (−0.0194 to 0.0122) | 0.64 |

- **Direction counts:**
  - PCWP fell in 20, rose in 1 and was unchanged in 1.
  - The student logit fell in 10 and rose in 12.
  - Both fell in 10.
- **Leave-one-patient-out:** b ranges from −0.0182 (without TRM272) to −0.0056 (without TRM267). It is negative in all 22, and no CI excludes 0.
- **Figure data:** per-patient values are in `results/posthoc2_p3_scatter.csv`.

**P4. RHCNet:**
- **Pin:** GitHub `daphneschles/RHCnet` HEAD `9c6bc33e9568b5d991854af07e4335293cd77364` (2023-05-18); the files match the local copy (git blob hashes).
- **Fixture** (`results/rhcnet_fixture.json`):

  | Version | Demo-notebook example (mPAP, PCWP, PVR, CO) |
  |---|---|
  | Published in the demo notebook | 0.8513, 0.6292, 0.2787, 0.7615 |
  | Reconstruction (ReLU restored) | reproduces it to 5.6e-8 |
  | As released | 0.9374, 0.9963, 0.9917, 0.9992 |

- **On 1,000 PTB-XL ECGs:** PCWP > 15 flagged in 28.9% (reconstructed) vs 99.9% (as released). The Spearman correlation of mPAP logits between the two versions is 0.20.
- **License:** MIT. Modification and redistribution are permitted with the notice; no weights are redistributed.
