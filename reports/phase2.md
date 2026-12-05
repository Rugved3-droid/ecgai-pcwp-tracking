# Phase 2 report: lead-I student (2026-12-05)

- **Preregistration freeze:** `bb2510a`. **Deviations log:** `prereg/deviations.md` (items 1–2, committed at `3b7fa6a` before any Phase 2 training).
- **Phase 2 code and results:** the commit that contains this file (`git log`).
- **Nothing in Phase 2 read SCG-RHC or SJLIFE.** The training script (`src/phase2_train.py`) never opens the held-out file. PTB-XL folds 9–10 (`data/derived/phase2_test.npz`) were opened once, by `src/phase2_eval.py`. That run took 3 min 37 s on 2026-12-05 at about 16:36 EST, and the script refuses to run a second time.

Each number below comes from a script in `src/` and a file in `results/` (named in brackets).

---

## 1. What was trained [src/phase2_extract.py, src/phase2_train.py]

- **Target:** the logit of the filtered (bp) teacher for PCWP > 15. The auxiliary targets are the other three teacher logits (mPAP > 20, PVR > 3, CO).
- **Input:** unfiltered lead I at 500 Hz, then the frozen 0.5–40 Hz filter (deviation 1), then downsampling to 250 Hz, then a z-score per ECG, giving (1, 2,500) samples.
- **Model:** 1-D ResNet with 1,048,740 parameters.
- **Loss:** MSE on the PCWP logit + 0.5 × MSE on the auxiliary logits + 0.1 × RankNet.
- **Optimiser:** AdamW, batch 128, cosine schedule over at most 25 epochs, early stopping on validation PCWP MSE with patience 5, seed 20261205.
- **Data used for development** (42,567 ECGs):

  | Use | Data |
  |---|---|
  | Train | PTB-XL folds 1–7 + CODE-15% (parts 0, 1, 2, 17; 25,149 ECGs) |
  | Validation, early stopping only | PTB-XL fold 8 |
  | Not used in development | PTB-XL folds 9–10 |

- **Augmentations:** fixed before training, not tuned. They are listed in the docstring of `src/phase2_train.py`.
- **Two variants:**
  - **base:** the primary student, and the student frozen at this gate.
  - **flip:** base plus random polarity flips during training (p 0.5).

  Patch polarity in Phase 3 is handled by the frozen per-recording rule (plan §2.3), not by the model. Flip is reported only to show whether polarity augmentation changes anything.

### Training history [results/phase2_history_{base,flip}.csv, results/phase2_student_{base,flip}.json]

| Variant | Epochs run | Best epoch | Best validation MSE | Validation r at best | Weights sha256 |
|---|---|---|---|---|---|
| **base** | 15 (early stop) | 10 | 0.259 | 0.893 | `ca0e6d89f9b50f24eb4cbff163d695b46c538893f2e292d1d8d1a183713ede89` |
| flip | 24 (early stop) | 19 | 0.265 | 0.890 | `6f003f71fda271d023a2a2bc5c90c52887966f4086eab1c98cfc914437ce820d` |

- **Runtime:** about 7 minutes per epoch on CPU.
- **Note on the flip history file:** the `minutes` value at flip epoch 24 (230) includes a 67-minute pause while the laptop slept (15:22–16:29). The process paused and then resumed, with no restart. The run is deterministic, so the pause has no effect on the weights.

### HR-only comparator [results/phase2_hr_model.json]

An OLS of the teacher bp PCWP logit on lead-I HR, fitted on the whole pool (n 42,535 with HR):

> logit = −1.168 + 0.00515 × HR

---

## 2. Held-out agreement with the teacher, PTB-XL folds 9–10 [results/phase2_agreement.csv, results/phase2_eval.txt]

- **Held-out set:** 4,381 ECGs from 3,846 patients. 303 are coded AFIB and 14 AFLT.
- **Confidence intervals:** 95%, from a patient-level bootstrap (2,000 resamples).
- **κ:** computed at P > 0.46, the teacher's threshold.
- **Reference:** the teacher's own repeat-ECG noise floor (Phase 1; bp; first two ECGs; 2,111 patients): ICC(3,1) **0.755** (0.730–0.778), κ **0.608** (0.576–0.642).

| Set | Model | n ECGs (patients) | ICC(3,1) | Spearman | κ | Mean diff (LoA) |
|---|---|---|---|---|---|---|
| Folds 9–10 | **student base** | 4,381 (3,846) | **0.891** (0.884–0.898) | 0.905 (0.898–0.911) | **0.766** (0.745–0.787) | 0.008 (−0.97 to 0.98) |
| Folds 9–10 | student flip | 4,381 (3,846) | 0.895 (0.887–0.901) | 0.902 (0.894–0.909) | 0.755 (0.733–0.777) | 0.044 (−0.94 to 1.03) |
| Folds 9–10 | HR-only | 4,380 (3,846) | 0.036 (0.029–0.043) | 0.137 (0.103–0.170) | −0.002 (−0.005 to 0.000) | −0.085 (−2.28 to 2.11) |
| Without AF | **student base** | 4,078 (3,632) | **0.879** (0.871–0.887) | 0.892 (0.884–0.899) | **0.731** (0.704–0.756) | 0.025 (−0.90 to 0.95) |
| Without AF | student flip | 4,078 (3,632) | 0.882 (0.873–0.890) | 0.889 (0.881–0.897) | 0.716 (0.690–0.742) | 0.051 (−0.88 to 0.98) |
| Without AF | HR-only | 4,077 (3,632) | 0.025 (0.017–0.032) | 0.061 (0.026–0.096) | −0.002 (−0.005 to 0.000) | 0.051 (−1.93 to 2.03) |

- **Fold 9 and fold 10 separately:** student base ICC 0.889 and 0.892; κ 0.767 and 0.765. The full table, with Pearson correlations and the share of ECGs called positive, is in `results/phase2_agreement.csv`.
- **Share called positive:** teacher 29.3%, student base 28.7% (without AF: 24.5% and 23.8%).
- **Auxiliary heads** (student base vs teacher, Pearson, folds 9–10): mPAP > 20 0.892, PVR > 3 0.894, CO 0.870.

### How to read the comparison with 0.755

- **Student agreement is above the noise floor:** ICC 0.891 vs 0.755, and κ 0.766 vs 0.608, with confidence intervals that don't overlap. This holds with AF removed (0.879, 0.731).
- **The two numbers measure different things.** Student vs teacher compares two models on the **same** ECG. The noise floor compares the teacher on **two different** ECGs from the same patient, taken days to years apart. So the result means the student's error in imitating the teacher is smaller than the teacher's own variation between recordings. It is **not** evidence that either model tracks PCWP, and agreement here is agreement with the teacher only.
- **Removing AF lowers agreement slightly** (ICC 0.891 → 0.879). AF ECGs sit at the top of the teacher's range (H4 effect 3.5–3.7 SD), so removing them narrows the spread of values, and a narrower spread lowers ICC and κ.
- **Flip vs base:** flip is no better on any metric. Its ICC is 0.004 higher and its κ 0.011 lower, both within the confidence intervals. It also has a small positive bias (mean difference 0.044 vs 0.008).
- **The HR-only comparator barely agrees with the teacher.** Its κ is about 0 for a mechanical reason: its predictions span logits −1.01 to −0.11, and the threshold (P 0.46) is a logit of −0.16, so it calls almost no ECG positive (0.1%). Its Spearman correlation (0.14) is the fairer summary: HR explains little of the teacher's output on PTB-XL.

---

## 3. H4: diagnosis effects, student next to teacher [results/phase2_h4_student.csv]

- **Same model as Phase 1:** logit ~ label + age + sex against the NORM reference (n 948 in fold 10). The effect is in reference-SD units of each model's own output.
- **Statistics:** patient-bootstrap CI; patient-clustered p; Holm correction across the 5 labels within each model.
- **Data:** as frozen, the student is evaluated on fold 10 only. The teacher is shown on the same fold-10 ECGs and on all of PTB-XL (Phase 1).

| Label (n in fold 10) | Student base, fold 10 | Teacher bp, fold 10 | Teacher bp, all PTB-XL |
|---|---|---|---|
| LVH (214) | 1.83 (1.57–2.11) | 1.73 (1.46–2.01) | 1.66 (1.57–1.74) |
| LAO/LAE (42) | 1.93 (1.45–2.40) | 1.65 (1.22–2.10) | 2.06 (1.91–2.21) |
| AFIB (152) | 3.74 (3.40–4.09) | 3.53 (3.21–3.87) | 3.64 (3.54–3.74) |
| CLBBB (54) | 3.73 (3.31–4.23) | 3.09 (2.73–3.45) | 2.86 (2.75–2.97) |
| LVOLT (18) | 1.59 (1.05–2.17) | 1.43 (0.89–2.01) | 0.88 (0.71–1.06) |

- **All 5 student effects are positive and Holm-significant.** The clustered p-values are smaller than double precision can represent and print as 0.
- **Effects are in the same order for student and teacher** (AFIB ≈ CLBBB > LAO/LAE ≈ LVH > LVOLT on fold 10).
- **The student's effects are slightly larger than the teacher's on the same ECGs.** For four labels the student's point estimate lies inside the teacher's fold-10 CI. CLBBB is the exception: student 3.73 vs teacher 3.09, with CIs that overlap only at their edges (student 3.31–4.23, teacher 2.73–3.45).
  - Part of this is the scale: each model's effect is divided by its own reference SD, and the student's output varies less than the teacher's within NORM ECGs.
  - The CLBBB gap was not tested and is reported as observed.
- **LVOLT on fold 10 rests on 18 ECGs.** Both models' fold-10 estimates sit above the teacher's all-PTB-XL estimate (0.88), which suggests fold-10 sampling variation.

---

## 4. Departures and limits

1. **The flip variant is not in the frozen plan.** It was declared in the training script before training and is reported only as a check. The student frozen at this gate is **base**.
2. **AF definition:** "without AF" removes ECGs with the PTB-XL AFIB code at any likelihood. AFLT (14 ECGs) stays in. The Phase 3 rhythm handling uses the blinded over-read instead (plan §6).
3. **Domain shift; the patch is unvalidated.** All agreement here is on PTB-XL 12-lead-cart lead I.
   - **Chest patch:** the student's behaviour is **unvalidated against the teacher**, because no patch recording has a simultaneous 12-lead ECG suitable for the teacher. The Mac-Lab lead-I analysis (S3) is the cross-check and will be reported alongside the patch primary in every H2 table and figure (plan Amendment 2; `prereg/deviations.md` item 4).
   - **Watch:** SJLIFE (H3) measures the watch directly.
4. **Choice of base over flip was made after the held-out evaluation.** The plan did not say how a variant would be chosen. This is recorded as `prereg/deviations.md` item 3 (ICC 0.891 vs 0.895).

---

## 5. Freeze

- **Frozen student:** `models/student_base.pt`, sha256 `ca0e6d89f9b50f24eb4cbff163d695b46c538893f2e292d1d8d1a183713ede89`.
- **Plan amendment:** appended to `prereg/analysis_plan.md` as a dated, non-substantive amendment (plan §2.4 item 1 and §7 step 6).
- **Weights in git:** both weight files are committed with this report.

**Next (not started):** plan §7 step 7, the SCG-RHC rhythm over-read, clean-window check and patch polarity, then the final n. This waits for GATE 2 approval.
