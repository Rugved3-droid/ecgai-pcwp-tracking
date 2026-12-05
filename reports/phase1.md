# Phase 1 report: teacher characterisation (2026-12-05)

- **Preregistration freeze:** `bb2510a` (`prereg/analysis_plan.md`, committed 2026-12-05 09:46 −0500).
- **Phase 1 code:** the commit that contains this file (`git log`).
- **Nothing in Phase 1 read SCG-RHC or SJLIFE.** The teacher is RHCNet with the ReLU restored before the final layer (G0-1). The student has not been trained.

Each number below comes from a script in `src/` and a file in `results/` (named in brackets).

---

## 1. Data integrity before Phase 1 [phase1_code15_check.txt]

For each of CODE-15% parts 0, 1 and 2:
- the zip md5 matches Zenodo;
- the extracted HDF5 matches the zip's listed size and CRC32;
- `tracings` has shape (20,001, 4,096, 12), with a matching `exam_id`.

All pass. Part 17 was verified in Phase 0.

## 2. Preprocessing (step 1) [src/preprocess.py]

- **Teacher input:** (5,000, 12) samples, 10 s at 500 Hz. Leads in the order I, II, III, aVR, aVL, aVF, V1–V6. Each ECG is normalised by the mean and SD over all samples and leads together, as RHCNet does.
- **Two variants:**
  - `raw`: no filter. This is the pipeline that reproduced the published RHCNet example in Phase 0.
  - `bp`: 0.5–40 Hz, order-2 zero-phase Butterworth, applied per lead.
- **CODE-15%:**
  - 400 Hz, zero-padded to 4,096 samples.
  - Only exams with at least 10 s of non-padded signal are used (Phase 0). The first 4,000 non-padded samples are resampled to 5,000.
- **Lead checks:**
  - **PTB-XL:** the header lead names match RHCNet's order in 21,799 of 21,799 ECGs. On every 10th ECG (n = 2,180), lead III vs II − I gives r: median 1.0000; 100% > 0.99.
  - **CODE-15%:** there are no names in the file. The lead order is taken from the dataset documentation and checked by Einthoven: on every 10th full-length exam (n = 2,553), lead III vs II − I r median 1.0000; 99.7% > 0.99.

## 3. Teacher inference (step 2) [phase1_teacher_run.txt, phase1_logits_ptbxl.csv, data/derived/phase1_logits_code15.csv]

| Source | ECGs | Patients | Notes |
|---|---|---|---|
| PTB-XL 1.0.3 | 21,799 (all) | 18,869 | none skipped |
| CODE-15%, parts 0, 1, 2, 17 | 25,149 full-length | 22,921 | 40,630 shorter than 10 s skipped. Per part: 7,609 / 7,513 / 7,616 / 2,411 |

- **Outputs stored:** all four logits (mPAP > 20, PCWP > 15, PVR > 3, CO) for both variants.
- **Runtime:** 1,028 s wall time for both datasets and both variants, CPU only.
- **Consistency with Phase 0b:** on the fixed 1,000-ECG sample, the restored-head logits match exactly (max |difference| 1.0×10⁻⁶ for PCWP and 1.5×10⁻⁶ for mPAP).
- **CODE-15% logits:** in `data/derived/` (git-ignored). sha256 begins `28e3f9938b626bc2`, PTB-XL `613f55ffaa682a99`.

**Distribution of teacher P(PCWP > 15)** [phase1_analysis.txt]:

| Set | n | Median P, raw / bp | Share > 0.46, raw / bp |
|---|---|---|---|
| PTB-XL, all | 21,799 | 0.324 / 0.321 | 29.6% / 31.3% |
| PTB-XL, NORM reference | 9,394 | 0.208 / 0.198 | 4.6% / 4.8% |
| CODE-15%, full-length | 25,149 | **0.449 / 0.273** | **45.7% / 21.0%** |

Correlation of raw and bp logits: **PTB-XL 0.983; CODE-15% 0.458.**

### 3.1 Why the variants disagree on CODE-15% [phase1_filter_diag.txt]

Fixed random samples, n = 1,000 per dataset, seed 20261205:

| | PTB-XL | CODE-15% |
|---|---|---|
| Median \|raw − bp\| logit | 0.08 | **0.88** |
| Share of signal power < 0.5 Hz, median (90th percentile) | 0.045 (0.37) | **0.49 (0.81)** |
| Share of power > 40 Hz, median | 0.006 | 0.001 |
| Per-lead DC offset / per-ECG SD, median | 0.015 | **0.76** |

- **CODE-15% exams are not baseline-corrected.** About half of their power is baseline wander or offset, and the per-lead offsets are large.
- **This distorts the unfiltered input.** RHCNet normalises across all leads together, so those offsets change what the model sees.
- **PTB-XL is effectively baseline-corrected**, so the two variants agree there.
- **What I cannot say:** which variant matches how RHCNet's training data were prepared. Its training preprocessing is not documented in the files I have.

This is the main decision for this gate (§6).

## 4. H4 construct check, teacher (step 3) [phase1_h4.csv]

As in the frozen plan:
- labels counted at any likelihood;
- reference = NORM with none of the 5 labels (n = 9,394);
- OLS logit ~ group + age + sex, with age 300 recoded to 90 (no ECG dropped for missing age or sex);
- effect = coefficient ÷ SD of the reference logit;
- 95% CI from a patient bootstrap (2,000 resamples);
- p from patient-clustered SEs, Holm-adjusted across the 5 labels.

| Label | n | Median logit, label vs reference | Effect (reference SD), raw | 95% CI | Holm p | Effect, bp |
|---|---|---|---|---|---|---|
| AFIB | 1,514 | 1.38 vs −1.34 | **3.61** | 3.51 to 3.71 | < 10⁻³⁰⁰ | 3.64 |
| CLBBB | 536 | 0.73 vs −1.34 | **2.91** | 2.79 to 3.02 | < 10⁻³⁰⁰ | 2.86 |
| LAO/LAE | 426 | 0.26 vs −1.34 | **2.07** | 1.91 to 2.22 | 6×10⁻¹⁶² | 2.06 |
| LVH | 2,132 | −0.09 vs −1.34 | **1.63** | 1.54 to 1.72 | < 10⁻³⁰⁰ | 1.66 |
| LVOLT | 182 | −0.55 vs −1.34 | **0.87** | 0.71 to 1.04 | 1×10⁻²⁶ | 0.88 |

Values shown as < 10⁻³⁰⁰ were printed as 0.0, i.e. below floating-point range.

- **All five are positive and survive Holm, in both variants.** The two variants differ by ≤ 0.06 SD (largest: CLBBB, 0.053).
- The plan expected a positive direction, so H4 supports the teacher's construct validity at the level of these labels.
- **Limits:**
  - These are diagnostic-label associations, not pressure.
  - The largest effect is AFIB, so part of the PCWP output may respond to the rhythm itself.
  - Phase 0 showed the PCWP logit correlates 0.94 with the mPAP logit, so the output is **not PCWP-specific**.
  - With n in the thousands, the p-values carry little information; the effect sizes are the result.
- **Not done yet:** the student part of H4 (PTB-XL fold 10) comes after Phase 2.
- **Deviation note:** the frozen plan did not say which filter variant is primary; I labelled `raw` primary at analysis time. It is logged as clarification 1 in `prereg/deviations.md`, and the conclusions are identical.

## 5. Teacher noise floor (step 4) [phase1_noise_floor.csv]

PTB-XL patients with at least 2 ECGs: 2,111. The first two ECGs by recording date were used, giving one pair per patient. Logit for PCWP > 15, raw variant; bp was within 0.02 on every ICC. Confidence intervals come from a patient bootstrap (2,000 resamples).

| Gap between ECGs | Patients | Median gap (days) | ICC(3,1) (95% CI) | SD of difference (logit) | Bland-Altman limits | κ at P > 0.46 (95% CI) |
|---|---|---|---|---|---|---|
| All | 2,111 | 14 | **0.75** (0.73 to 0.78) | 0.79 | −1.54 to 1.56 | 0.61 (0.57 to 0.65) |
| ≤ 7 days | 859 | 2 | 0.71 (0.67 to 0.75) | 0.84 | −1.68 to 1.61 | 0.58 (0.52 to 0.63) |
| 8–365 days | 997 | 49 | 0.77 (0.74 to 0.80) | 0.78 | −1.51 to 1.54 | 0.63 (0.58 to 0.68) |
| > 365 days | 255 | 651 | 0.73 (0.64 to 0.81) | 0.67 | −1.19 to 1.43 | 0.55 (0.41 to 0.68) |

ICC(1,1) was the same as ICC(3,1) to within 0.01, so there was no systematic shift between the first and second ECG.

**Interpretation:**
- **These repeat ECGs were recorded for clinical reasons.** The pairs contain real change as well as measurement noise, so the floor is a lower bound on the teacher's repeatability.
- **The shortest gaps do not give the highest agreement** (≤ 7 days: 0.71). Same-week repeats in PTB-XL are probably during acute illness.
- **Use for H3:** this is the comparison point for SJLIFE agreement.
  - Teacher repeatability across ECGs: ICC about 0.75; κ about 0.6.
  - A student-on-watch vs teacher ICC near 0.75 would be about as good as the teacher agrees with itself on repeat clinical ECGs.
- **Use for H2:** a difference SD of 0.79 logit between repeat clinical ECGs is **not** the within-procedure noise. In SCG-RHC the two states are minutes apart on the same electrodes. It is reported for scale only.

## 6. GO / NO-GO and decisions for GATE 1

| Item | Verdict |
|---|---|
| Teacher on PTB-XL | **GO.** Reproducible, lead checks pass, H4 positive in all 5 labels |
| CODE-15% as distillation pool | **GO, conditional on the filter decision below** |
| Phase 2 (student) | **Ready once decision 1 is made** |

**Decisions needed:**

1. **Teacher and student preprocessing for all later work** (Phase 2 targets; H1–H3 inputs). The frozen plan does not fix it.
   - **(a) bp everywhere (recommended).** On PTB-XL it changes almost nothing (r 0.98; H4 identical). On CODE-15% it removes the baseline offsets that put the unfiltered input out of distribution. The same 0.5–40 Hz filter would then apply to the patch, Mac-Lab lead I and SJLIFE inputs, so every input is prepared the same way.
   - **(b) raw everywhere.** This matches the published-example reproduction. But about 46% of CODE-15% would be labelled above threshold, a share driven by baseline artefact, and the student would learn that artefact.
   - **(c) Distil from PTB-XL only** and drop CODE-15%. Avoids the issue, but cuts the training pool from about 42,600 (PTB-XL folds 1–8 plus CODE-15%) to 17,418 ECGs.
   - Whichever you choose, I will record it as deviation 1 in `prereg/deviations.md` before Phase 2. No outcome-linked output exists yet, so this is a pre-outcome clarification.
2. **Primary H4 variant for the paper:** follow decision 1, with the other variant in the supplement.
3. **Student test split:** PTB-XL fold 10 as test (per the plan), fold 9 for validation, folds 1–8 plus CODE-15% for training. CODE-15% is split by its `patient_id`.

## 7. Reproduction

Run from the project root:

1. `.venv/Scripts/python -I src/phase1_code15_check.py .`
2. `.venv-teacher/Scripts/python -I src/phase1_teacher.py .` — about 17 min; run it via `src/run_phase1_teacher.sh` in its own window.
3. `.venv/Scripts/python -I src/phase1_analysis.py .` — about 2 min.
4. `.venv/Scripts/python -I src/phase1_filter_diag.py .`

The clean-window threshold scripts behind the freeze are `src/prereg_clean_thresholds.py` and `src/prereg_clean_thresholds_sens.py`.
