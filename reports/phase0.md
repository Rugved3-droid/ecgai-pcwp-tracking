# Phase 0 report: acquisition and audit (2026-11-30)

Code commit: the commit that contains this file (`git log`). **No model output was computed on any SCG-RHC or SJLIFE signal.** Teacher output was not examined by diagnostic label, so H4 stays blinded.

## 1. Inventory

| Source | Obtained | Integrity | Usable n |
|---|---|---|---|
| RHCNet | 12 repo files, main branch | sha256 below | 3,042,660 parameters, 4 outputs |
| SCG-RHC 1.0.0 | processed_data, meta_information, raw_data/annotations, copied from D:\ecg-cpo-papi. Not fetched: raw Mac-Lab text, raw patch .mat, signal_preview | 339/339 sha256 match PhysioNet | 83 procedures, 73 patients |
| SJLIFE | whole repo | zip sha256 23a0cf87332c2a606f3e51e85ab7fd459225a04bb46fdb70636c6752fb00bb94 | 243 pairs |
| PTB-XL 1.0.3 | whole zip; records500 extracted | 0 missing, 0 mismatched (records100 skipped) | 21,799 ECGs, 18,869 patients |
| CODE-15% | exams.csv and part17 only | md5 of both match Zenodo | 345,779 exams in the index; 5,780 traces on disk |

RHCNet sha256: h5 `12fc435c21aa3204c1ce3044154e2dd3abbeb5c1a57ae4ce1ec2d9308696b046`; pkl `38414bf44a50b32957c376978435104f49de729d54518abb2db507b79349eed3`.

Security: the pkl is a pickle. Its opcodes were inspected (numpy constructors only) and it is loaded with a whitelist unpickler. The h5 has no Lambda layers. No repo code was run.

## 2. RHCNet

**The current main-branch code gives wrong outputs with the released weights.** The pre-2023 `hnet.py` applied a ReLU before all four dense layers. The 2023-05-18 refactor (787aaca) moved the last layer out of the loop and dropped its ReLU. The weights have not changed since 2021-07.

| Head | Example ECG [mPAP, PCWP, PVR, CO] | Random PTB-XL (n=1000): median P(PCWP) | Share > 0.46 |
|---|---|---|---|
| Published notebook output | 0.8513, 0.6292, 0.2787, 0.7615 | - | - |
| **With ReLU (used here)** | 0.8513, 0.6292, 0.2787, 0.7615 (max diff 5.6e-8) | 0.33 | 31.1% |
| main branch as released | 0.9374, 0.9963, 0.9917, 0.9992 | 0.945 | 99.9% |

- How it was found: 38,700 wiring/input combinations (1,200, then 37,500) under an exact-match rule (<1e-3). One matched; the pre-2023 source confirmed it.
- Upstream stack (TF 2.4.1, Python 3.8) gave the same main-branch output as TF 2.10.1, so versions were not the cause. An early dropout hypothesis was wrong; its scripts contained an inaccurate copy of the old class and were removed.
- Encoder check: pretrained rate head vs HR measured from the signal, r = 0.979 (n=1000). QRS head median: CLBBB +3.34, NORM -0.12.
- PCWP logit vs HR on PTB-XL: r = 0.26.
- Outputs are tightly coupled: PCWP logit vs mPAP r = 0.94, PVR 0.85, CO -0.66. **The PCWP output is not PCWP-specific.** CO polarity is P(CO>4) per the README, consistent with the negative r.
- Example ECG: polarity flip moves P(PCWP) 0.63 to 0.66; 0.5-40 Hz filter 0.67; lead I with other leads zeroed 0.48.
- Runtime: 2.6 ms/ECG. Inference on all PTB-XL is about 1 min plus file reading. Student training is the budget constraint.

## 3. SCG-RHC

- Signals: patch ECG, 3 patch accelerometer axes, temperature, humidity, ambient pressure, Mac-Lab ECG leads, RHC_pressure, PLETH; RESP, ART and FA rarely. All stored at 500 Hz (patch ECG recorded at 1 kHz).
- **Mac-Lab surface ECG exists, simultaneous with pressure.** Non-flat procedures (from the earlier project's inventory of the same files): I 65, II 77, III 77, V1 65, aVR 50, aVF 40, aVL 24, V2 11, V3/V4/V6 10 each, V5 4. **All 12 leads in 4**, so the 12-lead teacher cannot be run on this cohort.
- Patch lead: not documented. Signed r with surface leads at best lag within +/-250 ms, non-coarse records: lead I median 0.80 (52/56 positive), II median 0.31 (39/68 positive), V1 median -0.27 (26/58 positive). Closest to lead I, variable between patients, sometimes inverted. Placement is below the jugular notch in nearly all; 2 are off-midline.
- Baseline PCWP: 83/83 valid, mean 17.0, SD 7.7, range 2-35. First procedure per patient (n=73): >15 in 40, >18 in 31.
- Pairs: 26 vasodilator procedures listed, **25 with both PCWP values, 25 patients** (TRM235 has none on drug); 23 systemic vasodilator, 2 inhaled NO.
- dPCWP: mean -7.5, SD 5.9, range -25 to +1. **23 of 25 fell**; 6 have |d| <= 3. dHR mean +4.7, SD 12.5. rho(dHR, dPCWP) = -0.07; rho(baseline PCWP, dPCWP) = -0.47.
- Co-treatment: TRM163 on dobutamine at baseline; TRM158 nitroprusside + milrinone; TRM267 nitroglycerin + dobutamine.
- ECG usable at both timestamps (excluding coarse): patch 25 (24), lead II 24 (23), V1 22 (21), **lead I 18 (18)**. Usable means non-flat; quality was not scored.
- Timestamps are approximate. Pressure median over [-30,+60] s differs from tabulated PCWP by >5 mmHg in 8/25 at each state. TRM199 and TRM203 have implausible pressure. Interval median 25.6 min (12-79).
- The +/-2 min sensitivity analysis leaves the recording for 6 pairs (TRM181, 203, 243, 248, 255, 276).
- Mac-Lab HR is suspect in TRM166 (39) and TRM181 (41): compute HR from the ECG.
- Heart failure = true in all 83, so it carries no information. EF text in 71. History notes mention AF in 32 and a device (PPM/CRT/ICD) in 55 of 83. Coarse alignment: 8. TRM148, TRM158-RHC1 and TRM159 have no parseable baseline block (none is a pair).

**Prior use.** D:\ecg-cpo-papi analysed this dataset's ECG against PAPi, CI and CPO. I found no ECG-vs-dPCWP analysis there (vasodilator tracking was explicitly dropped). With this report, dPCWP has been seen. The Phase 3 plan can be *outcome-aware but model-blind*, and the paper must say so.

## 4. SJLIFE

Columns, verbatim: `Unnamed: 0`, `sudoID`, `apple_loc_ECG_243`, `clinical_loc_ECG_243`, `gender_x`, `RestingECG_PatientDemographics_Race_`, `age_at_ecg`, `ethnic`, `RestingECG_OriginalRestingECGMeasurements_VentricularRate_`, `ecgAvgHR`, `Minutes_ABS_Btw_Clinical_Apple`.

Files: `README.md`, `shared_paired_data_243.csv`, `AppleECGs_full_243/apple_ecg_N.npy` (243), `ClinicalECGs_full_243/clinical_ecg_N.npy` (243), N from 132.

- Watch: 15,360 samples, read as 30 s at 512 Hz (CSV HR agrees, ratio 1.002). Clinical: 1 x 12 x 5000, read as 10 s at 500 Hz (HR ratio 1.001), Einthoven residual 0, integer values. Units are undocumented for both. Watch/clinical lead I QRS amplitude ratio 6.4; per-ECG normalization removes scale.
- **All 243 `clinical_loc` paths are wrong** (they name `apple_ecg_*` in the clinical folder). Pairing by number is supported by the signals: watch vs clinical lead I beat r median 0.96 for own pair, 0.75 for the neighbouring index; HR r = 0.90. About 4% have r < 0 (possible inversion).
- Gap: median 66 min, 4 pairs > 2 h, longest 23 h.
- **No physiological anchor** (no NT-proBNP, echo, cardiomyopathy or AF field). Phase 4 step 5 cannot run. Age 22-69, mean 36: expect severe range restriction. All 243 pairs load.

## 5. PTB-XL and CODE-15%

PTB-XL: LVH 2,132; LAO/LAE 426; AFIB 1,514; CLBBB 536; LVOLT 182; NORM 9,514 (7,172 at likelihood 100). All LVOLT and 1,466 of 1,514 AFIB carry likelihood 0, so a likelihood filter would delete them. 391 ECGs have age >= 89 (coded 300). Noise floor: 2,111 patients with >= 2 ECGs (5,041 ECGs), median gap 10 d, 1,319 gaps <= 7 d.

CODE-15% (part17): 400 Hz, 4096 samples, zero-padded. **41.6% contain a full 10 s; 55.6% are about 7.3 s.** RHCNet needs 10 s, so use full-length records. 9 records are empty.

## 6. GO / NO-GO

| | Verdict | Reason |
|---|---|---|
| Teacher | **GO**, ReLU-restored head only | exact reproduction of the published example |
| H4 | **GO** | codes present; LVOLT only 182 |
| H3 | **CONDITIONAL GO** | pairing supported; no anchors, young cohort |
| H1 | **GO, secondary** | 73 patients, 40 vs 33 at >15; student only |
| H2 | **CONDITIONAL** | power and identifiability, below |

**H2 concerns, before any model is run**

1. Minimum |rho| for 80% power (two-sided 0.05, Fisher z): 0.545 at n=24, 0.62 at n=18. A moderate effect will probably look null.
2. PCWP fell in 23/25. In the planned mixed model the PCWP term is close to "before vs after drug", so it absorbs elapsed time, electrode drift and direct drug effects. A CI excluding 0 would not show tracking. The slope of dlogit on dPCWP is the identifiable test.
3. Baseline PCWP competes with dPCWP (rho -0.47). There is no untreated time control, so elapsed time cannot be subtracted.
4. The student learns a model trained on a binary threshold. A null cannot separate "no physiology" from "student or lead mismatch".

## 7. Decisions needed at GATE 0

1. Accept the ReLU-restored head as the teacher?
2. Make the HR-adjusted dlogit-on-dPCWP slope the H2 pass criterion, with the mixed model secondary? (recommended)
3. H2 input: patch primary (n=24), lead I sensitivity (n=18)? (recommended)
4. Exclude coarse TRM199; systemic-vasodilator-only pairs as a sensitivity set? (recommended)
5. CODE-15%: download 2-3 more parts (about 2.7 GB each; about 8,300 full-length ECGs per part if part17 is representative)?
6. Scope: this tests one released teacher and its lead-I distillate. It does not test ECG foundation models or any model fine-tuned on pressure. Is that the study you want?
