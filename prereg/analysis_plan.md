# Preregistered analysis plan for H1–H4 (FROZEN)

Status: **frozen 2026-12-05.** The freeze is the git commit that first adds this file (recorded in `reports/phase1.md` and every later report). Approved by Rugved Parmar after review of drafts v1 and v2 (`reports/prereg_draft.md`). Written on top of commit `04c6adf` (Phase 0b). No model or feature has been computed on any SCG-RHC or SJLIFE ECG at the time of freezing.

Decisions are cited as (G0-n) for GATE 0, (G0b-n) for GATE 0b, and (R-x) for the prereg review (A–G). All nine earlier [DECIDE] items are resolved (section 9). The clean-window thresholds were computed on PTB-XL/CODE-15% before freezing and are inserted in section 2.2; (T-n) cites the threshold decisions of 2026-12-05.

Working title: "Do ECG-AI hemodynamic models track within-patient changes in pulmonary capillary wedge pressure? An open-data test with transfer to smartwatch ECG."

Framing rule (binding): the paper reports tracking and transfer fidelity. It never claims that an Apple Watch, or the patch, measures PCWP. Every SJLIFE agreement metric is agreement with the teacher, not accuracy.

---

## 0. What has already been seen (outcome-aware, model-blind)

This plan is **outcome-aware**. Before writing it, I have seen the following SCG-RHC data, and the paper must say so:
- Tabulated PCWP, PAD, PAM, HR and wedge times for all 83 procedures, and the full ΔPCWP distribution (Phase 0): ΔPCWP mean −7.5 mmHg, SD 5.9, 23 of 25 fell; ρ(ΔHR, ΔPCWP) −0.07; ρ(baseline PCWP, ΔPCWP) −0.47.
- Age and sex per record (read while drafting this plan, for the H1 cohort count).
- Continuous Mac-Lab pressure, PA-beat classification and the dense window inventory (Phase 0b §3).
- Patch and Mac-Lab ECG signals, read **only** for flat/non-flat status, lead identity (correlation of the patch with surface leads), and alignment of processed to raw files.

**No ECG feature, ECG model output, or ECG-derived HR has been computed on any SCG-RHC or SJLIFE signal in this project.**

### 0.1 Prior ECGFounder exposure on SCG-RHC (G0b-4; declared in full)

The encoder arm is **not model-blind** on SCG-RHC. In the earlier project ecg-cpo-papi ("Paper A", same author):
- **What was run:** ECGFounder (the same open checkpoint planned here) on SCG-RHC **Mac-Lab lead II**, 3 stored 10-s windows per patient from the **first 300 s** of each record.
- **Targets:** CPO < 0.8, CI < 2.2, CI < 1.8 and log(PAPi), adding 8 principal components of the embedding to baseline features. **ΔPCWP was never a target**, and no vasodilator-state window was used.
- **Results:**
  - A4 primaries were not positive.
  - Exploratory secondary CI < 1.8: ΔAUROC +0.32 (95% CI 0.07 to 0.56; lead-II cohort +0.43).
  - A5 (prespecified S_LV/S_RV scores from the label head) added nothing.
- **Where the results are:** committed only on Paper A's local `master` (`outputs/fm/`, `outputs/fm_lab/`). Not pushed, and not in its Online Resource 1.
- **Overlap with this study's vasodilator records:** 22 of the 26 have Paper A windows.
  - In all 21 with an on-drug wedge, every window ends before the on-drug wedge.
  - In 18 of 22, every window ends before the baseline wedge.
  - **TRM152, TRM181, TRM198 and TRM255:** some windows run past the baseline wedge (windows up to 290 s; baseline wedges at 168, 242, 202 and 32 s). Drug start is not documented, so I cannot prove these windows are pre-drug, although they almost certainly are, because the baseline wedge comes before the infusion.
- **No ECGFounder output from Paper A is reused here.** Embeddings will be recomputed from the patch ECG with this repo's code.

### 0.2 Corrections found while drafting

1. **"7 of 10" in `phase0b.md` §3.1.** It said "7 of 10 [nitroprusside procedures] have valid pressure for ≥ 95% of the interval **and** ≥ 10 min of PA-like signal". The script reports the two counts separately (7 and 7); **both together: 5 of 10** (TRM152, 163, 164, 255, 278). Corrected in `phase0b.md` with a dated erratum (uncommitted).
2. **"No age or sex in SCG-RHC"** (draft v1) was **wrong**. Each record's `processed_data/<record>.json` has `age` and `gender` for 83 of 83 records. Paper A reads them from there (`scripts/s01_inventory.py` line 88; `scripts/s02b_labels.py` line 83). I had searched only `meta_information/*.csv` and the WFDB headers. H1 now uses the HR + age + sex comparator (R-A).

---

## 1. Data and inclusion

### 1.1 Two-state pairs (H2 primary; G0-3, G0-4, G0b-2)

Universe: 26 vasodilator procedures in SCG-RHC; 25 have PCWP at both states.

**Excluded before any ECG is read:**
- TRM199: coarsely aligned, implausible pressure (G0-4).
- TRM235: no on-drug PCWP.

**Candidate primary set, patch ECG, n = 24 patients (one pair each):**

| Drug | n | Records |
|---|---|---|
| Nitroprusside | 10 | TRM152, 158, 163, 164, 198, 248, 254, 255, 268, 278 |
| Nitroglycerin | 12 | TRM166, 172, 181, 215, 234, 243, 267, 272, 273, 274, 276, 279 |
| Inhaled nitric oxide | 2 | TRM203, 253 |

**Excluded after the blinded rhythm over-read, before any model output (R-F):**
- Any pair whose rhythm class differs between the two states (section 6).
- Any pair with fewer than 3 clean 10-s windows at either state (R-C).

The primary n is therefore at most 24. The final number is fixed and reported before models are run.

**Sensitivity sets** (same exclusions applied first):
- **S1, traceable patch only (G0b-2):** drops TRM158, 234, 243, 267, 276, 279, whose processed patch ECG could not be aligned to the raw patch file (at most 18). No further investigation (G0b-2).
- **S2, systemic vasodilators only (G0-4):** drops TRM203, 253 (at most 22).
- **S3, Mac-Lab lead I input:** drops TRM166, 215, 234, 267, 278, 279, where lead I is flat at one or both states (at most 18).
- **S4, ±2 min ECG window** (section 2.1).
- **S5, no co-treatment:** drops TRM163 (dobutamine at baseline), TRM158 (nitroprusside + milrinone) and TRM267 (nitroglycerin + dobutamine) (at most 21).
- **S6, TRM203 dropped:** its continuous pressure trace is invalid throughout (Phase 0b §3.1), so its tabulated PCWP cannot be checked against the trace.
- **S7, no AF and no ventricular pacing (R-F):** drops pairs over-read as AF/flutter or ventricular-paced at either state.
- **S8, stricter clean-window threshold (T-2):** *c* = 0.82 instead of 0.54 (section 2.2); pairs falling below 3 clean windows at either state become missing.

Every drop is listed with its reason. None is decided after model outputs are seen.

### 1.2 Dense PA-pressure set (secondary; G0b-1)

**Reconciling the two numbers given at GATE 0b.** They used different rules and different drugs.
- **"20 systemic-vasodilator patients"** (Phase 0b §3.3): nitroprusside **and** nitroglycerin, TRM199 excluded, **≥ 12 PA-like 10-s windows** from 2 min before the baseline wedge to 5 min after the on-drug wedge (`src/phase0b_power.py`, lines 31–32).
- **"7 of 10 nitroprusside procedures"** (Phase 0b §3.1): nitroprusside only, a descriptive continuity summary that was never an inclusion rule. It is actually 5 of 10 when both conditions are required (0.2).

**Dense inclusion rule:** the §3.3 rule, which the power simulation used. Systemic vasodilator (nitroprusside or nitroglycerin), TRM199 excluded, ≥ 12 PA-like windows in [baseline wedge − 120 s, on-drug wedge + 300 s].

| Drug | n | Records (PA-like windows) |
|---|---|---|
| Nitroprusside | 9 | TRM152 (199), 158 (227), 163 (67), 164 (150), 198 (249), 254 (49), 255 (170), 268 (25), 278 (256) |
| Nitroglycerin | 11 | TRM166 (111), 172 (26), 181 (41), 215 (96), 234 (62), 243 (90), 272 (86), 273 (73), 274 (77), 276 (67), 279 (105) |

**Left out, and why:**
- TRM248 (nitroprusside): 1.0 min of PA-like signal, so fewer than 12 windows.
- TRM267 (nitroglycerin): 0.3 min of PA-like signal, so fewer than 12 windows.
- TRM203 and TRM253 (inhaled NO): not systemic. NO is a selective pulmonary vasodilator, and with n = 2 its pressure–ECG relation cannot be modelled separately. TRM203 also has no valid pressure.
- TRM199: excluded (G0-4).
- TRM235: no on-drug wedge, so the interval is undefined.

**Further dense rules:**
- A patient stays in only if **≥ 12 windows are both PA-like and ECG-clean** (2.2). This cannot be checked until the ECG is read, so the final dense n may be below 20; it will be reported.
- The rhythm rule applies: a patient whose over-read rhythm class differs between states is dropped.

**Known weak records** (reported, not excluded): PA gaps > 20 min in TRM198, 273 and 274; only 25–26 windows in TRM172 and 268.

**Dense sensitivity sets:**
- D1, nitroprusside only: n ≤ 9.
- D2, traceable patch only: drops TRM158, 234, 243, 276, 279; n ≤ 15.

### 1.3 H1 (baseline, between-patient)

First procedure per patient with valid baseline PCWP (`results/prereg_h1_cohort.txt`):
- **n = 72** after excluding TRM199-RHC1, which is that patient's first procedure. That leaves the patient out of H1.
- PCWP > 15: 39 vs 33. PCWP > 18: 30 vs 42.
- Age median 57 (range 26–84), no missing values. 48 male, 24 female.
- (With TRM199: n = 73, 40 vs 33 and 31 vs 42, as in Phase 0.)
- Coarsely aligned records stay in, because the ±60 s ECG window is wider than the 1-s alignment error.
- Pairs needing at least 3 clean baseline windows: the minimum also applies here.

### 1.4 H3 (SJLIFE) and H4 (PTB-XL)

- **H3:** all 243 pairs that load. Pairing is by file number (Phase 0 §4), because the `clinical_loc` column is wrong for all 243. No exclusions based on ECG output.
- **H4:** teacher on all PTB-XL ECGs; student on its held-out test fold only (2.4).
  - Labels as mapped in Phase 0.
  - **No likelihood filter**, because all LVOLT and 1,466 of 1,514 AFIB carry likelihood 0.
  - Age coded 300 is set to 90.

---

## 2. Measurements

### 2.1 ECG windows, two-state (R-C)

- **Primary:** the non-overlapping 10-s windows lying entirely within **±60 s of the tabulated wedge timestamp** (12 windows per state).
- **State value:** the per-state value of every ECG quantity (student logit, feature, embedding PC, HR) is the **median across clean windows**.
- **Minimum:** at least 3 clean windows per state; otherwise the pair is **missing** for that input. **No window extension.**
- **S4:** ±120 s, as a sensitivity analysis only. Where this leaves the recording, the part that exists is used (TRM255 baseline at 32 s; Phase 0 listed 6 pairs).

### 2.2 Clean window (R-C)

**Components, fixed now:**
- no flat segment > 1 s;
- no sample at an int32 wrap/saturation value;
- R peaks detected by `src/features.py` v1 `rpeaks`, with ECG-derived HR 30–180 bpm;
- median correlation of beats to the window's median beat ≥ a threshold *c*.

**Numeric thresholds were fixed on PTB-XL/CODE-15% only, never on SCG-RHC or SJLIFE** (`src/prereg_clean_thresholds.py`, `src/prereg_clean_thresholds_sens.py`; `results/prereg_clean_thresholds.txt`, `_sens.txt`, `.json`; seed 20261205).

Procedure (fixed in draft v2): on PTB-XL folds 1–8 lead I, *c* = the largest value at which ≥ 99% of ECGs with no noise flag (`baseline_drift`, `static_noise`, `burst_noise`, `electrodes_problems` in `ptbxl_database.csv`) that pass the flat and HR checks also pass the correlation check, i.e. their 1st percentile, rounded down to 0.01. Checked on 6,000 full-length CODE-15% exams from parts 0–2 (lead I, 400 Hz resampled to 500 Hz; zero padding trimmed; flat check at the native 400 Hz).

**Frozen values:**

| Component | Value |
|---|---|
| Flat signal | no run of identical consecutive samples > 1.0 s |
| int32 wrap/saturation | no raw sample with \|x\| > 2×10⁸ counts (raw patch only) |
| Beats and rate | ≥ 4 R peaks (`src/features.py` v1 `rpeaks`) and HR 30–180 bpm |
| **Beat-to-template correlation, primary (T-1)** | ***c* = 0.54** (1st percentile 0.5461; n 13,449) |
| **Beat-to-template correlation, sensitivity (T-2)** | ***c* = 0.82** (5th percentile 0.8214, same set, rounded down) |

All-component pass rates at *c* = 0.54 / 0.82:

| Set | n | c = 0.54 | c = 0.82 |
|---|---|---|---|
| PTB-XL folds 1–8, no noise flag | 13,480 | 98.82% | 94.83% |
| PTB-XL folds 1–8, any noise flag | 3,938 | 97.46% | 91.19% |
| CODE-15% full-length sample | 6,000 | 96.50% | 91.87% |

The flat and HR limits together removed 0.23% of unflagged PTB-XL ECGs (flat 0, HR 0.23%), meeting the < 1% check.

- **T-2 provenance:** the *c* = 0.82 sensitivity analysis was **added after seeing these PTB-XL/CODE-15% numbers and before any SCG-RHC data were read for this purpose.** The reason: at *c* = 0.54 the rule hardly separates noise-flagged from unflagged PTB-XL ECGs (97.5% vs 98.8% pass).
- **T-4, flat check:** it failed 0 of 17,418 PTB-XL ECGs and 2 of 6,000 CODE-15% exams, so it was hardly exercised on these data. It is **retained to catch patch lead-off**, which these 12-lead datasets do not contain.
- **T-3, pass rates by state:** for every pair set (primary, S1–S7, dense), clean-window pass rates are reported separately for the baseline and on-drug states. **If they differ by more than 10 percentage points in any set, this is flagged**, and the *c* = 0.82 analysis is reported **alongside** the primary result for that set (not only in the supplement). The primary result remains the *c* = 0.54 analysis.
- The *c* = 0.82 analysis is run for H2 primary in every case as a sensitivity analysis (S8); it carries no separate test claim.

### 2.3 Patch polarity (R-D)

- One polarity per recording, set from the **whole-recording median beat**: flip if its largest QRS deflection is negative.
- Set before any model output is computed, and applied to both states and to all dense windows.
- The number of recordings flipped is reported.
- Uses no outcome and no model output.

### 2.4 ECG representations

1. **Student** (H1, H2 primary, dense):
   - Lead-I student frozen at GATE 2; output = predicted teacher logit for PCWP > 15.
   - The weights hash is recorded at GATE 2 and appended to the plan as a dated, non-substantive amendment.
   - Input is resampled as the student requires.
   - SJLIFE (H3): the student on watch and on clinical lead I.
   - PTB-XL (H4): the student on held-out test fold 10.
2. **Teacher** (H3, H4 only): RHCNet with the ReLU restored (G0-1). It cannot run on SCG-RHC, since all 12 leads exist in only 4 procedures.
3. **Model-agnostic arm** (G0b-3):
   - Handcrafted lead-I features, `src/features.py` **v1** frozen at `04c6adf`: **QT** and **QRS amplitude** (peak to peak).
   - **ECGFounder** single-lead embedding, projected onto **4 principal components** (R-E). The PCA is fitted on PTB-XL lead-I embeddings from folds 1–8, never on SCG-RHC. Cumulative variance at k = 4 was 0.17 (Phase 0b §4.1).
   - **HR** (ECG-derived, median RR) is the comparator and covariate only, **not a test feature** (G0b-3).
4. **Excluded features**, decided before any outcome was seen. The usability rule was r ≥ 0.70 against Glasgow lead I **and** split-half ICC ≥ 0.70, on PTB-XL folds 9–10, evaluated once:

| Feature | r vs Glasgow lead I | Split-half ICC | Reason |
|---|---|---|---|
| QRS duration | 0.66 | 0.83 | r below 0.70 |
| QTc (Fridericia) | 0.51 | 0.57 | both below |
| PR | 0.56 (vs 12-lead PR) | 0.66 | both below |
| P duration | 0.07 | 0.43 | both below |
| P amplitude | 0.62 | 0.66 | both below |

QT (r 0.74, ICC 0.70) passed at the boundary. QRS amplitude has no Glasgow reference (ICC 0.99). n: 4,381 folds 9–10 ECGs for agreement; 2,785 to 3,836 split-half pairs.

### 2.5 Hemodynamics and covariates

- **PCWP:** tabulated `PCWM` at each state (`RHC_values.csv`).
- **H2 covariates (G0-2):**
  - ΔHR from the same ECG windows. It is ECG-derived because Mac-Lab HR is implausible in TRM166 and 181.
  - Baseline PCWP.
  - Elapsed time = on-drug wedge time − baseline wedge time, in minutes. Drug start is undocumented, so elapsed time is wedge-to-wedge.
- **H1 covariates:** ECG-derived HR, age and sex (`age`, `gender` from `processed_data/<record>.json`) (R-A).
- **Dense:** PAM (primary) and PAD (sensitivity), each the median over PA-like beats in each 10-s window (`src/pa.py`, unchanged).

---

## 3. Hypotheses and analyses

### H2 (primary): within-patient tracking, two states

**Model** (per input; one row per patient), fitted by ordinary least squares:

Δlogit = a + b·ΔPCWP + c₁·ΔHR + c₂·PCWP_baseline + c₃·elapsed + e

- The intercept absorbs the average drug and time effect. b is identified by between-patient variation in the size of ΔPCWP, which is why the slope, not the mixed model, is primary (Phase 0 §6).
- **Estimate:** b (logit units per mmHg), with a 95% CI from the t distribution (df = n − 5).
- Also reported: partial r with a patient-bootstrap 95% CI (2,000 resamples; seed fixed at freezing).

**Tracking claim (R-B).** The claim rests only on **b > 0 with a 95% CI excluding 0**, in the ΔHR-adjusted model, primary set, patch input, ±60 s.
- A significant negative b is reported as "changes opposite to pressure", not as tracking.
- A non-significant b is reported as "not detected at this n", with the minimum detectable effect (section 5). It is not reported as evidence of no tracking.

**HR-only comparison (G0-2; supporting evidence, not a condition of the claim; R-B).** Report ρ(Δlogit, ΔPCWP), ρ(ΔHR-only model, ΔPCWP), and their difference with a paired patient-bootstrap 95% CI. The paper says that superiority over HR is shown only if that CI excludes 0.

**Secondary estimation for H2** (no additional test claims):
- Linear mixed model with both states stacked: logit ~ PCWP + HR + elapsed + (1 | patient), REML; PCWP coefficient with 95% CI (G0-2).
- Sensitivity sets S1–S7 with the primary model. The primary conclusion is called **robust** only if b keeps its sign in S1, S2, S3 and S4.
- HC3 robust standard errors for the primary model.

### H2-arm: model-agnostic representations (G0b-3)

Same rows, covariates and input as H2: patch, primary set; S1 as sensitivity.

- **QT:** ΔQT = a + b·ΔPCWP + c₁·ΔHR + c₂·PCWP_baseline + c₃·elapsed + e. Test b ≠ 0, two-sided; no sign is predicted.
- **QRS amplitude:** the same model and test.
- **ECGFounder (4 PCs; R-E):**
  - A block of PCs has no single direction, so the regression is reversed: ΔPCWP on the 3 covariates, with and without ΔPC1…ΔPC4.
  - Statistic: partial F for the PC block (4 and n − 8 df; 4 and 16 at n = 24).
  - p from **Freedman–Lane permutation**: permute residuals of the covariates-only model, 10,000 permutations, seed fixed at freezing.
- **Multiplicity:** Holm across these three tests, family-wise α 0.05 (G0b-3).
- **Comparator:** the HR-only Δ correlation, reported as in H2.

HR enters as a covariate in every test, so each answers whether the representation changes with PCWP beyond ΔHR.

### Dense PA-pressure tracking (secondary; G0b-1)

This is labelled **PA-pressure tracking, not PCWP tracking**. PAD agreed poorly with ΔPCWP (ρ 0.50, CI 0.05–0.74, n = 22), and PAM was better only within overlapping CIs (Phase 0b §3.2).

- **Model:** per patient, over windows that are both clean and PA-like:
  logit_w = a + β·z(PAM_w) + γ·HR_w + ns(t_w; 4 df) + e,
  with z standardised within patient.
- **Spline:** natural cubic, 4 df; interior knots at the 25%, 50% and 75% quantiles of window time; boundary knots at the first and last window.
- **Test:** one-sample t-test of the per-patient β across patients, two-sided α 0.05. Report mean β with 95% CI, and n patients and windows.
- **Sensitivity:** a quadratic time term instead of the spline; PAD instead of PAM; D1; D2.
- **Input:** the student logit, patch only. Arm features in dense mode are exploratory only.
- **Stated limit:** no time adjustment can separate a direct drug effect on the ECG that follows the pressure's time course. A positive result shows co-variation with PA pressure during the infusion, not that the ECG senses pressure.

### H1 (secondary): baseline discrimination

- **Input:** student logit at the baseline state, patch ECG, n = 72.
- **Outcomes:** AUROC for PCWP > 15 and > 18, with patient-bootstrap 95% CIs; Spearman ρ with continuous PCWP.
- **Comparators** (logistic regression, leave-one-patient-out predictions): **HR-only** and **HR + age + sex** (R-A).
- **ΔAUROC** for student vs HR + age + sex is reported with a paired bootstrap CI, not tested.
- **Multiplicity:** Holm across the two AUROC-vs-0.5 tests.
- **Sensitivity:** Mac-Lab lead I where present.

### H3 (secondary): device transfer on SJLIFE (estimation only)

As in protocol Phase 4:
- **Models:** teacher on the clinical 12-lead; student on clinical lead I and on the watch.
- **Agreement**, for each of: student-clinical-I vs teacher, student-watch vs teacher, and student-watch vs student-clinical-I:
  - ICC(3,1);
  - Bland-Altman on logits;
  - kappa at the teacher threshold (0.46 on probability).
- **Uncertainty:** all with patient-bootstrap CIs, set against the Phase 1 PTB-XL test-retest noise floor.
- **Range restriction:** the range of teacher outputs and the number above threshold are reported.
- **Timing:** watch–clinical gap median 66 min; 4 pairs > 2 h.
- **No anchor analysis:** no physiological anchor exists, so it is not run.
- **Device adaptation (optional):** reported only cross-validated, never as primary.

### H4 (secondary): construct check on PTB-XL

- **Comparison:** logit for PCWP > 15 for LVH, LAO/LAE, AFIB, CLBBB and LVOLT vs NORM, in a linear model adjusted for age and sex.
- **Effect size:** the coefficient divided by the NORM SD, with a patient-bootstrap 95% CI.
- **Data:** teacher on all PTB-XL; student on fold 10 only, with the fold-10 n per label reported (LVOLT may be about 18).
- **Direction and multiplicity:** positive direction expected; Holm across the 5 labels within each model.
- **Blinding:** teacher output has not been examined by label (Phase 0), and stays unexamined until this plan is frozen.

---

## 4. Multiplicity summary

| Family | Tests | Control |
|---|---|---|
| H2 primary | 1 (b, patch, primary set) | α 0.05, two-sided |
| H2-arm | 3 (QT, QRS amplitude, ECGFounder 4-PC block) | Holm, FWER 0.05 |
| Dense | 1 (β, student) | α 0.05; secondary |
| H1 | 2 (AUROC > 15, > 18) | Holm |
| H4 | 5 labels per model | Holm within model |
| H3, sensitivities (S1–S8), mixed model, HR-only comparison | none | estimation only |

Families are not combined. The primary claim rests on H2 alone.

## 5. Power (as reported in Phase 0b)

**Two-state.** Minimum detectable partial r at 80% power, Fisher z, 3 covariates (`results/phase0b_twostate_mde.txt`):

| n | α 0.05 | α 0.025 |
|---|---|---|
| 24 (primary, before rhythm and window exclusions) | 0.58 | 0.62 |
| 22 (systemic) | 0.60 | 0.65 |
| 18 (S1, S3) | 0.67 | 0.71 |
| 16 | 0.71 | 0.75 |
| 10 (nitroprusside) | 0.89 | 0.91 |

- After baseline PCWP, elapsed time and Mac-Lab ΔHR, 60% of the ΔPCWP variance remains (n = 24).
- Only a large effect is detectable; a moderate one will probably be missed.
- Rhythm and window exclusions can only lower n.
- In the Holm-adjusted arm, the first test runs at α 0.0167, so its minimum detectable effect is slightly above the α 0.025 column.
- The ECGFounder block test (4 PCs) has no single-r equivalent and was not separately simulated.

**Dense.** Simulation on the real PA window series of the 20 dense patients; 2,000 simulations per cell, seed 20261204 (`results/phase0b_power2.txt`).
- **False-positive rate at β = 0:**
  - linear time term: up to 0.64;
  - quadratic: ≤ 0.075;
  - spline (4 df): ≤ 0.057 (0.070 with a doubled step drift).
- **Power, saturating drift, spline:** β 0.2 → 0.65; 0.3 → 0.95; 0.4 → ≥ 0.99. β is in output noise SD per within-patient SD of pressure.
- **Lower-power cases:**
  - patient-to-patient slope SD 0.5 (quadratic): 0.36, 0.66 and 0.90 at β 0.2, 0.3 and 0.4;
  - step drift at 30% (spline, β 0.2): 0.55.
- **Assumed, not estimated:** output noise SD, AR(1) ρ 0.55, slope SD 0.3, drift amplitude 1.5 SD ± 50%. Power is conditional on these.

**H1.** Hanley–McNeil normal approximation (`src/prereg_h1_power.py`, `results/prereg_h1_power.txt`). Smallest AUROC detectable against 0.5 at 80% power, n = 72:
- α 0.05: 0.68 for both thresholds;
- α 0.025: 0.69 (> 15) and 0.70 (> 18).

## 6. Rhythm (R-F) and missing data

**Blinded rhythm over-read, before any model output:**
1. A script exports, for every pair, ECG strips from each state: the patch, plus Mac-Lab leads where present, from the ±60 s windows.
2. Strips are shuffled across patients and states. Record ID, state and all pressures are hidden; the key is stored separately.
3. **Reader 1: Rugved Parmar** (clinician), blinded as above, labels each strip as one of: sinus; AF/flutter; atrial-paced; ventricular-paced (including biventricular); other/uninterpretable.
4. **Reader 2 (optional; slot reserved):** a second clinician, blinded the same way, labels a random 20% of strips. The sample is drawn by script with seed 20261206 before reader 1 starts. Agreement is reported as Cohen's kappa with a bootstrap 95% CI. **Reader 1's labels are used for all analyses**; reader 2 is for agreement only. If no second reader is available, this is reported as not done.
5. Labels are committed before the key is joined and before any model is run.

**Use of the labels:**
- **Primary:** AF and paced rhythms are **included**. A pair is **excluded** if its rhythm class differs between states; "uninterpretable" at either state counts as different.
- **S7:** additionally excludes pairs labelled AF/flutter or ventricular-paced at either state.
- **Dense:** a patient whose rhythm class differs between states is dropped.
- **Limit:** pacing spikes may not be visible on the 500 Hz processed patch. Mac-Lab leads, where present, help.

**Missing data:** no imputation. A pair or patient without the required clean windows is missing for that analysis and is listed.

## 7. Order of work and blinding

1. Drafts v1 and v2 reviewed and approved (done).
2. Clean-window thresholds computed on PTB-XL/CODE-15% and inserted (done, section 2.2).
3. Freeze: this file committed; the hash is recorded in `reports/phase1.md`.
4. Phase 1: teacher on PTB-XL/CODE-15%, the teacher part of H4, and the noise floor.
5. Phase 2: train the student. No SCG-RHC or SJLIFE ECG is used in steps 4–5.
6. Append the student weights hash as a dated, non-substantive amendment.
7. Run the SCG-RHC rhythm over-read (section 6), the clean-window check and patch polarity. Commit the resulting final n and exclusion list.
8. Only then pass SCG-RHC windows to the models, in one scripted run per family.

## 8. Deviations policy

- **Log:** any change after freezing goes in `prereg/deviations.md`, with the date, what changed, why, and whether any outcome-linked model output had been seen.
- **Both versions:** where possible, the frozen analysis is run as written **and** the deviated one is run too. Both are reported, and the frozen one is labelled primary.
- **Exploratory work:** analyses not in this plan go in a separate, labelled "Exploratory" section.
- **Code errors:** errors found after the run are fixed and reported with before/after numbers.
- **No substitution:** a null or negative result is never replaced by a different test, input, window or subset.

## 9. Resolution of the nine [DECIDE] items from draft v1

| # | Item | Final resolution |
|---|---|---|
| 1 | ECG window, clean-window rule, minimum windows | **R-C:** ±60 s around each wedge; median across clean 10-s windows; ≥ 3 clean windows per state, otherwise missing; no extension; ±2 min is sensitivity only. Clean-window thresholds fixed on PTB-XL/CODE-15% only (2.2). |
| 2 | Patch polarity | **R-D:** one polarity per recording from the whole-recording median beat, set before any model output, applied to both states; number flipped reported. |
| 3 | Tracking criterion | **R-B:** claim rests on b > 0 with 95% CI excluding 0 in the ΔHR-adjusted model. HR-only comparison reported with its CI as supporting evidence, not a condition. |
| 4 | ECGFounder test | **R-E:** 4 PCs (not 8), PCA fitted on PTB-XL lead-I embeddings; Freedman–Lane permutation for the PC block given the covariates. |
| 5 | Extra sensitivity sets | **R-G, proposal accepted:** S5 (no co-treatment: drop TRM158, 163, 267) and S6 (drop TRM203). |
| 6 | Dense scope | **R-G, proposal accepted:** inhaled NO excluded from dense; arm features exploratory only in dense mode. |
| 7 | H1 demographics | **R-A:** age and sex found in `processed_data/<record>.json` (83/83); H1 comparator = HR + age + sex, with HR-only also reported. Draft v1's "absent" was wrong (0.2). |
| 8 | AF and paced rhythm | **R-F:** primary includes AF and paced; pairs whose rhythm differs between states are excluded; S7 excludes AF and ventricular-paced pairs; labels from a blinded over-read before outcomes (section 6). |
| 9 | H3 ICC form | **R-G, proposal accepted:** ICC(3,1), matching Phase 0b. |

Also accepted under R-G (smaller proposals embedded in the text):
- TRM199 is out of H1 (n = 72).
- 4 df spline with knots at window-time quartiles.
- 10,000 permutations.
- Patient-bootstrap seeds fixed at freezing.
- Student evaluated on PTB-XL fold 10 for H4.

---

## Amendment 1 (2026-12-05, non-substantive): frozen student weights

As required by §2.4 item 1 and §7 step 6: the lead-I student used for H1, H2 (primary), dense and H3 is `models/student_base.pt`, sha256 `ca0e6d89f9b50f24eb4cbff163d695b46c538893f2e292d1d8d1a183713ede89` (1,048,740 parameters; trained by `src/phase2_train.py` variant `base`, best validation epoch 10 of 15). Its input pipeline is fixed by `prereg/deviations.md` item 1. Held-out PTB-XL evaluation: `reports/phase2.md`. No SCG-RHC or SJLIFE data were used.

## Amendment 2 (2026-12-05, non-substantive): student unvalidated on the patch

The student's agreement with the teacher was checked only on 12-lead-cart lead I (PTB-XL). On the chest patch it is **unvalidated against the teacher**. The Mac-Lab lead-I analysis (S3) is therefore reported alongside the patch primary in every H2 table and figure, as the cross-check. The primary analysis and the claim criterion are unchanged. See `prereg/deviations.md` items 3–5 (item 3: base chosen after the held-out evaluation; item 5: over-read packet).
