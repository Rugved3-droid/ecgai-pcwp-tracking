# Deviations and clarifications after freezing (plan frozen at `bb2510a`, 2026-12-05)

Each entry: date; what; why; whether any outcome-linked model output had been seen.

## 1. 2026-12-05: teacher filter variant was not prespecified (clarification, not yet a change)

- **What:** `prereg/analysis_plan.md` does not say whether the teacher (and so the student targets) uses the unfiltered input or the 0.5–40 Hz band-passed input. Phase 1 computed both (`src/preprocess.py`, variants `raw` and `bp`).
- **H4 (PTB-XL):** reported for both variants. `raw` was labelled primary in `src/phase1_analysis.py` at analysis time, not in advance. The conclusions are the same: all 5 effects are positive and Holm-significant in both, effect sizes within 0.06 SD of each other (largest difference CLBBB, 0.053) (`results/phase1_h4.csv`).
- **Why it matters beyond H4:** on CODE-15%, `raw` and `bp` teacher logits correlate only 0.46 (PTB-XL 0.98), because CODE-15% exams are not baseline-corrected (`results/phase1_filter_diag.txt`). The variant must be fixed before Phase 2 (distillation targets) and before any SCG-RHC or SJLIFE model run (H1–H3).
- **Outcome-linked model output seen:** none. No model has been run on SCG-RHC or SJLIFE.
- **Resolution (2026-12-05, GATE 1 decision (a), approved by Rugved Parmar; recorded before any Phase 2 training):** one 0.5–40 Hz filter, applied identically to every ECG input from here on:
  - **teacher 12-lead inputs** (PTB-XL, CODE-15%, SJLIFE clinical);
  - **student training inputs** (lead I from PTB-XL and CODE-15%);
  - **all later student inference** (SCG-RHC patch, SCG-RHC Mac-Lab lead I, SJLIFE watch, SJLIFE clinical lead I).
- **Exact filter:**
  - **Design:** Butterworth band-pass, order 2, corners 0.5 and 40 Hz, at fs = 500 Hz, as second-order sections: `scipy.signal.butter(2, [0.5, 40], "band", fs=500, output="sos")`.
  - **Application:** zero-phase forward–backward with `scipy.signal.sosfiltfilt(sos, x, axis=0)` and default padding (`padtype="odd"`, `padlen` = scipy default). Applied per lead to the whole 10-s window. Forward–backward filtering squares the magnitude response and gives zero phase.
  - **Code:** `src/preprocess.py` (`variant(x, "bp")`).
  - **Versions:** scipy 1.10.1 in `.venv-teacher` (teacher), scipy 1.14.1 in `.venv` (student). The function and its defaults are the same in both.
- **Order of operations:**
  1. Resample to 500 Hz if needed (CODE-15% 400 → 500 Hz and SJLIFE watch 512 → 500 Hz, both with `resample_poly`).
  2. Filter.
  3. For the student only: downsample 500 → 250 Hz with `resample_poly(x, 1, 2)`. The 40 Hz corner is below the new 125 Hz Nyquist frequency.
  4. Normalise per ECG: teacher over all leads jointly; student over its single lead.
  - In training, noise and wander augmentation are added **before** the filter, so the student sees them through the same filter it will meet at inference.
- **Feature-extraction filters are not affected.** The internal filters of `src/features.py` (R-peak detection 5–25 Hz; median beats 0.5–40 Hz, order 2) operate on the unfiltered signal, as frozen at `04c6adf`.

## 2. 2026-12-05: H4 primary variant changed to the filtered (bp) results

- **What:** H4 is reported with the **bp** variant as primary, for consistency with clarification 1. Phase 1 had labelled `raw` primary at analysis time.
- **Seen before choosing:** **both** variants' H4 results (`results/phase1_h4.csv`) were seen before this choice.
- **Effect on conclusions:** none. All 5 labels are positive and Holm-significant in both variants; effect sizes differ by ≤ 0.06 SD (largest: CLBBB, 0.053). Both are reported.
- **Outcome-linked model output seen:** none on SCG-RHC or SJLIFE.

## 3. 2026-12-05: frozen student chosen as `base` after the held-out evaluation (deviation)

- **What:** the frozen plan (§2.4 item 1) says the lead-I student is frozen at GATE 2. It does **not** say how a variant would be chosen if more than one were trained. Two were trained: `base` and `flip` (random polarity augmentation). `base` was frozen (Amendment 1).
- **When the choice was made:** `src/phase2_eval.py` labels `base` "primary" in its docstring and tables. That file was last written at 10:56 on 2026-12-05 (file timestamp), before the one-time evaluation at about 16:36. It was first committed afterwards (`daca253`), so git cannot confirm the labelling preceded the evaluation. The choice is therefore recorded as made **after** folds 9–10 were seen.
- **Held-out difference** (folds 9–10, n 4,381; `results/phase2_agreement.csv`): ICC(3,1) **0.891** (base) vs **0.895** (flip); κ 0.766 vs 0.755; Spearman 0.905 vs 0.902. The CIs overlap, so neither variant is better.
- **Why base:** patch polarity is handled by the frozen per-recording rule (plan §2.3), so polarity augmentation is not needed. `base` is also the simpler model.
- **Outcome-linked model output seen:** none. No model has been run on SCG-RHC or SJLIFE.

## 4. 2026-12-05: the student is not validated on the chest patch (clarification of reporting)

- The student has been checked against the teacher only on 12-lead-cart lead I (PTB-XL; `reports/phase2.md`). Its behaviour on the chest patch ECG is **not validated against the teacher**: no patch recording has a simultaneous 12-lead ECG suitable for the teacher (all 12 leads exist in only 4 SCG-RHC procedures, G0-1).
- **Cross-check:** the Mac-Lab lead-I analysis (sensitivity set S3, already in the plan) is reported **alongside** the patch primary in every H2 table and figure, not only in a sensitivity appendix. The primary analysis and its claim criterion are unchanged.
- Recorded in the plan as Amendment 2.
- **Outcome-linked model output seen:** none.

## 5. 2026-12-05: how the blinded over-read packet was built (clarification of plan §6)

Built by `src/overread_packet.py` before any clean-window check, polarity rule or model run on SCG-RHC.
- **Strips:** one 10-s strip per state for each of the 24 candidate pairs (48 strips). The window is [wedge timestamp − 10 s, wedge timestamp), one of the 12 primary ±60 s windows. Each strip shows the patch and every Mac-Lab ECG lead in the processed record, at 25 mm/s and 10 mm/mV with calibration pulses. The display filter is a 0.5 Hz high-pass only, so pacing spikes are not smoothed.
- **Labels:** reader 1 labels one strip per state, so that strip's label is the state's rhythm class.
- **Fixed options:** sinus; AF/flutter; atrial-paced; ventricular-paced (incl. biventricular); other (free text); uninterpretable. Plan §6 had "other/uninterpretable" as a single option; it is split here so the two can be told apart. "Uninterpretable" at either state still counts as a rhythm change (§6).
- **Open item, to be settled before the key is joined:** whether "other" at both states counts as the same class. Proposal: the same class only if the free text names the same rhythm.
- **Reader 2:** a random 10 of the 48 strips (20%, seed 20261206), drawn by the same script before reader 1 starts.
- **Blinding:** random strip IDs (seed 20261207). The key (`overread/KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv`) is committed together with a sha256 manifest of the images. The key is not joined until reader 1's labels are committed.
- **Not hidden:** the number and names of the leads shown (4 to 9 rows). Two strips from the same patient may look alike.
- **Outcome-linked model output seen:** none.

## 6. 2026-12-05: over-read with 3 strips per state, majority rule and rhythm-stability set (change; before any labels)

Decided by Rugved Parmar before any strip was labelled. This replaces the strip design in item 5; the rest of item 5 still applies.
- **Reason:** a single strip could miss intermittent pacing, which nitroprusside-induced tachycardia can switch off.
- **Strips** (`src/overread_packet.py` version 2): three 10-s strips per state, 144 in total. Strip IDs were drawn again, with 4 digits, seed 20261208.
  - **start:** the first 10-s window of the ±60 s analysis window around the wedge timestamp;
  - **middle:** [wedge − 5 s, wedge + 5 s);
  - **end:** the last 10-s window.
  - Only TRM255 baseline is clipped (wedge at 32 s): its start strip is [2, 12) s, the first analysis window inside the recording.
- **Reader 2:** a fresh random 20% sampled at the pair level, seed 20261206: round(0.2 × 24) = 5 pairs, with all 6 strips of each (30 strips).
- **Superseded packet:** the 48-strip version (`1e44d1f`) was never labelled, and its images were deleted. Its key remains in git history.
- **State rhythm:** the majority label of the state's 3 strips. Uninterpretable strips are ignored.
  - A state with one interpretable strip takes that strip's label.
  - **No majority (confirmed by Rugved Parmar, 2026-12-05, before any labels):** a state with **no majority** (e.g. 1 vs 1 after ignoring an uninterpretable strip, or three different labels) is treated as **uninterpretable**, so its pair is excluded from the primary under the plan rule (§6).
  - A state with **no interpretable strip** is uninterpretable.
- **Primary (plan §6, unchanged):** a pair is excluded if its two state labels differ. Under the plan rule, "uninterpretable" at either state counts as different, so such pairs are already excluded from the primary.
- **New sensitivity set S9, rhythm stability:** additionally excludes pairs with a mixed state (the 3 strips do not all agree, counting only interpretable strips) or a state with no interpretable strip.
  - Under the plan rule the second condition already excludes the pair from the primary, so it adds nothing to S9 beyond the primary; it is listed for completeness.
  - S9 is reported like S1–S8.
- **"Other":** two "other" labels (across states, or across strips within a state) are the same class only if the free text names the same rhythm.
  - **Fixed vocabulary (decided by Rugved Parmar, 2026-12-05, before any labels):** `other_text` must be exactly one of `junctional`, `atrial tachycardia`, `SVT`, `complete heart block`, `second-degree AV block`, `idioventricular`. Matching is exact after lower-casing and trimming spaces.
  - Any other `other_text` is flagged by script for Rugved Parmar to recode into the vocabulary, or into one of the main options. The recoding is done blind to the key and committed before the key is joined.
- **Labelling conventions:**
  - Label the underlying rhythm only; ectopy goes in the free-text comment.
  - AV-sequential pacing counts as ventricular-paced.
  - Atrial flutter counts as AF/flutter.
  - Sinus with first-degree AV block or with ectopy counts as sinus.
- **Outcome-linked model output seen:** none. No clean-window check, polarity rule or model has been run on SCG-RHC.

## 7. 2026-12-05: reader 1 changed from Rugved Parmar to an AI model reviewed by Rugved Parmar (change; before any labels)

Decided by Rugved Parmar. No strip had been labelled (`overread/labels_reader1.csv` was blank when this was recorded).
- **What:** plan §6 named Rugved Parmar (clinician) as reader 1. **Reader 1 is now an AI model:** a fresh Claude Code session, started in a separate folder outside this repository (`D:\overread_reader1\`).
  - **What it is given:** only the 144 reader-1 strip images, the blank label template (`labels_reader1.csv`) and `README.md`.
  - **What it is not given:** the key, the manifest, the reader-2 files, the repository or any study data.
- **Human review:** Rugved Parmar reviews every AI label. Each override is recorded with the original AI label, the final label and a reason. The final labels are committed before the key is joined.
  - **Proposed for confirmation:** the analyses use the final, reviewed labels, and the unreviewed AI labels are kept and reported.
- **Reader 2 unchanged:** Md Fahim (human clinician) labels the reader-2 sample (5 pairs, 30 strips, seed 20261206). That sample now measures **AI–human agreement** (Cohen's κ with bootstrap 95% CI). Agreement between reader 2 and the reviewed labels is reported too.
- **How isolated the AI reader is:** it works in a separate folder and is told to use only those files. Whether it can read other folders on the same computer depends on that session's permission settings; this is a procedural safeguard, not a technical one unless those settings deny it.
- **Disclosure:** stated in the methods as a limitation: rhythm labels were produced by an AI model with clinician review, not by an independent clinician reader.
- **Outcome-linked model output seen:** none. No clean-window check, polarity rule or model has been run on SCG-RHC.

## 8. 2026-12-05: revised labelling conventions (version 2), set after seeing blinded AI labels (change; before any labels are committed or the key is opened)

Decided by Rugved Parmar.
- **What was seen first:** reader 1's AI labels (deviation 7), blind. Rugved Parmar had no access to the key, the state or any pressure. No label has been committed and the key has not been opened.
- **Why disclose this:** the conventions are therefore not independent of the labels: they were revised after seeing how the AI labelled the blinded strips. They were not revised in light of record identity, state or outcome.

**Revised conventions** (they apply to the final reviewed labels; where version 1 differs, version 2 wins):
1. **Pacing spikes:** visible on ANY row, including the patch → ventricular-paced. Reason: the cath-lab ECG sampling rate may not resolve pacing spikes, or the cath-lab system may filter them out.
2. **Wide QRS with P waves:** a P wave before every QRS and no spike on any row → sinus, with the BBB pattern noted in the comment.
3. **Regular wide rhythm with AV dissociation:** no spike → other: complete heart block. Any spike → ventricular-paced.
4. **No P waves:** regular, no spike → other: junctional.
5. **Cath-lab leads flat or artefactual:** read from the patch.
6. **Mixed paced and intrinsic beats in one strip:** ventricular-paced if paced beats are the majority; otherwise the intrinsic rhythm. The mix is noted in the comment.

**Sampling rates** (from Phase 0/0b, `results/phase0b_raw.txt`, `reports/phase0b.md` §4):

| Source | Raw rate | Notes |
|---|---|---|
| Mac-Lab ECG and pressure, raw export | **240 Hz** | 22 of the 24 pairs have 240 rows per second of recording. Two records have 235 and 186 rows per second, consistent with export gaps; not investigated. |
| Patch ECG, raw | **1,024 Hz nominal** | All 24 pairs. The time steps alternate with 819 Hz. |
| Processed records shown on the strips | **500 Hz** | Both sources are resampled to 500 Hz. |

- At 240 Hz the samples are 4.2 ms apart, so a pacing spike of about 0.5–1 ms can be missed or flattened.
- The Mac-Lab's internal acquisition rate and any pacing filter applied before export are not documented in the dataset files we have.

**Points to settle before the key is joined:**
- **No route to atrial-paced.** Rule 1 as written sends any visible spike to ventricular-paced, which leaves no route to "atrial-paced" (a spike followed by a P wave and an intrinsic QRS). Whether atrial-only pacing should stay "atrial-paced" needs Rugved Parmar's confirmation.
- **Rule 6 against rule 1:** a strip with spikes where intrinsic beats are the majority would be ventricular-paced under rule 1 but intrinsic under rule 6. Proposed: rule 6, the more specific rule, takes precedence.
- **Labels made under version 1:** the existing AI labels were made under version 1. The final labels are Rugved Parmar's review under version 2, with the AI labels kept unchanged for the AI–human comparison.
- **Reader 2** (Md Fahim) should label under version 2, so that agreement is measured under the same rules.

**Instructions file:** the version-2 conventions are copied into `D:\overread_reader1\README_v2.md` (sha256 `24034c5007805ecb6d6b957506f2e49e2ac029f9e37e8d5e46f406ae533f66cc`).

**Note (2026-12-05):** the line "Use `uninterpretable` only when no row allows a rhythm judgement." in `README_v2.md` (under "Conventions kept from version 1") was added by the AI assistant (Claude Code), not specified by Rugved Parmar, and was approved by Rugved Parmar after the fact. `README_v2.md` is unchanged: sha256 `24034c5007805ecb6d6b957506f2e49e2ac029f9e37e8d5e46f406ae533f66cc`, as recorded above.

**Outcome-linked model output seen:** none. No clean-window check, polarity rule or model has been run on SCG-RHC.

## 9. 2026-12-05: AI v2 labels accepted without strip-by-strip clinician review; new sensitivity set S10 (change; before the key was opened)

Decided by Rugved Parmar. Recorded and committed before the key was opened.
- **What:** Rugved Parmar accepted reader 1's AI labels under the version-2 conventions (`labels_reader1_v2.csv`) as they stand, without reviewing strips one by one. So the human review promised in deviation 7 ("Rugved reviews every AI label and records overrides") **was not done**, and the proposal there to use clinician-reviewed labels does not apply.
- **Final reader-1 labels:** `overread/labels_reader1_v2.csv`.
- **Also kept:**
  - `labels_reader1.csv`: AI labels under version 1;
  - `reader1_confidence.csv`: version-1 confidence per strip;
  - `changes_v2.csv`: the 70 strips the AI re-read under version 2, with old label, new label, version-2 confidence and reason. The rhythm label changed in 31 of them.
  - Copied unchanged from `D:\overread_reader1\`. Files in that folder that were not copied: `review_sheet.csv` and `scratch/`.
- **Checks before the key was opened:**
  - All 144 strips are labelled.
  - Every label is one of the 6 options.
  - Every `other_text` is on the fixed list (version 2: junctional 6, complete heart block 2), so no recoding was needed.
  - `changes_v2.csv` agrees with the difference between the two label files.

| File | sha256 |
|---|---|
| `labels_reader1_v2.csv` | `8a4b22f0afb4a7ded312065372f30600727aea444174787b9546069b63ed4fdc` |
| `labels_reader1.csv` | `3fcf731cc75a0a7ce3cefce91f4f1894fd1296eeeed5e3c48c10181813891c3f` |
| `reader1_confidence.csv` | `86f28aba233e988dd3176d52f9239b250bb689ed9d70a31ec2d2ebf6e14b3601` |
| `changes_v2.csv` | `ba3c072a57e7176744e5b4cd21b23f71560c4bfd07ef22681cba85d8456fb1f4` |

- **Safeguard, new sensitivity set S10, low-confidence strips:**
  - S10 excludes any pair with at least one low-confidence strip at either state, in addition to the primary exclusions.
  - **A strip's confidence:** its version-2 confidence (`changes_v2.csv`) if it was re-read under version 2, otherwise its version-1 confidence (`reader1_confidence.csv`). This definition was fixed here, before the key was opened.
  - **Counts:** version 1 has 67 of 144 strips low. Of the 70 re-read strips, 47 are low under version 2.
  - S10 is reported like S1–S9.
- **Reader 2** (Md Fahim, 5 pairs, 30 strips) is unchanged. That comparison is now between the unreviewed AI labels and a human reader.
- **Disclosure in the methods:** rhythm labels came from an AI model and were accepted by the clinician without strip-by-strip review. Reader-2 agreement, S9 and S10 are the checks.
- **Outcome-linked model output seen:** none. No model has been run on SCG-RHC.

## 10. 2026-12-05: TRM267 passes the wrap rule; new sets S11 and S12; Phase 3 implementation details fixed before any model run (change + clarifications)

Decided by Rugved Parmar after the step-7 n were seen (`2ac4a37`). Recorded and committed before any model, feature or embedding was computed on SCG-RHC.

**A. TRM267 and the int32-wrap rule (change):**
- The wrap rule (plan §2.2, component W) targets corrupted raw samples.
- TRM267's processed patch sits on a steady DC offset of about +220 to +230 mV, under an intact ECG. The 0.5–40 Hz input filter removes that offset.
- So the rule is judged not to apply to TRM267, and its windows are evaluated without W. All 24 W failures in step 7 were TRM267's; no other record is affected.
- **Primary n = 22** (excluded: TRM166 for rhythm, TRM243 for clean windows).

**B. New sensitivity sets:**
- **S11, literal wrap rule:** TRM267 excluded, n = 21.
- **S12, primary + TRM166:** TRM166's only exclusion is a rhythm change, and that rests on a low-confidence call between complete heart block and ventricular pacing.
- Both are reported like S1–S10, with the primary model.

**C. Implementation details the frozen plan leaves open, fixed now, before any model run:**
1. **Seeds:** the plan says "seed fixed at freezing" for the patient bootstrap and the Freedman–Lane permutation but gives no number. The project seed **20261205** is used, the only seed recorded at freezing (`results/prereg_clean_thresholds.json`).
2. **Patch polarity (§2.3):**
   - **Median beat:** the whole-recording median beat of the processed patch, from `src/features.py` `median_beat` (0.5–40 Hz band-pass, beats aligned on `rpeaks`, beats with r < 0.85 to the template dropped). Non-finite samples are set to 0 first.
   - **Largest QRS deflection:** the sample of largest absolute value within ±100 ms of the fiducial. The recording is flipped if that sample is negative.
   - **Scope:** applies to every patch recording used (pairs, dense and H1). Mac-Lab leads are not flipped.
3. **Student input:**
   - one 10-s window (5,000 samples, 500 Hz, as stored, polarity applied) → `prep()` of `src/phase2_train.py` without augmentation (0.5–40 Hz filter, 500 → 250 Hz, z-score) → `models/student_base.pt`;
   - output: the PCWP > 15 logit.
   - **State value:** the median over clean windows (plan §2.1).
4. **ECG-derived HR per window:** 60 / median RR from `src/features.py` `rpeaks`, as in the clean-window check. The state value is the median over clean windows.
5. **QT and QRS amplitude:** `src/features.py` `features()` v1 with the frozen parameters (`results/phase0b_features_dev_choice.json`: QF 0.08, QS 13, QT thr, TF 0.2), per clean window (`qt`, `qrs_ptp`). The state value is the median of the windows where the feature is measurable. A state needs at least 1 measurable window; otherwise the pair is missing for that feature and is listed.
6. **ECGFounder:**
   - **Model and input:** `src/encoder.py` (sha256-pinned 1-lead checkpoint), its own `prep()`, applied per clean patch window after polarity.
   - **PCA:** fitted on the 1,024-dimensional embeddings of PTB-XL folds 1–8 lead I (all 17,418 ECGs). Each dimension is first z-scored with the folds 1–8 mean and SD, as in Phase 0b §4.1.
   - **Use:** the first 4 PCs; state value = the median over clean windows.
7. **Freedman–Lane:**
   - **Statistic:** the partial F for adding ΔPC1–4 to the regression of ΔPCWP on ΔHR, baseline PCWP and elapsed time (with intercept).
   - **Permutations:** permute the residuals of the covariates-only model, add them back to its fitted values, and refit both models; 10,000 permutations. p = (1 + #{F_perm ≥ F_obs}) / (1 + 10,000).
8. **H2 partial r:** the correlation of the residuals of Δlogit and of ΔPCWP, each regressed on the 3 covariates. Bootstrap: 2,000 resamples of patients.
9. **HR-only comparison:**
   - The HR-only model (`results/phase2_hr_model.json`) is linear in HR with a positive slope, so ρ(Δ HR-only model, ΔPCWP) = ρ(ΔHR, ΔPCWP).
   - Difference: ρ(Δlogit, ΔPCWP) − ρ(ΔHR, ΔPCWP), paired bootstrap of patients, 2,000 resamples.
10. **Mixed model:**
    - statsmodels MixedLM, REML: logit ~ PCWP + HR + elapsed + (1 | patient).
    - Two rows per patient (baseline elapsed = 0; on-drug elapsed = wedge-to-wedge minutes), primary set.
11. **Dense:**
    - **Windows:** the record-grid 10-s windows of `results/phase0b_pa_windows.csv` that are PA-like, lie between baseline wedge − 120 s and on-drug wedge + 300 s, and are clean (patch, c 0.54).
    - **Model:** per patient OLS of logit_w on 1 + z(PAM_w) + HR_w + time basis.
    - **Spline basis:** natural cubic spline in the truncated-power form (Hastie et al., *Elements of Statistical Learning*, eq. 5.4–5.5) with knots at the minimum, 25%, 50% and 75% quantiles, and maximum of window time. That gives 4 columns besides the intercept.
    - **Quadratic sensitivity:** t and t², with t centred.
    - **PAD sensitivity:** z(PAD) replaces z(PAM).
12. **H1:**
    - **Cohort:** the 72 first procedures (`src/prereg_h1_cohort.py`). The baseline wedge time is the first PCW timestamp of the BASELINE phase (`results/scg_annotations.csv`).
    - **Windows:** ±60 s, ≥ 3 clean patch windows; otherwise the patient is missing and listed.
    - **AUROC vs 0.5:** tested by the two-sided Mann–Whitney U test.
    - **Comparators:** leave-one-patient-out logistic regression, unpenalised (statsmodels Logit), with features HR, or HR + age + sex (male = 1).
    - **ΔAUROC:** student vs HR + age + sex, paired bootstrap, 2,000 resamples.
    - **Sensitivity:** the student on Mac-Lab lead I where the record has a lead I with ≥ 3 clean windows (no flip).
13. **Sets S3 and S8:**
    - **S3** uses the student on Mac-Lab lead I windows (clean-window check on lead I).
    - **S8** uses c = 0.82 windows.
    - Each set's state values come from that set's own clean windows.

**Outcome-linked model output seen:** none.

## 11. 2026-12-05: POST HOC analyses after GATE 3 (not prespecified; reported separately)

Requested by Rugved Parmar after seeing all Phase 3 results (`63d9341`). They are **post hoc**, are reported in `reports/phase3_posthoc.md` separately from the prespecified results, and change none of the prespecified conclusions. Script: `src/posthoc_gate3.py`; output: `results/posthoc_gate3.txt`.

1. **PH1, H1 with Mac-Lab lead I at baseline, against HR + age + sex:** identical to the prespecified H1 lead-I sensitivity (same n of 49, same methods). The values are read from `results/phase3_h1.csv`; nothing was re-run.
2. **PH2, student baseline logits by rhythm class:** SCG-RHC 24 pairs at baseline (patch and Mac-Lab lead I) against PTB-XL folds 9–10.
   - **PTB-XL classes**, from `scp_codes` in this order of precedence: paced = PACE; AF = AFIB or AFLT; sinus = SR; other = none of these.
   - **Purpose:** to tell domain shift apart from case mix.
3. **PH3, the H2 primary CI in interpretable units:** the Δlogit for a 10 mmHg PCWP fall at each CI bound, divided by:
   - the SCG-RHC between-patient SD of baseline logits;
   - the SD of the student's logits on PTB-XL NORM-reference ECGs (teacher SD also shown).
4. **PH4, H1 wrap rule:**
   - n = 62 stays primary.
   - TRM137 and TRM260 were checked and fail only W, through a steady DC offset under an intact ECG, like TRM267: all samples are > 200 mV (TRM137 about +225, TRM260 about +378), all far below the int32 limit, and all 12 windows of each pass the flat, HR and correlation checks. TRM137 has larger negative excursions (1st percentile −19 mV about its median).
   - So n = 65 with W not applied to these three records is reported as a **post hoc sensitivity**. Its values are the "W not applied" rows of the prespecified run (only these three records fail W in H1).

**Outcome-linked model output seen:** all Phase 3 results had been seen.

## 12. 2026-12-05: physician review of all 144 AI rhythm labels (statement recorded as given)

Statement from Rugved Parmar, recorded verbatim: "Rugved Parmar (physician) reviewed all 144 AI rhythm labels (labels_reader1_v2.csv) with the strip images, with the AI labels visible and blinded to record, state, pressure and model output, and concurred with all 144; no labels were changed."
- **Not independent:** the review was **not independent** of the AI labels, which were visible during it.
- **Timing:** this statement was recorded after the key had been joined (`2ac4a37`) and after the Phase 3 results (`63d9341`). Deviation 9 recorded that at the time the labels were committed (`a5bf4d9`) they had been accepted without strip-by-strip review.
- **No analysis changes:** no labels were changed (`labels_reader1_v2.csv` sha256 unchanged: `8a4b22f0…4fdc`), so no analysis is affected.

## 13. 2026-12-05: Phase 4 (H3, SJLIFE) implementation details fixed before any model run on SJLIFE (clarification)

Recorded and committed before any model was run on SJLIFE.
1. **Pairs:** all 243 pairs that load. Pairing is by file number (Phase 0 §4). There is one pair per participant (243 unique `sudoID`), so the "patient bootstrap" resamples pairs: 2,000 resamples, seed 20261205.
2. **Teacher:**
   - restored RHCNet (`src/teacher.py`, head_relu=True) on the clinical 12-lead `clinical_ecg_N.npy`, shape (1, 12, 5000);
   - lead order I, II, III, aVR, aVL, aVF, V1–V6. The limb-lead order was verified by the Einthoven and Goldberger identities (residual 0 in 40 of 40 checked); the precordial order is assumed;
   - bp variant (deviation 1);
   - logit for PCWP > 15.
3. **Student on clinical lead I:** row 0, 5,000 samples at 500 Hz → `prep()` (0.5–40 Hz, 250 Hz, z-score) → `models/student_base.pt`.
4. **Student on the watch:**
   - the 30-s Apple Watch strip (15,360 samples at 512 Hz) → `resample_poly(x, 125, 128)` to 500 Hz (15,000 samples; deviation 1) → three non-overlapping 10-s windows → student;
   - the watch value is the **median of the three window logits** (the same median-of-windows rule as plan §2.1);
   - no polarity correction: the plan's polarity rule is for the patch only. About 4% of watch–clinical beat correlations are negative (Phase 0 §4); this is reported.
5. **No exclusions on ECG quality or output** (plan §1.4).
6. **Metrics** for student-clinical-I vs teacher, student-watch vs teacher, and student-watch vs student-clinical-I:
   - ICC(3,1), Spearman, Bland–Altman on logits, κ at P > 0.46 (the functions of `src/phase2_eval.py`);
   - bootstrap CIs;
   - set against the Phase 1 noise floor (bp, all gaps: ICC 0.755, κ 0.608).
7. **Range restriction:** teacher logit range, IQR and the number above the threshold. The watch–clinical time gap is reported.

**Outcome-linked model output seen on SJLIFE:** none.

## 14. 2026-12-05: further POST HOC items requested after GATE 3 (not prespecified)

Requested by Rugved Parmar as additions to the post hoc set of item 11, after all Phase 3 results had been seen. Script: `src/posthoc2.py`; output: `results/posthoc2.txt`. Reported separately from the prespecified results.
1. **PTB-XL sinus rhythm by structural label** against SCG-RHC sinus: the "PTB-XL structural-label sinus comparison" requested before Phase 4.
2. **12-lead teacher check:**
   - SCG-RHC procedures with all 12 standard leads available: 4 of 83 (TRM137, TRM159, TRM201, TRM222); **0 of the 24 pair candidates**.
   - So the teacher could not be run on the same patients and windows as the student.
3. **H2 primary, further analyses:**
   - the model without ΔHR, and unadjusted;
   - counts of falls and rises, post minus pre;
   - leave-one-patient-out influence on b;
   - per-patient values for the scatter figure.
4. **Wording correction** to `reports/phase3_posthoc.md` PH2 and PH3:
   - the CI limits a **concordant** score decrease to about 0.11 logit per 10 mmHg fall, and does **not** exclude a **discordant** rise of up to about 0.31 logit;
   - the 1.6-logit sinus shift is not explained by rhythm and is not patch-specific; its cause is unresolved.
5. **RHCNet:**
   - pinned to GitHub `daphneschles/RHCnet` HEAD `9c6bc33` (2023-05-18); git blob hashes of `hnet.py`, both weight files and the demo notebook match the local copy;
   - as-released vs reconstructed fixture in `results/rhcnet_fixture.json`;
   - license MIT: modification and redistribution are permitted with the notice. No weights are redistributed.
- **Item 4 of the earlier request (a new human re-read packet) was cancelled** by Rugved Parmar and not built.

**Outcome-linked model output seen:** all Phase 3 results.

## 15. 2026-12-05: correction to deviation 7, how isolated reader 1 actually was (from the reader session's log)

Found while preparing the manuscript by reading the AI reader's Claude Code session log (session `04ced042`, 22:03–23:48 UTC on 2026-12-05).
- **Model:** `claude-opus-5-5` (Claude Opus 5.5, Anthropic), image input.
- **Working directory:** the session ran with working directory `C:\Users\Deven`, **not** inside `D:\overread_reader1\` as deviation 7 described. It read and wrote the packet in `D:\overread_reader1\` by absolute path.
- **What it had in context:** its startup context included the user's memory index, which carries one line about this project. That line holds commit hashes and phase status only, with no rhythm, record-level or outcome information. The README it read named the repository path and the key's file name (as flagged when the packet was copied).
- **What it did not touch:** a search of the full log finds **no tool call that opened the repository, the key, any SCG-RHC file or any result file**. The only mentions of the repository path and the key file name are inside that memory line, the README text and the session's restatement of the README rule "do not open the key".
- **Conclusion:** isolation was procedural, not technical. No evidence of access to record identity, state, pressure or model output was found.

## 16. 2026-12-05: second reader and reference list (statements recorded as given)

Statements from Rugved Parmar, recorded after all results had been seen.
- **Second reader:** instead of the planned independent, blinded reading of the 30-strip reader-2 sample (deviation 6), Md Fahim reviewed the rhythm labels and **concurred with all of them**. This was not independent of the existing labels, so **no inter-reader agreement statistic (κ) is reported**. No labels changed.
- **Reference list:** the first author compiled the manuscript's reference list, checked every entry against the original sources and edited the final Word file himself. A script then re-checked the edited list against registry metadata and found it consistent.
- **RHCNet authors:** the drafted note was not sent; the paper states only that the issue was identified.
- **Outcome-linked model output seen:** all results.
