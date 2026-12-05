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
