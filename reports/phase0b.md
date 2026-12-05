# Phase 0b report: GATE 0 follow-up (2026-12-04)

Code commit: the commit that contains this file (`git log`). Phase 0 is `81948a7`.

**No ECG model or handcrafted ECG feature was computed on any SCG-RHC or SJLIFE signal.** SCG-RHC was read for pressure, timing, patch-file structure and alignment only. All feature and encoder work used PTB-XL. The preregistration has not been written and the student has not been trained.

Each number below comes from a script in `src/` and a file in `results/` (named in brackets).

---

## 1. Data integrity (step 1) [phase0b_checksums.txt]

| Source | Status at 2026-12-05 03:47 UTC |
|---|---|
| CODE-15% parts 0, 1, 2 | md5 matches Zenodo for all three. Parts 0 and 1 unzipped completely. Part 2 was re-extracted after an interrupted first attempt; `unzip -t` reports no CRC errors in the zip. The extracted file matches the size listed in the zip; its own CRC was not re-checked. |
| Raw Mac-Lab text (93 files) | 84 sha256 OK. 1 was still downloading (TRM259-RHC2). 8 not yet downloaded. |
| Raw patch .mat (83 files) | 26 sha256 OK (all 26 vasodilator records). 57 not yet downloaded. |
| PTB-XL+ 1.0.1 features (new; approved for checking feature measurements only) | `12sl_features.csv`, `unig_features.csv`, `ecgdeli_features.csv`, `feature_description.csv`: all sha256 OK |

No file has failed verification. The full check of all 176 raw files is **not complete**. PhysioNet serves about 250 kB/s per client, so the remaining 63 raw files (~4.8 GB) need several more hours. They are not used by any analysis in this report, which needs only the 26 vasodilator records, all verified. Rerun `bash src/phase0b_checksums.sh` when `logs/download_0b.log` ends with `DONE`.

Access note: SCG-RHC is not on PhysioNet's AWS open-data mirror. Parallel connections do not raise the total rate.

## 2. RHCNet teacher: as released vs ReLU restored [phase0b_heads_summary.csv]

Fixed PTB-XL sample, n = 1,000 ECGs, seed 20261201, no labels examined. "Restored" puts back the ReLU before the final layer (Phase 0). "Released" is the current `main` code.

| Output | Median p, restored | Median p, released | Above threshold, restored / released | Spearman of logits | Pearson of logits |
|---|---|---|---|---|---|
| PCWP > 15 | 0.321 | 0.942 | 28.9% / 99.9% (thr 0.46) | 0.735 | 0.817 |
| mPAP > 20 | 0.547 | 0.903 | 55.8% / 100% (thr 0.52) | 0.202 | 0.249 |
| PVR > 3 | 0.126 | 0.886 | - | 0.299 | 0.411 |
| CO | 0.776 | 0.997 | - | 0.824 | 0.766 |

The released head is not a monotone rescaling of the restored head; the mPAP rank correlation is 0.20. Both are reported for the methods and supplement. The draft note to the authors is `reports/rhcnet_bug_note.md` (**not sent**).

## 3. 6a: can PA pressure be followed continuously through vasodilator titration?

### 3.1 Coverage of the baseline-to-drug interval [phase0b_pa.txt, phase0b_pa_coverage.csv, phase0b_nitroprusside.txt]

The pressure channel in the processed records is the Mac-Lab RHC trace; the raw file is 240 Hz. **Drug start and titration times are not recorded**, so every interval runs from the baseline wedge to the on-drug wedge. "PA-like" = a 10-s window classified as pulmonary artery by waveform shape (`src/pa.py`, ported unchanged from ecg-cpo-papi `s02a_pa_trace.py`; not re-reviewed by eye in this project).

All 25 pairs (including TRM199 and the 2 inhaled-NO pairs):
- Valid pressure for ≥ 95% of the interval: 15.
- PA-like ≥ 5 min: 19; ≥ 10 min: 16.
- PA in ≥ 50% of 2-min bins: 19.
- TRM203 has no valid pressure. TRM248 and TRM267 have only 1.0 and 0.3 min of PA-like signal.

**Nitroprusside only** (12 listed; 11 with both wedge times; **10 after excluding TRM199**):

| Record | Interval (min) | Valid pressure (%) | PA-like (min) | Longest PA gap (min) | 2-min bins with PA / total |
|---|---|---|---|---|---|
| TRM152 | 30.6 | 100.0 | 28.3 | 1.2 | 16/16 |
| TRM158 | 50.9 | 87.5 | 34.2 | 9.0 | 23/26 |
| TRM163 | 19.1 | 100.0 | 10.3 | 2.7 | 9/10 |
| TRM164 | 25.6 | 100.0 | 18.8 | 2.2 | 13/13 |
| TRM198 | 79.2 | 72.4 | 39.0 | **24.3** | 26/40 |
| TRM248 | 32.0 | 99.0 | **1.0** | **20.8** | 4/16 |
| TRM254 | 19.1 | 96.5 | 5.2 | 2.7 | 9/10 |
| TRM255 | 53.1 | 100.0 | 24.0 | 5.3 | 21/27 |
| TRM268 | 17.9 | 93.5 | 3.3 | 2.3 | 8/9 |
| TRM278 | 64.5 | 100.0 | 42.0 | 8.7 | 28/33 |

7 of 10 have valid pressure for ≥ 95% of the interval; 7 of 10 have ≥ 10 min of PA-like signal; **both together: 5 of 10** (TRM152, 163, 164, 255, 278); 9 of 10 have PA in ≥ 50% of 2-min bins. *(Erratum 2026-12-05: this line first said "7 of 10 have … ≥ 95% … and ≥ 10 min"; the script reports the two counts separately.)* (TRM199: 45.6 min, 19.5 min PA-like. TRM235: no on-drug wedge.)

*Fix during this phase:* 2-min bins were counted on absolute time but totalled from the baseline wedge, so one partial bin could be counted twice. They are now counted from the baseline wedge. Per-patient counts moved by 1–2; none of the summary counts changed.

### 3.2 Is PA diastolic pressure (PAD) a usable surrogate for PCWP? [phase0b_pa.txt, phase0b_power.txt]

Tabulated values from the dataset (systemic vasodilators, TRM199 excluded, n = 22):

| Comparison | Bias (mmHg) | SD | r | ρ |
|---|---|---|---|---|
| PAD − PCWP at baseline | +1.82 | 3.57 | 0.83 | 0.81 |
| PAD − PCWP on drug | +4.05 | 4.78 | 0.58 | 0.62 |
| ΔPAD vs ΔPCWP | +2.23 (LoA −6.5 to 10.9) | 4.45 | 0.66 | 0.50 |
| ΔPAM vs ΔPCWP | −0.91 (LoA −8.7 to 6.9) | 3.98 | 0.76 | 0.76 |

- First procedure per patient at baseline (n = 73): PAD − PCWP +2.96, SD 5.10, r 0.80; PAD < PCWP in 11.
- Bootstrap 95% CI for ρ(Δ, ΔPCWP), all 24 pairs excluding TRM199 (inhaled NO included): ΔPAD **0.05 to 0.74**; ΔPAM 0.48 to 0.90.
- Pressures measured from the trace (median 60–81 s from the wedge time) agree less well with ΔPCWP: ΔPAD ρ 0.37 (CI −0.03 to 0.70), ΔPAM ρ 0.57 (CI 0.21 to 0.83), n = 22.
- Trace vs tabulated: PAD bias −1.08 (baseline) and +0.55 (on drug); r 0.84 and 0.80; but ΔPAD r only 0.54. So both the trace measurement and the surrogate itself add disagreement.

**Verdict: PAD cannot be justified as a stand-in for PCWP change in this cohort.** Agreement drops on drug, when it is needed. If a dense analysis is run, it must be labelled **PA-pressure tracking**, not PCWP tracking. PAM agrees better with ΔPCWP than PAD, but the CIs overlap, so this is suggestive, not established.

### 3.3 Dense within-subject inventory [phase0b_dense_inventory.csv]

20 systemic patients, TRM199 excluded, with ≥ 12 PA-like windows from 2 min before the baseline wedge to 5 min after the on-drug wedge:
- Windows: median 88 (25 to 256), total 2,226.
- PAD vs time: median |r| 0.43, negative in 17 of 20.
- Within-patient PAD SD after removing a linear time trend: 2.96 mmHg; lag-1 autocorrelation 0.55.
- AR(1) effective n: median 21 per patient, 587 total.
- Long gaps in TRM198, TRM273, TRM274 (> 20 min). TRM172 and TRM268 have only 25–26 windows.

### 3.4 Raw vs processed files, all 26 vasodilator records (step 5) [phase0b_raw.txt, phase0b_raw_maclab.csv, phase0b_raw_patch.csv, phase0b_raw_patch2.csv]

**Mac-Lab.** No time column. Each raw column was compared with processed pressure (2-s medians), searching every offset and two candidate rates.
- 25 of 26 match processed RHC pressure exactly: r = 1.000 at offset 0, 240 Hz. TRM203 has no pressure in either.
- **Raw adds no pressure coverage in any record.** The raw-minus-processed share of valid pressure in the interval has median 0.00 points.
- **Raw files shorter than processed:**
  - TRM215: 1,640 s raw vs 2,121 s processed; 87.4% vs 99.99% valid in the interval.
  - TRM198: 5,115 s vs 5,218 s, the same within the interval.
  - Where processed got pressure beyond the end of the raw file is not documented.
- TRM199, already excluded, has raw longer than processed (4,323 s vs 3,347 s).
- Earlier "TRM198 errored": the file was incomplete then; it now parses.

**Patch.** MATLAB v5 struct read with `scipy.io.loadmat` (no code executed). Fields: ECG with its own time vector (1,024 Hz nominal, steps alternating with 819 Hz), 3-axis accelerometer (512 Hz), barometer, temperature and humidity (20 Hz).
- Processed patch ECG = raw × 10⁻⁶.
- Raw recordings are longer than processed: median 5,606 s more ECG, all outside the catheterisation span and so without pressure.
- About 10% of raw ECG samples are int32 wrap/saturation values (|x| > 2×10⁸). Processed contains none.
- **Aligned (ECG |r| 0.90 to 1.00; median of all 26 is 0.994): 18 records.** None has invalid samples or gaps > 0.1 s inside the processed span. **For these, raw patch adds no paired ECG.**
- **Not aligned: 8 records** (TRM158, 199, 234, 235, 243, 267, 276, 279). ECG alignment |r| ≤ 0.37. A second attempt on the barometer channel also failed (peak cross-correlation 0.08–0.37). I cannot trace the processed patch ECG of these records to the raw file. This is an **unresolved method or provenance problem, not a finding about the data**. It affects 6 of the 24 H2 patch pairs (TRM158, 234, 243, 267, 276, 279); TRM199 is excluded and TRM235 has no on-drug PCWP. Their processed patch ECG is not flat (SD 0.8–20).

## 4. 6b: model-agnostic arm

### 4.1 ECGFounder (1-lead) [phase0b_6b.txt]

- **Licence and weights:** MIT licence. The Hugging Face sha256 `f863a388…37603` matches the file. The pickle loads with `weights_only`; its globals are only torch storage/rebuild, OrderedDict, numpy scalar/dtype and `_codecs.encode`. Loading was reimplemented in `src/encoder.py` with strict key matching.
- **Functional check only.** It was not compared numerically with the authors' code.
- **PTB-XL lead I, folds 9–10 (n = 2,000):** AUROC AF 0.993, LBBB 0.991, RBBB 0.976, SBRAD 0.952, STACH 0.987, LVH 0.802. Speed 0.034 s per ECG on CPU, including preparation.
- **Embedding:** heart rate from the embedding, held out by patient, R² 0.76. PCA cumulative variance at k = 4, 8, 16, 32: 0.17, 0.25, 0.35, 0.46.
- **Alternatives considered:**
  - ECG-FM: MIT, 12-lead, 1.09 GB; its pretraining includes PhysioNet data, so PTB-XL overlap is possible (unverified).
  - HuBERT-ECG: licence NOASSERTION; the weights listing errored and was not inspected.
  - ECG-JEPA: MIT, multi-lead.
  - No published single-lead benchmark was found.

### 4.2 Handcrafted lead-I features, before and after the fix (step 2) [phase0b_features_dev.csv, phase0b_features_dev_choice.json, phase0b_features_eval.txt]

**Reference.** PTB-XL+ gives three algorithms:

| Algorithm | Lead-I values? | Note |
|---|---|---|
| Glasgow (Uni-G) | Yes: QRS, QT, P duration, P amplitude | Used as the reference. It is an algorithm, not a human over-read. |
| GE 12SL | No lead-specific QRS | Its lead-I Q+R+S+R′+S′ durations equal the 12-lead QRS (median difference 0, IQR 0 to 0), so they are measured between the 12-lead onset and offset. |
| ECGDeli | Yes | Its "global" values are the maximum over leads (`QRSd_max`), e.g. median global QRS 161 ms vs 94 ms for 12SL, so it was not used. |

**Why lead I is shorter.** A 12-lead QRS runs from the earliest onset in any lead to the latest offset in any lead; lead I misses parts of the QRS that are isoelectric in that lead. On folds 9–10 (n = 4,381):
- Glasgow lead I minus Glasgow 12-lead: median **−16 ms** (IQR −24 to −10).
- Glasgow lead I minus 12SL 12-lead: −14 ms (IQR −22 to −8).
- Expected lead-I QRS in normal ECGs: Glasgow **74 ms**, vs 92 ms (Glasgow) and 90 ms (12SL) for 12-lead.
- **My earlier expectation of about 90 ms was the wrong yardstick.**

**Method.**
- Fixed grid, chosen before running: QRS threshold referenced to the isoelectric slope (floor) instead of the peak alone, threshold fraction {0.03 … 0.16}, sustained {10, 18, 26 ms}; T end by tangent or by a slope threshold {0.1, 0.2, 0.3}.
- Selection on folds 1–8 only (n = 2,000) by median absolute error against Glasgow lead I.
- Chosen: QRS fraction 0.08, sustained 26 ms (**edge of the grid**); T end by slope threshold 0.2.
- `v0` (the original) is kept in `src/features.py` and reproduces the original outputs exactly (300 of 300 records).
- Folds 9–10 were evaluated once.

**Held-out results, folds 9–10** (v0 → v1):

| Feature | Normal-ECG median | r vs Glasgow lead I | Bias / median abs error (ms) | Split-half ICC | Separation (AUROC vs NORM) |
|---|---|---|---|---|---|
| QRS duration | 68 → **74** (Glasgow 74) | 0.59 → 0.66 | −6 / 10 → +2 / 8 | 0.85 → 0.83 | CRBBB 0.74 → **0.86**; CLBBB 0.88 → **0.96** (Glasgow lead I: 0.99 and 0.99) |
| QT | - | 0.60 → 0.74 | −22 / 25 → −8 / 14 | 0.67 → 0.70 | - |
| QTc (Fridericia) | 378 → 393 (Glasgow 404) | 0.35 → 0.51 | −23 / 26 → −9 / 15 | 0.59 → 0.57 | LNGQT 0.81 → 0.78 (n = 20; Glasgow 0.65) |
| PR | 158 → 154 | 0.58 → 0.56 vs 12-lead PR | - | 0.68 → 0.66 | 1AVB 0.90 → 0.90 |
| P duration | - | 0.07 → 0.07 | −20 / 22 | 0.44 → 0.43 | - |
| P amplitude | - | 0.55 → 0.62 | - | 0.61 → 0.66 | - |
| HR | - | 0.83 vs 12SL RR | 0 / 0.3 bpm | 0.88 | - |
| QRS amplitude (peak to peak) | - | no reference | - | 0.99 | - |

Split-half = two 5-s halves of the same recording, ICC(3,1); n = 2,785 to 3,836. HR's split-half SD of differences is 10 bpm against a median |diff| of 1.5 bpm, so a minority of records have large rate errors. Missing: PR and P 11.9%, QRS 3.4%, QT 5.7%.

**QTc on every PTB-XL ECG with NORM or LNGQT** (v1; all folds; NORM n = 9,184, LNGQT n = 105):
- LNGQT AUROC 0.84. v0 had 0.86 and Glasgow lead-I QTc 0.72.
- Agreement with Glasgow lead-I QTc: r 0.71, bias −11 ms. On folds 9–10 alone: r 0.66.
- Folds 1–8 were used to choose the T-end method, so the all-folds numbers are partly in-sample.

**Usability.** Rule fixed before the held-out run: r ≥ 0.70 against Glasgow lead I, where one exists, **and** split-half ICC ≥ 0.70.

| Verdict | Features |
|---|---|
| **Usable** | HR, QT (r 0.74, ICC 0.70: borderline), QRS amplitude |
| **Not usable** | QRS duration (r 0.66), QTc, PR, P duration, P amplitude |

The QRS fix made its median and its bundle-branch separation plausible, but agreement with Glasgow is below the rule, so it stays not usable. Not tuned further, as instructed.

### 4.3 Overlap with ecg-cpo-papi (Paper A) (step 3)

`src/features.py` shares no code with Paper A: nothing is imported, and no function is copied.
- **Shared design:** R-peak detection on a 5–25 Hz band with a 0.35 × 98th-percentile threshold, median-beat templates screened by correlation, slope-threshold QRS boundaries, and tangent T end.
- **Different implementation:** Paper A (`scripts/s03_ecg.py`, `scripts/mimic_ecg.py`) delineates QRS on the multi-lead spatial velocity with a floor-referenced 15% threshold. My v0 used a single lead and 12% of peak.
- **Paper A's QRS values do not show the short-QRS bias:** median 116 ms over its SCG-RHC cohort, 100 ms in records without bundle-branch block (`ecg_features.csv`).
- **No Paper A feature is known to be affected by the v0 problem.** Paper A's own delineation was not validated here, and nothing in Paper A was rerun.

### 4.4 Paper A's ECGFounder results on SCG-RHC (step 4) [phase0b_paperA_windows.csv]

- **Where they are:** `outputs/fm/` (A4: `fm_results.md`, `scg_results.csv`, `scg_contrasts.csv`, `scg_primary.json`) and `outputs/fm_lab/` (A5, the same files plus `label_sets.json`).
- **Commit status:** committed on local `master`, which is 11 commits ahead of the pushed public branch (`3cda10a`). **Not pushed.** The embeddings (`scg_fm32.csv`) are untracked.
- **Online Resource 1** (`paper/crc/ESM_1.pdf`, built 2026-11-26 from `ce5d547`) contains no ECGFounder result (text search: 0 hits). It predates the A4 results.
- **What was tested:** CPO < 0.8, CI < 2.2, CI < 1.8 and log(PAPi), with ECGFounder adding 8 principal components to the baseline features.
  - A4 primaries are not positive.
  - Secondary CI < 1.8: ΔAUROC +0.32 (95% CI 0.07 to 0.56; lead-II cohort +0.43). It is labelled exploratory in that repo.
- **Exposure of vasodilator records:** Paper A embedded 3 stored 10-s lead-II windows per patient from the **first 300 s** of each record. 22 of the 26 vasodilator records have such windows.
  - All end before the on-drug wedge (21 of 21 with an on-drug wedge).
  - 18 of 22 end before the baseline wedge.
  - In TRM152, 181, 198 and 255 some windows run past the baseline wedge (up to 290 s; baseline wedge at 168, 242, 202 and 32 s).
  - Drug start is undocumented, so pre-drug exposure is likely but not provable for those 4.
  - **ECGFounder has been run on SCG-RHC baseline lead II, so the encoder arm is not model-blind on that dataset.** The preregistration must say so.

## 5. Power

### 5.1 Two-state H2 (ΔPCWP, one change per patient) [phase0b_twostate_mde.txt, phase0b_power.txt]

Pairs with ECG usable at both states, TRM199 excluded:

| Input | All | Systemic only | Nitroprusside only |
|---|---|---|---|
| Patch (primary) | 24 | 22 | 10 |
| Lead I (sensitivity) | 18 | 16 | 9 |

After baseline PCWP, elapsed time and Mac-Lab ΔHR, 60% of ΔPCWP variance remains (n = 24).

Minimum detectable partial correlation, 80% power, 3 covariates:

| n | Two-sided α = 0.05 | α = 0.025 |
|---|---|---|
| 24 | 0.58 | 0.62 |
| 22 | 0.60 | 0.65 |
| 18 | 0.67 | 0.71 |
| 16 | 0.71 | 0.75 |
| 10 | 0.89 | 0.91 |

- Only a large effect can be detected; a moderate one will probably look null.
- 6 of the 24 patch pairs (systemic: 6 of 22) are among the records whose processed patch ECG could not be traced to raw (§3.4); without them n = 18 (systemic 16).

### 5.2 Dense within-subject design (simulation) [phase0b_power2.txt, phase0b_power2.csv]

**What is real and what is simulated.**
- Real: the PA-like window times and PA pressures of the 20 dense patients (§3.3).
- Simulated: the model output, o = β·z(pressure) + drift(time) + AR(1) noise.
- **Every other parameter is assumed, because none can be estimated before a model is run:**
  - Output noise: unit SD.
  - AR(1) ρ = 0.55, a placeholder taken from detrended PAD.
  - Patient-to-patient SD of the pressure effect: 0.3.
  - Drift amplitude: 1.5 noise SD, varying ±50% between patients.
  - β is in output noise SD per within-patient SD of pressure.
- Test: per-patient OLS slope, then a one-sample t-test across patients, two-sided 0.05.
- 2,000 simulations per cell, seed 20261204. Monte Carlo 95% half-width ±0.010 at a rate of 0.05.

**False-positive rate when β = 0 (output follows time or drug only):**

| Drift shape | No time term | Linear | Quadratic | Cubic | Spline (4 df) |
|---|---|---|---|---|---|
| none | 0.050 | 0.049 | 0.050 | 0.051 | 0.050 |
| linear | 0.543 | 0.046 | 0.052 | 0.048 | 0.052 |
| saturating | 0.156 | 0.140 | 0.046 | 0.046 | 0.048 |
| step at 30% | 0.280 | 0.234 | 0.060 | 0.053 | 0.057 |
| step at 70% | 0.873 | 0.222 | 0.074 | 0.075 | 0.052 |
| ramp 30–70% | 0.660 | 0.044 | 0.044 | 0.054 | 0.050 |
| rise and return | 0.561 | 0.635 | 0.062 | 0.050 | 0.039 |
| sigmoid at 50% | 0.646 | 0.044 | 0.040 | 0.048 | 0.044 |
| random per patient | 0.054 | 0.052 | 0.048 | 0.049 | 0.050 |

With drift amplitude doubled (3 SD): step at 30% gives quadratic 0.053 and spline 0.070; saturating gives quadratic 0.042 and spline 0.046.

**Power, saturating drift:**

| β | Quadratic | Spline |
|---|---|---|
| 0.2 | 0.66 | 0.65 |
| 0.3 | 0.96 | 0.95 |
| 0.4 | ≥ 0.99 | ≥ 0.99 |

- Similar for linear and random drift and for higher noise autocorrelation (ρ 0.8 and 0.9). With step-shaped drift the spline loses power (step at 30%, β 0.2: quadratic 0.73, spline 0.55).
- **More patient-to-patient variation in the effect (SD 0.5): 0.36, 0.66 and 0.90 at β 0.2, 0.3 and 0.4.**
- With PAM as the exposure instead of PAD, power is similar.

**Interpretation.**
- A linear time term is not enough.
- A quadratic term or a spline keeps false positives near 0.05 for the shapes tested. The largest exceptions: 0.074–0.075 (quadratic and cubic, step at 70%) and 0.070 (spline, a doubled step at 30%).
- Power is high only if the output's noise and slope variation are as assumed, which cannot be checked yet.
- **No time adjustment can separate a direct drug effect on the ECG that follows the same time course as the pressure.**
- The exposure is PA pressure, not PCWP (§3.2).

## 6. Corrections to earlier statements in this conversation

1. **"Raw adds no extra pressure coverage"** first rested on 7 records. It is now checked on all 26 (§3.4): true for pressure, with TRM215 raw shorter than processed. For the patch it holds for 18 records; the other 8 could not be aligned.
2. **"QRS, HR and PR behave sensibly"** was wrong. QRS: see §4.2. The "about 90 ms" expectation was the wrong yardstick; the lead-I value is about 16 ms shorter than 12-lead. PR is not usable. The earlier 5-s split-half r values were inflated by between-person spread; ICC is now reported.
3. **"About 90% dense power"** used a linear time term only and assumed parameters. Replaced by §5.2: false positives up to 0.64 with a linear term; quadratic or spline needed. Power is conditional on assumed noise and slope variation.
4. **"ECGFounder was not run on any vasodilator-state window"** was inferred. It is now checked from Paper A's stored window times (§4.4). It holds up to the undocumented drug start, with 4 records not fully clearable.
5. **PAD agreement:** the trace-based numbers include a window-timing effect (60–81 s from the wedge), and the tabulated ΔPAD CI is wide (0.05 to 0.74). "PAM better than PAD" is suggestive only.
6. **"20 dense patients usable"** means ≥ 12 PA-like windows, including some with long gaps (TRM198, 273, 274) and only 25–26 windows (TRM172, 268).
7. **Paper A ECGFounder results "in the paper"**: they are in the repo, local and unpushed, not in Online Resource 1 (§4.4).

## 7. Open issues for GATE 0b

1. **Dense H2:** run it as a secondary "PA-pressure tracking" analysis with a spline time term, or drop it? The surrogate for PCWP is not justified (§3.2). With drug start undocumented, drift and drug effects cannot be separated.
2. **Patch provenance:** 8 records' processed patch ECG could not be aligned to raw (§3.4). Options:
   - keep processed as the input and state this;
   - investigate further (e.g. the time-vector irregularity);
   - run a sensitivity analysis excluding them (patch n would fall from 24 to 18).
3. **Handcrafted lead-I set:** only HR, QT (borderline) and QRS amplitude pass. Proceed with these three plus ECGFounder, or revisit the feature definitions?
4. **Prior ECGFounder exposure on SCG-RHC** (§4.4) must be declared in the preregistration.
5. **Remaining raw checksums** (63 files) are still downloading; re-verify with `src/phase0b_checksums.sh`.

## 8. Reproduction

Environment `.venv` (Python 3.12.10; `requirements.txt` re-frozen with torch 2.7.1+cpu). Run each with `.venv/Scripts/python -I src/<script> .` from the project root, in this order:

1. `phase0b_teacher_compare.py`
2. `phase0b_pa.py`
3. `phase0b_nitroprusside.py`
4. `phase0b_power.py`
5. `phase0b_fp.py` (earlier version, superseded by `phase0b_power2.py`)
6. `phase0b_power2.py`
7. `phase0b_twostate_mde.py`
8. `phase0b_6b.py`
9. `phase0b_features_dev.py`
10. `phase0b_features_eval.py`
11. `phase0b_raw.py`
12. `phase0b_raw_patch2.py`
13. `phase0b_paperA_windows.py`, which also takes the path to Paper A's `ecg_features.csv`

Downloads and checks: `src/download_0b.sh` and `src/phase0b_checksums.sh`. Long jobs: `src/run_0b_eval.sh` and `src/run_0b_raw.sh`, run in their own terminal window.
