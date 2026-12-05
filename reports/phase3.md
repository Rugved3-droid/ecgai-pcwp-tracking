# Phase 3 report: SCG-RHC (H2, H2-arm, dense, H1) — GATE 3 (2026-12-05)

- **Preregistration:** frozen `bb2510a`. Amendments 1–2 are in the plan; deviations 1–10 are in `prereg/deviations.md`.
- **Order of commits:**
  - reader-1 labels committed before the key was opened: `a5bf4d9`;
  - set n with deviation 10: `99e6bd7`;
  - polarity, PCA and all Phase 3 scripts committed before any model was run on SCG-RHC: `381c09b`;
  - results: the commit that contains this file.
- **Runs:** one scripted run per family, `src/phase3_extract.py` then `src/phase3_analysis.py`. Each was run once; no analysis was changed after its output was seen.
- **SJLIFE was not touched.**
- **Frozen student:** `models/student_base.pt` (sha256 `ca0e6d89…`). Every agreement in Phase 2 was with the teacher; **nothing here measures PCWP with the patch**.

Each number below comes from `results/phase3_results.txt` and the CSV named in brackets.

---

## 1. Before the models: final n, polarity, PCA

- **Set n** (`results/step7_final_n.txt`):

  | Set | n | Set | n |
  |---|---|---|---|
  | **Primary** | **22** | S7 no AF or V-paced | 12 |
  | S1 traceable patch | 17 | S8 c = 0.82 | 20 |
  | S2 systemic only | 20 | S9 rhythm stability | 20 |
  | S3 Mac-Lab lead I | 16 | S10 no low-confidence strip | 10 |
  | S4 ±120 s | 23 | S11 literal wrap rule | 21 |
  | S5 no co-treatment | 19 | S12 primary + TRM166 | 23 |
  | S6 TRM203 dropped | 21 | Dense / D1 / D2 | 19 / 9 / 14 |

  - Primary exclusions: TRM166 (rhythm change), TRM243 (2 clean baseline windows).
  - Clean-window pass rates (primary, patch, c 0.54): baseline 87.9%, on-drug 94.2%, a difference of +6.3 percentage points. No set exceeds the 10-point flag.
- **Patch polarity** (plan §2.3; `results/phase3_polarity.txt`):
  - **Flipped:** 11 of the 24 pair recordings and 32 of the 72 H1 recordings (33 of 73 distinct recordings).
  - **No median beat:** 3 recordings (not flipped).
  - **Thin median beats in two pair recordings:** TRM158-RHC2 rests on 21 beats and TRM243 on 89, because few beats passed the median-beat routine's r ≥ 0.85 filter.
- **ECGFounder PCA** (PTB-XL folds 1–8, n 17,418; `results/phase3_pca.txt`): PC1–4 explain 4.97%, 4.43%, 3.55% and 3.08% of the variance (16.0% cumulative; Phase 0b estimate 0.17).

## 2. H2 primary: within-patient tracking [results/phase3_h2_sets.csv, phase3_h2_primary_rows.csv]

Model: Δlogit = a + b·ΔPCWP + c₁·ΔHR + c₂·PCWP_baseline + c₃·elapsed. Primary set, patch, ±60 s, c = 0.54.

| | Value |
|---|---|
| n | 22 |
| **b** (logit per mmHg) | **−0.0096**, 95% CI **−0.0305 to 0.0114** (t, df 17); p 0.35 |
| HC3 | SE 0.0110, p 0.40 |
| Partial r | −0.23 (bootstrap 95% CI −0.63 to 0.21) |
| Covariates | ΔHR 0.011 (p 0.30); baseline PCWP −0.011 (p 0.28); elapsed −0.002 per min (p 0.46) |

- **Prespecified criterion (R-B): b > 0 with a 95% CI excluding 0. Not met.**
  - b is negative, but its CI includes 0, so the plan's wording applies: **tracking "not detected at this n"**.
  - **Minimum detectable effect:** at n 22 the minimum detectable partial r is 0.60 at α 0.05 (plan §5).
  - The plan does not allow this to be called evidence of no tracking.
- **HR-only comparison (supporting evidence):**
  - ρ(Δlogit, ΔPCWP) = −0.12;
  - ρ(Δ HR-only model, ΔPCWP) = ρ(ΔHR, ΔPCWP) = −0.12;
  - difference −0.003 (paired bootstrap 95% CI −0.66 to 0.67).
  - **Superiority over HR is not shown.**
- **Mixed model** (REML, 44 rows): PCWP coefficient −0.0055 (95% CI −0.0175 to 0.0065).
- **Descriptive:**

  | Quantity | Mean | SD |
  |---|---|---|
  | ΔPCWP (mmHg) | −7.6 | 6.2 |
  | Δlogit | +0.06 | 0.21 |
  | ΔHR (bpm) | −0.5 | 4.8 |

### Sensitivity sets (primary model)

| Set | n | b | 95% CI | p | Partial r |
|---|---|---|---|---|---|
| primary | 22 | −0.0096 | −0.0305 to 0.0114 | 0.35 | −0.23 |
| S1 traceable patch | 17 | −0.0019 | −0.0203 to 0.0166 | 0.83 | −0.06 |
| S2 systemic only | 20 | −0.0103 | −0.0315 to 0.0109 | 0.32 | −0.26 |
| **S3 Mac-Lab lead I (cross-check; Amendment 2)** | 16 | −0.0158 | −0.0611 to 0.0296 | 0.46 | −0.22 |
| S4 ±120 s | 23 | −0.0075 | −0.0263 to 0.0114 | 0.42 | −0.19 |
| S5 no co-treatment | 19 | −0.0018 | −0.0295 to 0.0258 | 0.89 | −0.04 |
| S6 TRM203 dropped | 21 | −0.0113 | −0.0328 to 0.0102 | 0.28 | −0.27 |
| S7 no AF or V-paced | 12 | −0.0009 | −0.0251 to 0.0233 | 0.93 | −0.03 |
| S8 c = 0.82 | 20 | +0.0035 | −0.0134 to 0.0204 | 0.66 | +0.11 |
| S9 rhythm stability | 20 | −0.0133 | −0.0363 to 0.0096 | 0.23 | −0.30 |
| S10 no low-confidence strip | 10 | −0.0309 | −0.0713 to 0.0095 | 0.11 | −0.66 |
| S11 literal wrap rule | 21 | −0.0056 | −0.0276 to 0.0164 | 0.60 | −0.13 |
| S12 primary + TRM166 | 23 | −0.0088 | −0.0295 to 0.0119 | 0.38 | −0.21 |

- **Robustness rule** (b keeps its sign in S1, S2, S3 and S4): b is negative in all four, as in the primary. The non-detection is therefore consistent across those sets.
- **No set has a CI that excludes 0.** S8 is the only set with a positive point estimate.
- **The patch cross-check agrees with the patch:** S3 (Mac-Lab lead I, n 16) has the same sign and also includes 0.

## 3. H2-arm: model-agnostic representations [results/phase3_arm_primary.csv, phase3_arm_S1.csv]

Same covariates as H2; patch; primary set. Holm across 3 tests, family-wise α 0.05.

| Test | n | Estimate | p | Holm p |
|---|---|---|---|---|
| ΔQT on ΔPCWP | 20 | b +2.96 ms/mmHg (95% CI −4.62 to 10.54) | 0.42 | 0.88 |
| ΔQRS amplitude on ΔPCWP | 21 | b −0.015 mV/mmHg (95% CI −0.045 to 0.015) | 0.29 | 0.88 |
| ECGFounder 4-PC block (Freedman–Lane, 10,000 permutations) | 22 | partial F 0.45 (4, 14 df) | 0.76 | 0.88 |

- **Missing values:**
  - QT: TRM276 and TRM253 (not measurable at one state);
  - QRS amplitude: TRM276.
- **Result: no test is significant before or after Holm.**
- **S1 sensitivity** (n 16–17): QT p 0.33, QRS amplitude p 0.52, ECGFounder p 0.999. None significant.

## 4. Dense PA-pressure tracking (secondary) [results/phase3_dense.csv, phase3_dense_betas.csv]

This is labelled PA-pressure tracking, not PCWP tracking. Per-patient OLS: logit_w = a + β·z(PAM_w) + γ·HR_w + natural spline(t, 4 df); then a one-sample t-test of β across patients.

| Analysis | Patients | Windows | Mean β (95% CI) | p |
|---|---|---|---|---|
| **Primary** (PAM, spline) | 19 | 1,874 | **−0.024 (−0.062 to 0.015)** | 0.21 |
| Quadratic time | 19 | 1,874 | −0.014 (−0.049 to 0.021) | 0.42 |
| PAD instead of PAM | 19 | 1,874 | −0.014 (−0.043 to 0.015) | 0.31 |
| D1 nitroprusside | 9 | 1,243 | −0.018 (−0.080 to 0.044) | 0.52 |
| D2 traceable patch | 14 | 1,541 | −0.015 (−0.049 to 0.019) | 0.37 |

- **Result: not significant.** No co-variation of the student logit with PA pressure was detected beyond HR and a smooth time trend.
- **Units:** β is logit per within-patient SD of PAM. The plan's power simulation was in units of output-noise SD, which were not estimated here, so the power figures cannot be applied directly.

## 5. H1: baseline discrimination (secondary) [results/phase3_h1.csv]

- **n:** 62 of the planned 72.
- **Missing (listed):**
  - no baseline wedge timestamp: TRM148, TRM158-RHC1, TRM159;
  - fewer than 3 clean patch windows: TRM137, TRM145, TRM235, TRM243, TRM246, TRM260, TRM267.
  - TRM137, TRM260 and TRM267 fail only the wrap rule. With W not applied, n is 65; that is reported as a check, not a set.

| Input | Threshold | n (positive) | AUROC (95% CI) | p (Mann–Whitney) | Holm p | AUROC HR | AUROC HR + age + sex | ΔAUROC student − (HR + age + sex) |
|---|---|---|---|---|---|---|---|---|
| **Patch (primary)** | > 15 | 62 (33) | **0.57 (0.41–0.71)** | 0.37 | 0.72 | 0.59 | 0.72 | −0.15 (−0.33 to 0.03) |
| **Patch (primary)** | > 18 | 62 (26) | **0.57 (0.42–0.71)** | 0.36 | 0.72 | 0.62 | 0.78 | −0.21 (−0.39 to −0.02) |
| Mac-Lab lead I | > 15 | 49 (26) | 0.61 (0.44–0.76) | 0.21 | 0.21 | 0.48 | 0.60 | 0.00 (−0.21 to 0.21) |
| Mac-Lab lead I | > 18 | 49 (23) | 0.64 (0.47–0.79) | 0.10 | 0.21 | 0.49 | 0.70 | −0.07 (−0.28 to 0.14) |

- **Spearman** ρ(logit, PCWP): patch 0.09; lead I 0.15.
- **Result: neither AUROC differs from 0.5 after Holm (or before).** The minimum detectable AUROC was 0.68 at n 72, and n here is 62.
- **ΔAUROC against HR + age + sex is estimation only.** At > 18 its CI lies below 0: the student discriminates worse than HR + age + sex.

## 6. Descriptive observation (not a test)

- **Patch logits sit far above PTB-XL.** On the patch, the student's baseline logit in the primary set has median 0.64 (IQR 0.35–0.93). Every one of the 22 baseline states is above the teacher threshold (P > 0.46).
- On PTB-XL, the teacher's PCWP logit has median −0.75 (IQR −1.53 to 0.06).
- This is consistent with the domain shift flagged at GATE 2 (student unvalidated on the patch, Amendment 2). It is reported as an observation only. Section 2 shows the Mac-Lab lead-I cross-check has the same sign.

## 7. Summary against the prespecified criteria

| Family | Prespecified criterion | Result |
|---|---|---|
| H2 primary | b > 0 with 95% CI excluding 0 | **Not met.** b −0.0096 (−0.0305 to 0.0114), n 22: not detected at this n. Minimum detectable partial r 0.60. |
| H2 HR comparison | Difference CI excludes 0 | Not shown (−0.003; −0.66 to 0.67). |
| H2 robustness | Sign kept in S1–S4 | Sign kept, negative in all four. |
| H2-arm | Holm FWER 0.05 across 3 tests | None significant (Holm p 0.88 for all). |
| Dense | β ≠ 0, α 0.05 | Not significant (β −0.024, p 0.21, 19 patients). |
| H1 | Holm across 2 AUROC tests | Neither significant (AUROC 0.57 and 0.57, n 62). |

**Status:** GATE 3. H3 (SJLIFE) has not been started. Reader 2's labels (AI–human agreement) have not been received.
