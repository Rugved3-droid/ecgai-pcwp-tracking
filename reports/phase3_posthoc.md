# Phase 3 post hoc analyses (after GATE 3; NOT prespecified) — 2026-12-05

These analyses were requested after all Phase 3 results were seen (`prereg/deviations.md` item 11). They are descriptive and change no prespecified conclusion in `reports/phase3.md`.

Script: `src/posthoc_gate3.py`. Output: `results/posthoc_gate3.txt`, `results/posthoc_ph2_rhythm.csv`.

## PH1. H1 with Mac-Lab lead I at baseline

These are the prespecified lead-I sensitivity rows, run with the same methods and not re-run.

| Threshold | n (positive) | AUROC student (95% CI) | AUROC HR | AUROC HR + age + sex | Δ student − (HR + age + sex) (95% CI) |
|---|---|---|---|---|---|
| > 15 | 49 (26) | 0.61 (0.44–0.76) | 0.48 | 0.60 | +0.00 (−0.21 to 0.21) |
| > 18 | 49 (23) | 0.64 (0.47–0.79) | 0.49 | 0.70 | −0.07 (−0.28 to 0.14) |

On lead I the student is no different from HR + age + sex. On the patch (n 62) it was 0.15 and 0.21 lower.

## PH2. Baseline student logits by rhythm class

Logit for PCWP > 15. The threshold P > 0.46 corresponds to a logit of −0.16.

| Rhythm | Source | n | Median (IQR) | Share above threshold |
|---|---|---|---|---|
| Sinus | SCG-RHC patch | 11 | 0.62 (0.07 to 0.88) | 100% |
| Sinus | SCG-RHC Mac-Lab lead I | 9 | 0.59 (0.11 to 0.69) | 89% |
| Sinus | PTB-XL folds 9–10, student | 3,342 | −1.03 (−1.58 to −0.34) | 20% |
| Ventricular-paced | SCG-RHC patch | 7 | 0.92 (0.68 to 1.04) | 100% |
| Ventricular-paced | SCG-RHC Mac-Lab lead I | 4 | 0.65 (0.48 to 0.91) | 100% |
| Ventricular-paced | PTB-XL folds 9–10, student | 57 | 0.74 (0.53 to 0.96) | 100% |
| AF/flutter | SCG-RHC patch | 3 | 0.36 (0.35 to 0.47) | 100% |
| AF/flutter | SCG-RHC Mac-Lab lead I | 3 | 1.55 (1.17 to 1.55) | 100% |
| AF/flutter | PTB-XL folds 9–10, student | 312 | 1.10 (0.74 to 1.44) | 95% |
| Other | SCG-RHC patch | 2 | 0.84 | 100% |
| Other | PTB-XL folds 9–10, student | 670 | −0.64 (−1.38 to 0.25) | 37% |

- The SCG-RHC "other" class is TRM166 (complete heart block) and TRM267 (junctional).
- PTB-XL teacher values are in the CSV.

**Reading, descriptive only:**
- **Sinus rhythm is shifted.** In sinus rhythm, SCG-RHC logits sit about 1.6 logits above PTB-XL sinus.
  - The shift is the same on the patch (0.62) and on the standard Mac-Lab lead I (0.59). So it is **not specific to the patch device**.
  - **Two explanations remain** that this comparison cannot separate:
    - case mix beyond rhythm: SCG-RHC is a heart-failure cohort, while PTB-XL sinus includes healthy people;
    - an acquisition shift common to both SCG-RHC signals.
- **Paced rhythm is not shifted:** SCG-RHC paced ECGs (0.92 patch, 0.65 lead I) sit where PTB-XL paced ECGs do (0.74).
- **AF/flutter is inconsistent:** patch 0.36 vs lead I 1.55, both with n = 3.
- **Overall:** part of the "all above threshold" observation is case mix (paced and AF ECGs are high in PTB-XL too). The rest, in sinus rhythm, is a shift that appears on both patch and lead I.
- **Correction (deviation 14):** the 1.6-logit sinus shift is **not explained by rhythm** and is **not patch-related**; its cause is unresolved.
  - PTB-XL sinus ECGs with structural labels fall in the same range (CLBBB median 0.64; any H4 structural label −0.05; `results/posthoc2.txt` P1).
  - So structural case mix remains possible but is not shown.

## PH3. The H2 primary CI in interpretable units

- **Estimate:** b = −0.0096 logit/mmHg (95% CI −0.0305 to 0.0114).
- **For a 10 mmHg PCWP fall**, Δlogit = −10b:

  | | Δlogit |
  |---|---|
  | Point estimate | +0.10 (a rise) |
  | Upper bound of b | **−0.11** (the largest fall compatible with the CI) |
  | Lower bound of b | +0.31 (a rise) |

| Reference SD | SD (logit) | Largest compatible fall | Point estimate | Largest compatible rise |
|---|---|---|---|---|
| SCG-RHC baseline, between patients (patch, n 22) | 0.39 | **0.29 SD** | +0.25 SD | +0.78 SD |
| PTB-XL folds 9–10 NORM reference, student (n 1,891) | 0.55 | **0.21 SD** | +0.17 SD | +0.55 SD |
| PTB-XL NORM reference, teacher (n 1,891) | 0.66 | 0.17 SD | +0.14 SD | +0.46 SD |

**Reading** (wording corrected 2026-12-05, deviation 14):
- **Direction:** post minus pre. For a 10 mmHg PCWP fall, the 95% CI limits a **concordant** score decrease to about **0.11 logit** (0.29 SD between patients; 0.21 SD of the PTB-XL normal reference).
- **What it does not exclude:** a **discordant** rise of up to about **0.31 logit** (0.78 SD; 0.55 SD).
- **Scope:** this holds under the primary model at n 22. It is not a pressure-error estimate.

## PH4. H1 wrap-rule sensitivity

- TRM137 and TRM260 fail only W, through a steady DC offset under an intact ECG, as TRM267 does (details in deviation 11).
- **n = 65 (post hoc sensitivity):**

  | Threshold | AUROC (95% CI) | p |
  |---|---|---|
  | > 15 | 0.55 (0.41–0.68) | 0.51 |
  | > 18 | 0.55 (0.41–0.70) | 0.46 |

- **Primary, n = 62:** 0.57 and 0.57. The conclusion is unchanged.
