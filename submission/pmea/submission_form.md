# ScholarOne submission fields: Physiological Measurement

Submission site: https://mc04.manuscriptcentral.com/pmea-ipem

| Field | Entry |
|---|---|
| Article type | Paper |
| Peer review model | Single-anonymous (author names and affiliations are on the manuscript) |
| Title | Does ECG-based hemodynamic estimation track acute changes? A paired filling-pressure study with supporting flow analyses |
| Running title (if asked) | ECG filling-pressure score and acute PCWP change |
| Keywords | electrocardiography; pulmonary capillary wedge pressure; wearable sensors; deep learning; measurement validation; hemodynamic monitoring |
| Files to upload | manuscript.pdf (single PDF with embedded figures and tables, as required for a new submission); supplementary.pdf; cover_letter.docx. Keep figure1–4.pdf and manuscript.docx for the source-file stage |
| Word counts | Abstract 248 (limit 250). Main text 4,293 (Introduction to Conclusions; limit about 8,000) |
| Figures / tables | 4 figures, 2 tables in the main text; supplement 11 pages |
| References | 33 (Harvard, alphabetical, with titles and DOIs or URLs) |

## Abstract (paste as plain text)

Objective. Electrocardiogram (ECG)-based models are being developed to estimate filling pressure, and wearable versions are intended for repeated use. We asked whether one such score follows acute within-patient changes in pulmonary capillary wedge pressure (PCWP), not only between-patient differences in its level.

Approach. A published 12-lead model for elevated PCWP was reconstructed and distilled into a single-lead model. In an open dataset of right-heart catheterization with a wearable chest patch, the change in score between a baseline and an on-vasodilator wedge measurement was regressed on the change in PCWP, adjusted for heart rate change, baseline PCWP and elapsed time. The analysis plan was frozen before any model was run on these data. Supporting analyses tested between-patient discrimination, continuous pulmonary artery pressure, model-agnostic ECG features, and, in a second study, cardiac output and pulsatility in three cohorts.

Main results. The score varied strongly with rhythm and structural diagnoses (up to 3.7 reference standard deviations). In 22 paired observations, PCWP fell by a mean of 7.6 mmHg, but the score did not show the expected response: slope −0.0096 logit/mmHg (95% confidence interval −0.0305 to 0.0114). The interval limits a concordant score decrease to about 0.11 logit per 10 mmHg fall. Supporting analyses were null. The flow study found no consistent incremental value over heart rate or elapsed time.

Significance. Estimating a filling-pressure level and tracking its change are separate measurement claims. This score did not show the expected response to acute falls in PCWP, so serial use needs its own validation.

## Authors

| Order | Name | Affiliation | Email | ORCID | Role |
|---|---|---|---|---|---|
| 1 | Rugved Parmar, MBBS | Department of Internal Medicine, SUNY Downstate Health Sciences University, Brooklyn, NY, USA | parmarrugved@gmail.com | 0009-0005-8941-3745 | Corresponding and submitting author |
| 2 | Md Fahim | Department of Internal Medicine, SUNY Downstate Health Sciences University, Brooklyn, NY, USA | (enter at submission) | (if available) | Co-author |
| 3 | Adam Budzikowski | Department of Cardiology, SUNY Downstate Health Sciences University, Brooklyn, NY, USA | (enter at submission) | (if available) | Co-author |

ScholarOne asks the submitting author for co-author emails; they were not provided in the instructions, so enter them at submission.

## Declarations (as in the manuscript)

- **Funding:** This research received no external funding.
- **Conflicts of interest:** The authors declare no conflicts of interest. The authors have no relationship with Cardiosense, Inc. or with the authors of RHCNet or CHAIS.
- **Ethics:** This study used only publicly available, de-identified datasets; there was no contact with patients. Each dataset was collected under the approvals and consent procedures described in its source publication. No additional ethical approval was required for this secondary analysis.
- **Data availability:** The data that support the findings of this study are openly available at the following DOIs/URLs: SCG-RHC https://doi.org/10.13026/133d-pk11; PTB-XL 1.0.3 https://doi.org/10.13026/kfzx-aw45; CODE-15% https://doi.org/10.5281/zenodo.4916206; SJLIFE paired ECG repository https://github.com/akbilgic/SJLIFE-Paired-Clinical-and-Apple-Watch-ECG-Repository (data paper https://doi.org/10.1016/j.dib.2026.112452); MIMIC-III Waveform Database Matched Subset https://doi.org/10.13026/c2294b; VitalDB https://vitaldb.net. Models: RHCNet https://github.com/daphneschles/RHCnet; ECGFounder https://github.com/PKUDigitalHealth/ECGFounder.
- **Code availability:** Study 1 https://github.com/Rugved3-droid/ecg-cpo-papi (freeze commits 8053e36, b4920ab, 8d678c2, ffd29c0, 258af2e). Study 2 https://github.com/Rugved3-droid/ecgai-pcwp-tracking (plan frozen at bb2510a; final analysis at tag pmea-submission). See the open questions: neither link is fully live yet.
- **AI disclosure (Acknowledgements):** During the preparation of this work, the authors used Claude Code (Anthropic; Claude Opus 5.5) to write analysis code under the first author's direction; Claude Opus 5.5 (Anthropic), a large language model with image input, to produce the initial rhythm labels of 144 ECG strips, all of which were reviewed by a physician; and ChatGPT (OpenAI) and Claude (Anthropic) for external critique of the methods. After using these tools, the authors reviewed all code, outputs and text and take full responsibility for the content of the publication.
- **CRediT:** Rugved Parmar: conceptualization, methodology, software (with AI assistance), formal analysis, investigation, data curation, visualization, writing – original draft, project administration. Md Fahim: methodology (Study 1), writing – review and editing. Adam Budzikowski: supervision, writing – review and editing.
- **Previous submission / preprint:** Not under consideration elsewhere; not posted as a preprint.
- **Suggested reviewers:** none (optional at this journal).
- **Open access:** choose at acceptance (APC £2410 / €2765 / $3325, or free under the subscription model).
- **Group-size exception (30+ subjects per group):** requested in the cover letter.
