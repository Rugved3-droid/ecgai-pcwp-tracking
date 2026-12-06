# Abstract

**Objective.** Electrocardiogram (ECG)-based models are being developed to estimate filling pressure, and wearable versions are intended for repeated use. We asked whether one such score follows acute within-patient changes in pulmonary capillary wedge pressure (PCWP), not only between-patient differences in its level.

**Approach.** A published 12-lead model for elevated PCWP was reconstructed and distilled into a single-lead model. In an open dataset of right-heart catheterization with a wearable chest patch, the change in score between a baseline and an on-vasodilator wedge measurement was regressed on the change in PCWP, adjusted for heart rate change, baseline PCWP and elapsed time. The analysis plan was frozen before any model was run on these data. Supporting analyses tested between-patient discrimination, continuous pulmonary artery pressure, model-agnostic ECG features, and, in a second study, cardiac output and pulsatility in three cohorts.

**Main results.** The score varied strongly with rhythm and structural diagnoses (up to {h4_max} reference standard deviations). In {n_primary} paired observations, PCWP fell by a mean of {dpcwp_mean_abs} mmHg, but the score did not show the expected response: slope {b_primary} logit/mmHg (95% confidence interval {bci_primary}). The interval limits a concordant score decrease to about {fall10} logit per 10 mmHg fall. Supporting analyses were null. The flow study found no consistent incremental value over heart rate or elapsed time.

**Significance.** Estimating a filling-pressure level and tracking its change are separate measurement claims. This score did not show the expected response to acute falls in PCWP, so serial use needs its own validation.

# Keywords

electrocardiography; pulmonary capillary wedge pressure; wearable sensors; deep learning; measurement validation; hemodynamic monitoring

# 1. Introduction

Filling pressure guides much of heart failure care, and pulmonary capillary wedge pressure (PCWP) is its reference measurement. Because PCWP needs right-heart catheterization, there is strong interest in estimating it non-invasively. Deep learning models applied to the 12-lead electrocardiogram (ECG) can identify patients whose PCWP is elevated [@schlesinger;@raghu], and a related single-lead model trained on paired ECG and catheterization recordings has been described [@chais]. Wearable sensing, including seismocardiography, has been used to estimate PCWP or its changes in heart failure [@shandhi;@klein2025], and in 2026 the US Food and Drug Administration granted a De Novo request for 'PCWP Analysis Software', classified as a software device system for estimation of cardiac pressures [@fda].

These developments share one premise that is rarely tested directly. A model trained to separate patients with high and low PCWP is a model of **level**. A wearable used repeatedly is expected to report **change**: when PCWP falls with treatment, the score should fall too. The two properties are distinct in measurement terms. A score can rank patients correctly while not responding to changes within a patient, for example if it mainly encodes stable features that differ between patients, such as rhythm, conduction or chamber enlargement. The ECG does respond to acute unloading: ECG voltages change with short-term diuresis in heart failure [@madias2005]. Whether a learned filling-pressure score follows such changes is an empirical question.

We tested it in the only open dataset we know of that combines wearable ECG with repeated invasive PCWP: right-heart catheterization with a vasodilator challenge, recorded with a chest-worn patch [@scgrhc;@shandhi]. We reconstructed a published 12-lead model for elevated PCWP [@schlesinger], distilled it into a single-lead model that can read the patch, and asked whether the change in its output follows the change in PCWP within each patient. The analysis plan, including the claim criterion, was frozen before any model was run on these data.

Two supporting questions frame the result. First, does the score separate patients by PCWP at rest, and what drives it? Second, a separate three-cohort study asked whether ECG features add information about cardiac output (CO) or right ventricular pulsatility beyond heart rate (HR) or elapsed time; we report it in condensed form because it tests the same premise for flow. The central claim of this paper is deliberately narrow, and we state what it does not cover.

# 2. Methods

## 2.1 Design and reporting

This is a secondary analysis of public, de-identified datasets, reported following TRIPOD+AI where applicable [@tripodai]. **Study 2** (filling pressure) is the primary study. Its analysis plan was frozen at git commit `bb2510a` on 5 December 2026, before any model output, ECG feature or embedding had been computed on the catheterization or wearable test data. The plan was written after the tabulated pressures had been seen (outcome-aware, model-blind), and the paper states this. Every later change was recorded, dated, in a deviations log with what had been seen at the time (15 entries; supplementary section S1). Analyses requested after the primary results were seen are labelled post hoc and reported separately. **Study 1** (flow) was conducted earlier with its own frozen protocols and is summarised in section 2.8 and the supplement.

## 2.2 Data sources

**SCG-RHC** (PhysioNet, version 1.0.0) contains 83 right-heart catheterizations in 73 patients with heart failure, with a wearable chest patch (single-lead ECG and seismocardiogram), catheterization-laboratory (Mac-Lab) surface ECG and pressures, and tabulated hemodynamics [@scgrhc;@shandhi;@goldberger]. Twenty-six procedures included a vasodilator challenge (nitroprusside, nitroglycerin or inhaled nitric oxide) with a wedge measurement before and during the drug. **PTB-XL** (version 1.0.3; 21,799 12-lead ECGs from 18,869 patients) provided labelled ECGs for training and construct checks [@ptbxl;@wagner2020]. **CODE-15%** contributed unlabelled 12-lead ECGs for training [@code15;@ribeiro2020]. A paired clinical 12-lead and Apple Watch dataset from childhood cancer survivors (SJLIFE; 243 pairs) was used for a device-transfer analysis reported in the supplement [@sjlife]. Study 1 additionally used the MIMIC-III Waveform Database Matched Subset [@mimic3wdb;@mimic3] and VitalDB [@vitaldb].

## 2.3 Teacher model: reconstruction of a published 12-lead model

The teacher is RHCNet, a published 12-lead model that outputs probabilities for mean pulmonary artery pressure > 20 mmHg, PCWP > 15 mmHg, pulmonary vascular resistance > 3 Wood units and CO [@schlesinger;@rhcnet]. We used the released weights (repository commit `{rhc_commit}`). The current release does not reproduce the output shown in the repository's own demonstration notebook. A 2023 code change removed the rectified linear activation before the final layer while the weights stayed unchanged. With that activation restored, the released weights reproduce the published example to within 5.6 × 10⁻⁸; as released, they do not (supplementary section S5). We therefore used an **architecture reconstruction (restored ReLU before the final layer)**. The two versions differ substantially: on 1,000 PTB-XL ECGs the as-released code flagged 99.9% as PCWP > 15 mmHg and the reconstruction 28.9%, and their mean pulmonary artery pressure outputs had a Spearman correlation of only 0.20. We identified this issue; we report it so that others can check it.

All teacher and student inputs passed through one 0.5–40 Hz second-order zero-phase Butterworth filter after resampling to 500 Hz. This choice was made and logged before the student was trained (deviation 1), because CODE-15% recordings are not baseline-corrected.

## 2.4 Single-lead student

The patch records a single lead closest to lead I. We therefore distilled the teacher's filtered PCWP > 15 mmHg logit into a lead-I student: a one-dimensional residual network ({student_params} parameters) trained on lead I from PTB-XL folds 1–7 and CODE-15% ({pool_n} ECGs in the development pool), with PTB-XL fold 8 for early stopping. The loss combined mean squared error on the teacher's logit, an auxiliary term for the other three outputs, and a ranking term. Folds 9–10 were held out and evaluated once. A variant trained with random polarity inversion was also evaluated; the plan did not specify how a variant would be chosen, and choosing the base model after the held-out evaluation is recorded as deviation 3. The frozen student's weights hash (sha256 `{student_sha}…`) was appended to the plan before any SCG-RHC data were used. The student's output (the **score**) is a logit for PCWP > 15 mmHg. Its agreement is agreement with the teacher, not with measured pressure.

## 2.5 Paired catheterization data

**Pairs.** Of the 26 vasodilator procedures, two were excluded before any ECG was read: one with coarse time alignment and an implausible pressure, and one without an on-drug PCWP. This left 24 candidate pairs (figure 1).

**ECG windows.** For each state, the twelve non-overlapping 10-s patch windows within ±60 s of the tabulated wedge timestamp were candidates. A window was clean if it had no flat run longer than 1 s, no corrupted sample, at least four R peaks with HR 30–180 min⁻¹, and a median beat-to-template correlation of at least 0.54. The correlation threshold was fixed on PTB-XL and CODE-15% only, as the first percentile in unflagged PTB-XL ECGs. A state needed at least three clean windows. Its value for any quantity (score, HR, feature) was the median over clean windows. One record failed only the corrupted-sample rule, because of a steady DC offset under an intact ECG; it was retained after the rule was judged not to apply, and the literal rule forms a sensitivity set (deviation 10).

**Patch polarity.** The patch lead's orientation varies between patients. One polarity per recording was set, before any model output, from the whole-recording median beat: the recording was inverted if its largest QRS deflection was negative.

**Rhythm.** Rhythm was first labelled by a large language model with image input (Claude, Anthropic), blinded to recording, state and pressure, under fixed written conventions; all 144 labels were then reviewed by a physician (R.P.), who concurred with each. Three 10-s strips per state were labelled, and the state's rhythm was the majority label. A pair was excluded if its rhythm class differed between states. Details, including two rule revisions made before unblinding, are in supplementary section S4.

## 2.6 Outcomes and analyses

**H2, primary: within-patient tracking.** For each patient,

Δscore = a + b·ΔPCWP + c₁·ΔHR + c₂·PCWP_baseline + c₃·elapsed time + e,

where Δ denotes on-drug minus baseline, ΔHR comes from the same ECG windows, and elapsed time is the interval between the two wedge measurements. The model was fitted by ordinary least squares, with a 95% confidence interval (CI) for b from the t distribution. The prespecified claim criterion was **b > 0 with a 95% CI excluding 0**: the score falls when PCWP falls. A non-significant b was to be reported as "not detected at this n", with the minimum detectable effect, and not as evidence of no tracking. Supporting statistics were the partial correlation (patient bootstrap, 2,000 resamples), HC3 robust errors, a linear mixed model with both states stacked, and a comparison with HR alone: ρ(Δscore, ΔPCWP) minus ρ(ΔHR, ΔPCWP), with a paired bootstrap CI. Sensitivity sets S1–S12 (supplementary table S3) included a traceable-patch subset, systemic vasodilators only, **Mac-Lab lead I in place of the patch (S3; the prespecified cross-check, because the student is not validated against the teacher on the patch)**, a ±120 s window, no co-treatment, a stricter clean-window threshold, no atrial fibrillation or ventricular pacing, and rhythm-stability and label-confidence subsets. The conclusion was to be called robust only if b kept its sign in S1–S4.

**Model-agnostic arm.** To check whether the null result was specific to the learned score, the same model was fitted to the change in QT interval and in QRS amplitude (lead-I features validated against Glasgow lead-I measurements on PTB-XL [@ptbxlplus]), and an ECG foundation model's single-lead embedding [@ecgfounder] was tested as a block of four principal components (fitted on PTB-XL only) by reversing the regression and using a Freedman–Lane permutation test [@freedmanlane] with 10,000 permutations. The three tests were Holm-adjusted.

**Dense PA-pressure tracking (secondary).** The continuous catheter trace gave pulmonary artery mean pressure (PAM) in many 10-s windows per patient. Patients with at least 12 windows that were both PA-like and ECG-clean, from 2 min before the baseline wedge to 5 min after the on-drug wedge, were included. For each patient, the score was regressed on standardised PAM, HR and a natural cubic spline of time (4 degrees of freedom), and the per-patient coefficients were tested against 0 across patients. PAM is not PCWP; this analysis concerns PA pressure.

**H1, secondary: discrimination at rest.** In each patient's first procedure (n = 72 planned), the baseline score was compared with PCWP > 15 and > 18 mmHg by the area under the receiver operating characteristic curve (AUROC), with leave-one-patient-out logistic comparators using HR alone and HR, age and sex on the same patients [@hanley].

**H4, construct check.** On PTB-XL, the score for left ventricular hypertrophy, left atrial enlargement, atrial fibrillation, complete left bundle branch block and low voltage was compared with normal ECGs, adjusted for age and sex, and expressed in standard deviations of each model's output in normal ECGs.

## 2.7 Statistics and sample size

The paired within-patient design is efficient because each patient is their own control. Even so, SCG-RHC is small; it is, to our knowledge, the only public dataset with wearable ECG and repeated invasive PCWP. The minimum detectable partial correlation at 80% power, α = 0.05, was {mde22} at n = 22, so only a large effect could be detected; moderate effects could be missed. Sample-size criteria for developing prediction models [@riley] do not apply to this test of an existing score, but the same constraint (few patients) limits precision. Patient-level bootstrap intervals used 2,000 resamples and seed 20261205. Analyses used Python 3 with NumPy, pandas, SciPy, statsmodels, scikit-learn, PyTorch, TensorFlow (teacher only) and wfdb.

## 2.8 Study 1: flow (condensed)

Study 1 asked whether ECG features add information about CO, cardiac power output and the pulmonary artery pulsatility index (PAPi) beyond HR; cardiac power output and PAPi carry prognostic information in cardiogenic shock and right ventricular failure [@fincke;@korabathina]. It used the SCG-RHC Mac-Lab ECG at catheterization (static estimation), MIMIC-III (a locked intensive-care test set) and VitalDB (intraoperative continuous thermodilution CO). Each protocol was frozen at a git commit before outcomes were analysed. Validation held out whole patients, because random splits of repeated measurements leak patient identity [@saeb;@kapoor], and leave-pair-out AUROC was added because leave-one-out AUROC is biased when signal is weak [@parker;@airola]. Comparators included linear HR, a same-learner HR ladder and, in VitalDB, elapsed surgical time. Arterial pressure waveform features served as a positive control for CO. Benchmark effect sizes (0.10 L/min for CO mean absolute error and 0.05 for log(PAPi)) were set **after** the MIMIC-III test intervals had been seen; we use them only as **retrospective benchmarks** for the size of effects that could be excluded [@lakens], not as prespecified equivalence margins. A post hoc arm using the same ECG foundation model on the SCG-RHC Mac-Lab ECG is reported in the supplement. Full methods are in supplementary section S9.

## 2.9 Sex and gender

Sex was taken from each dataset's records. It was included as a covariate in the H1 comparator and the H4 model, and was not analysed as a primary variable. The SCG-RHC analysis sets are predominantly male (H2 {sex_h2}; H1 {sex_h1}); these are public datasets and we had no control over enrolment, so sex-specific conclusions cannot be drawn.

## 2.10 Use of AI tools

Analysis code was written with Claude Code (Anthropic) under the first author's direction. A large language model with image input (Claude, Anthropic) produced the initial rhythm labels, as described in section 2.5. ChatGPT (OpenAI) and Claude were used for external critique of the methods. The authors reviewed all code, outputs and text and take full responsibility for the work.

# 3. Results

## 3.1 Cohorts

Figure 1 shows the flow from 73 patients and 83 procedures to each analysis set, and its overlap with Study 1. Of the 24 candidate pairs, {rh_sinus} were in sinus rhythm at baseline, {rh_vp} were ventricular-paced, {rh_af} were in atrial fibrillation or flutter, and 2 had other rhythms. One pair was excluded because its rhythm class changed between states (complete heart block at baseline and ventricular pacing on drug, a low-confidence call; adding it back is sensitivity set S12). One was excluded for too few clean windows. The H2 primary set therefore had {n_primary} patients ({sex_h2}). Table 1 summarises the cohorts. Clean-window pass rates were {pass_bl}% at baseline and {pass_vi}% on drug ({pass_diff} percentage points). Polarity was inverted in {flip_pairs} of the 24 pair recordings. PCWP fell in {pcwp_fell} pairs, rose in {pcwp_rose} and was unchanged in {pcwp_same}. The mean change was {dpcwp_mean} mmHg (SD {dpcwp_sd}; range {dpcwp_min} to {dpcwp_max}), over a median {elapsed_med} min between wedge measurements (range {elapsed_min}–{elapsed_max}).

[[TABLE 1]]

[[FIGURE 1]]

## 3.2 The score reflects rhythm and structural diagnoses

On held-out PTB-XL ECGs ({ag_n} ECGs, {ag_pat} patients), the student agreed with the teacher with ICC(3,1) {ag_icc} (95% CI {ag_ci}). With atrial fibrillation removed, the ICC was {agnoaf_icc}. Both exceed the teacher's own agreement between two different ECGs of the same patient, taken days to years apart ({nf_icc}; {nf_pat} patients); the two figures measure different things. A heart-rate-only model reproduced little of the teacher's output (ICC {ag_hr_icc}).

All five diagnostic contrasts were large and positive for both models (figure 2(a)). For the student on fold 10:

| Diagnosis | Difference from normal ECGs (reference SD) |
|---|---|
| Atrial fibrillation | {h4s_AFIB} |
| Complete left bundle branch block | {h4s_CLBBB} |
| Left atrial enlargement | {h4s_LAOLAE} |
| Left ventricular hypertrophy | {h4s_LVH} |
| Low voltage | {h4s_LVOLT} |

The ordering matched the teacher's. At rest, the score was therefore driven strongly by rhythm and structure (post hoc, figure 3(a)). Paced and fibrillating PTB-XL ECGs scored as high as most SCG-RHC recordings. [[FIGURE 2]]

SCG-RHC sinus-rhythm recordings scored higher than PTB-XL normal sinus ECGs (median {sin_scg} vs {sin_norm}), in the range of PTB-XL sinus ECGs with structural labels (median {sin_struct}). This shift appeared equally on the patch and on Mac-Lab lead I ({sin_scgI}), so it was not specific to the patch; its cause is unresolved.

## 3.3 H2: the expected within-patient response was not detected

All quantities are on-drug minus baseline. The mean change in score was {dlogit_mean} logit (SD {dlogit_sd}). Of 22 patients, the score fell in {logit_fell} and rose in {logit_rose}. The adjusted slope was **b = {b_primary} logit/mmHg (95% CI {bci_primary}; p = {bp_primary})**, with partial r {h2_pr} (95% CI {h2_pr_ci}); figure 2(b).

**The prespecified criterion (b > 0 with a CI excluding 0) was not met.** Under the plan's wording, tracking was not detected at this sample size. The interval limits a **concordant** score decrease to about {fall10} logit per 10 mmHg fall in PCWP; it does not exclude a **discordant** rise of up to about {rise10} logit. Expressed against the between-patient SD of the baseline score in this cohort ({sd_scg} logit), the largest compatible concordant decrease is {ub_sd_scg} SD per 10 mmHg. Against the SD of the score in PTB-XL normal ECGs ({sd_ref} logit), it is {ub_sd_ref} SD. These are statements about the score, not estimates of pressure error.

Other estimates gave the same picture:

| Analysis | Estimate (95% CI) |
|---|---|
| HC3 robust errors | p = {h2_hc3_p} |
| Mixed model, PCWP coefficient | {mm_b} ({mm_ci}) logit/mmHg |
| Without ΔHR (post hoc) | b {b_nohr} ({bci_nohr}) |
| Unadjusted (post hoc) | b {b_unadj} ({bci_unadj}) |

Leaving out each patient in turn gave slopes from {loo_min} to {loo_max}, all negative and none with a CI excluding 0. The score's change correlated with the PCWP change no better than HR did: ρ {rho_logit} vs {rho_hr}, difference {rho_diff} (95% CI {rho_diff_ci}). In every sensitivity set, the CI for b included 0 (table 2). b kept its sign in S1–S4, so under the plan's definition the non-detection is robust. On Mac-Lab lead I (S3, n = {n_S3}), b was {b_S3} (95% CI {bci_S3}).

[[TABLE 2]]

## 3.4 Model-agnostic arm, dense PA pressure and discrimination at rest

None of the representations changed with PCWP beyond HR:

| Representation | Estimate | p |
|---|---|---|
| ΔQT (n = {qt_n}) | b {qt_b} ms/mmHg ({qt_ci}) | {qt_p} |
| ΔQRS amplitude (n = {qrs_n}) | b {qrs_b} mV/mmHg ({qrs_ci}) | {qrs_p} |
| Foundation-model embedding, four components | partial F {fm_F} ({fm_df} df) | {fm_p} (permutation) |

The Holm-adjusted p was {holm_max} for all three.

In the dense analysis ({dense_np} patients, {dense_nw} windows), the mean per-patient coefficient for PAM was {dense_b} logit per within-patient SD (95% CI {dense_ci}; p = {dense_p}); figure 3(b). Quadratic time, diastolic PA pressure, nitroprusside only and the traceable-patch subset gave the same result (supplementary table S6).

At rest (H1), {h1_15_n} of the 72 planned patients had a baseline wedge timestamp and at least three clean windows. The score's AUROC was {h1_15_auc} (95% CI {h1_15_ci}) for PCWP > 15 mmHg and {h1_18_auc} ({h1_18_ci}) for > 18 mmHg (Holm p = {h1_15_holm}). In the same patients, HR, age and sex together gave {h1_15_has} and {h1_18_has}. The difference was {h1_15_d} (95% CI {h1_15_dci}) and {h1_18_d} ({h1_18_dci}). On Mac-Lab lead I ({h1i_15_n} patients), the score's AUROCs were {h1i_15_auc} and {h1i_18_auc}, against {h1i_15_has} and {h1i_18_has} for HR, age and sex.

[[FIGURE 3]]

## 3.5 Study 1: flow

Figure 4 summarises the supporting flow study. In the MIMIC-III locked test set ({s1_mim_co_pat} patients), ECG features did not reduce CO error compared with HR: improvement {s1_mim_co_dmae_full} L/min, with mean absolute errors of {s1_mim_co_ECG_mae} and {s1_mim_co_HR_lin_mae} L/min. For log(PAPi) the improvement was {s1_mim_papi_dmae_full}. Both upper confidence limits lay below the retrospective benchmarks.

In VitalDB ({s1_vdb_co_cases} liver transplantations), ECG features tracked within-patient CO better than HR (Δ trend r {s1_vdb_co_dr_full}). All VitalDB CO cases were liver transplantations, in which the operation follows a stereotyped course [@hilmi]. Elapsed surgical time alone tracked CO at least as well (trend r {s1_vdb_co_T_r_full}), and adding ECG features to time added nothing ({s1_vdb_co_ETvT_full}). Arterial pressure waveform features, the positive control, improved CO tracking over the ECG model (Δr {s1_vdb_A_vs_E_full}).

At SCG-RHC catheterization ({s1_scg_p_n} patients), the ECG model's leave-one-patient-out AUROC for cardiac index < 2.2 L/min/m² was {s1_scg_lopo_ci22_E_full}. The post hoc foundation-model arm, previously unreported, did not improve on the baseline model: Δ leave-pair-out AUROC {s1_fm_P5} for cardiac power output < 0.8 W, and log(PAPi) error improvement {s1_fm_P6} (supplementary section S9).

[[FIGURE 4]]

# 4. Discussion

In {n_primary} paired catheterization observations during vasodilator challenge, a single-lead ECG filling-pressure score, distilled from a published 12-lead model, did not show the expected within-patient response to acute falls in PCWP. The same score varied strongly with rhythm and structural ECG diagnoses. The non-detection held:
- with Mac-Lab lead I in place of the patch;
- without HR adjustment;
- after leaving out any single patient;
- in every prespecified sensitivity set.

Model-agnostic ECG features and a foundation-model embedding also did not change with PCWP beyond HR. A dense analysis of continuous PA pressure was likewise null.

**Level and change are separate measurement claims.** A filling-pressure score can be informative between patients while failing to follow within-patient change. Our between-patient results were weak in this small cohort: the score did not beat HR, age and sex at rest. The construct check showed why the score is high or low: atrial fibrillation, left bundle branch block, pacing and chamber enlargement raise it by several reference standard deviations. These are stable features. They are associated with chronically raised filling pressure, but they do not change in minutes when a vasodilator lowers PCWP. A score built mostly from them can rank patients plausibly while staying flat within each patient. Our data show this pattern for one score; they do not show that it holds for other models or for the ECG in general.

**What the study tested and what it did not.**
- **Direction:** the challenge mainly tested **falls** in PCWP under drug exposure; PCWP rose in only one pair.
- **Not tested:** spontaneous rises, slower congestion and decongestion over days, and treatments other than vasodilators.
- **Other models:** independently trained single-lead or multimodal models were not tested. This includes the single-lead model CHAIS [@chais], for which we found no public release, and systems that combine the ECG with seismocardiography [@shandhi;@klein2025;@fda].
- **Acoustic and mechanical signals:** our results say nothing about wearable devices that rely on these. In Study 1, the arterial waveform tracked CO where the ECG did not, consistent with the view that flow estimation needs a mechanical signal [@saugel].
- **Teacher:** the student imitates a reconstruction of RHCNet, not necessarily the exact model evaluated in its publication. We documented the difference between the two code versions so that others can test both.

**Interpretation of the interval.** The CI excludes a concordant decrease larger than about {fall10} logit per 10 mmHg PCWP fall, roughly {ub_sd_scg} SD of the between-patient spread of the score. It does not exclude smaller responses. A model could respond weakly and still be useful in aggregate, but not as a serial monitor read by an individual patient or clinician. The point estimate was in the discordant direction, and a discordant rise of up to about {rise10} logit is compatible with the data.

**Limitations.**
- **Sample size:** the cohort is small and could detect only large effects.
- **Rhythm and covariates:** many patients were paced or in atrial fibrillation, conditions in which ECG morphology may be less informative. The S7 subset without them was small (n = {n_S7}), and its CI was wide.
- **Wedge timestamps:** these are approximate.
- **Drug start time:** this is undocumented, so elapsed time is measured wedge to wedge, and drug and time effects cannot be fully separated.
- **Patch validation:** the student has not been validated against the teacher on the patch. Mac-Lab lead I serves as the cross-check and gave the same result.
- **Rhythm labels:** these came from a language model with physician concurrence, not independent physician reading. The physician review was not independent of the AI labels, and no second human reader is reported.
- **Teacher:** this is a reconstruction.
- **Plan timing:** the plan was frozen after the tabulated pressures had been seen, although before any model output on these data.
- **Overlap between studies:** both studies use SCG-RHC, with overlapping patients (figure 1). They are not independent replications, and their pressure and flow results are not pooled.
- **Study 1 benchmarks:** these were set after test intervals were seen and are retrospective.

**Implications.** For ECG-based filling-pressure estimation, a validation of level does not establish tracking. Serial use should be validated with paired within-patient data, prespecified change criteria and comparators that include HR, rhythm and time, before the score is used to follow a patient.

# 5. Conclusions

A single-lead ECG filling-pressure score varied strongly with rhythm and structural diagnoses but did not show the expected within-patient response to acute PCWP falls during vasodilator challenge in {n_primary} paired catheterization observations. Estimating a level and tracking a change need separate validation.
