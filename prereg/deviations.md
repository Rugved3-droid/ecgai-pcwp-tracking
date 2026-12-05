# Deviations and clarifications after freezing (plan frozen at `bb2510a`, 2026-12-05)

Each entry: date; what; why; whether any outcome-linked model output had been seen.

## 1. 2026-12-05: teacher filter variant was not prespecified (clarification, not yet a change)

- **What:** `prereg/analysis_plan.md` does not say whether the teacher (and so the student targets) uses the unfiltered input or the 0.5–40 Hz band-passed input. Phase 1 computed both (`src/preprocess.py`, variants `raw` and `bp`).
- **H4 (PTB-XL):** reported for both variants. `raw` was labelled primary in `src/phase1_analysis.py` at analysis time, not in advance. The conclusions are the same: all 5 effects are positive and Holm-significant in both, effect sizes within 0.06 SD of each other (largest difference CLBBB, 0.053) (`results/phase1_h4.csv`).
- **Why it matters beyond H4:** on CODE-15%, `raw` and `bp` teacher logits correlate only 0.46 (PTB-XL 0.98), because CODE-15% exams are not baseline-corrected (`results/phase1_filter_diag.txt`). The variant must be fixed before Phase 2 (distillation targets) and before any SCG-RHC or SJLIFE model run (H1–H3).
- **Outcome-linked model output seen:** none. No model has been run on SCG-RHC or SJLIFE.
- **Resolution:** pending the decision at GATE 1 (`reports/phase1.md` §6).
