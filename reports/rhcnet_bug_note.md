# Draft note to the RHCNet authors (NOT SENT)

**Subject:** RHCNet `hnet.py`: the 2023-05-18 refactor removes the ReLU before the final layer

Dear RHCNet authors,

Thank you for releasing RHCNet. While loading the published weights we found that the current `main` branch does not reproduce the output shown in `Examples/model_loading_demo.ipynb`. We believe the cause is a small change made in 2023, and we would be grateful for your confirmation.

**What changed.** Before commit 787aaca (2023-05-18, "corrected dropout bug"), `AppendNet` put all four dense layers (64, 48, 24, 4) in one loop that applied `act_f` (ReLU) before each. The refactor builds the last layer separately as `final_layer` and calls it after the loop, so the ReLU that preceded the 4-unit layer is no longer applied. `best_val_weights.pkl` and `ecg_supervised_416.h5` have not changed since 2021-07-09.

**Evidence.**

1. Example ECG from the notebook, columns mPAP, PCWP, PVR, CO:

| Version | Output |
|---|---|
| Notebook (committed 2022-01-13) | 0.85131, 0.62924, 0.27870, 0.76152 |
| Released weights, ReLU before the final layer | 0.85131, 0.62924, 0.27870, 0.76152 (largest difference 5.6e-8) |
| Released weights, current `main` | 0.93742, 0.99627, 0.99166, 0.99923 |

2. TensorFlow 2.4.1 with Python 3.8 (your `pkg_list.txt` versions) and TensorFlow 2.10.1 give the same output for the current code, so library versions do not explain it.

3. On a fixed random sample of 1,000 PTB-XL ECGs (unlabelled, seed 20261201), with your reported thresholds (PCWP 0.46, mPAP 0.52):

| Output | Median p, ReLU restored | Median p, current main | Above threshold, restored | Above threshold, main | Spearman of logits |
|---|---|---|---|---|---|
| PCWP>15 | 0.321 | 0.942 | 28.9% | 99.9% | 0.735 |
| mPAP>20 | 0.547 | 0.903 | 55.8% | 100.0% | 0.202 |
| PVR>3 | 0.126 | 0.886 | - | - | 0.299 |
| CO | 0.776 | 0.997 | - | - | 0.824 |

The rank correlations show that the change is not a monotone rescaling, so recalibrating a threshold would not correct it.

**What we did not test.** We have no RHC-labelled 12-lead data, so we cannot say how either version performs clinically. We inferred the history from the public commits only.

**Possible fix.** Apply `y = self.act_f(y)` immediately before `y = self.final_layer(y)`. A unit test asserting the notebook output would protect it.

Could you confirm that the ReLU-before-final-layer version is the one evaluated in the 2022 JACC: Advances paper?

With thanks,
[name, affiliation - to be completed by the author before sending]
