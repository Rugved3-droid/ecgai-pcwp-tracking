# Blinded rhythm over-read: instructions for readers

**Images:** `D:\ecgai-pcwp-tracking\data\derived\overread\reader1\` (144 strips: 3 per patient-moment, shuffled) and `...\reader2\` (30 strips: 5 patients, all 6 strips each; the second reader's 20%).
**Label files:** `overread/labels_reader1.csv` and `overread/labels_reader2.csv`.

**Each strip:** 10 s of ECG from one patient at one moment. Label every strip on its own; don't try to match strips to each other. The top row is the chest patch. The rows below are catheter-lab (Mac-Lab) leads, as recorded.
- **Scale:** 25 mm/s and 10 mm/mV, with a 1 mV × 200 ms calibration pulse on every row. The amplitude scale comes from the recording headers and is not independently verified.
- **Display filter:** 0.5 Hz high-pass only, so pacing spikes are not smoothed.
- **Flat rows:** a flat row means that lead carried no signal.

**What to fill in:**
- **`rhythm`:** exactly one of:
  - `sinus`
  - `AF/flutter`
  - `atrial-paced`
  - `ventricular-paced`: includes biventricular pacing.
  - `other`: put the rhythm in `other_text` (fixed list below).
  - `uninterpretable`
- **`comment`:** optional, e.g. "frequent PVCs" or "patch noisy, Mac-Lab clear".

**Rules:**
- Label the underlying rhythm only. Ectopic beats do not change the label; note them in `comment`.
- AV-sequential pacing → `ventricular-paced`. Atrial flutter → `AF/flutter`.
- Sinus with first-degree AV block or with ectopy → `sinus`.
- For `other`, `other_text` must be exactly one of: `junctional`, `atrial tachycardia`, `SVT`, `complete heart block`, `second-degree AV block`, `idioventricular`.
  - Anything else is flagged, and you recode it, still blind to the key, before the key is joined.
  - Two "other" labels count as the same rhythm only if this text matches.
- Do not open `overread/KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv`.
- Do not run `git show`, `git diff` or `git log -p` on the commits that added or changed the key (`1e44d1f`, `1310ffc`).
- Commit your labels first.
- Reader 2 works independently and does not see reader 1's labels.
