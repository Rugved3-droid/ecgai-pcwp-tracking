# Blinded rhythm over-read: instructions for readers

**Images:** `D:\ecgai-pcwp-tracking\data\derived\overread\reader1\` (48 strips) and `...\reader2\` (10 strips, the second reader's 20%).
**Label files:** `overread/labels_reader1.csv` and `overread/labels_reader2.csv`.

**Each strip:** 10 s of ECG from one patient at one moment. The top row is the chest patch. The rows below are catheter-lab (Mac-Lab) leads, as recorded.
- **Scale:** 25 mm/s and 10 mm/mV, with a 1 mV × 200 ms calibration pulse on every row. The amplitude scale comes from the recording headers and is not independently verified.
- **Display filter:** 0.5 Hz high-pass only, so pacing spikes are not smoothed.
- **Flat rows:** a flat row means that lead carried no signal.

**What to fill in:**
- **`rhythm`:** exactly one of:
  - `sinus`
  - `AF/flutter`
  - `atrial-paced`
  - `ventricular-paced`: includes biventricular pacing.
  - `other`: describe it in `other_text`, e.g. junctional or ectopic atrial.
  - `uninterpretable`
- **`comment`:** optional, e.g. "frequent PVCs" or "patch noisy, Mac-Lab clear".

**Rules:**
- Label the underlying rhythm. Occasional ectopic beats do not change the label; note them in `comment`.
- Do not open `overread/KEY_DO_NOT_OPEN_until_reader1_labels_committed.csv`.
- Do not run `git show`, `git diff` or `git log -p` on the commit that added the key.
- Commit your labels first.
- Reader 2 works independently and does not see reader 1's labels.
