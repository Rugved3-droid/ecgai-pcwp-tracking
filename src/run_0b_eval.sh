#!/usr/bin/env bash
# Phase 0b: CRC-test the CODE-15% part 2 zip, then run the one-time lead-I feature evaluation (folds 9-10).
# Run in its own terminal window (outside Claude Code's background-job memory reaper).
cd "$(dirname "$0")/.."
{ unzip -tq data/raw/code15/exams_part2.zip && echo "part2 zip CRC OK; extracted size $(stat -c %s data/raw/code15/part2/exams_part2.hdf5)"; } > logs/unzip_part2.log 2>&1
.venv/Scripts/python -I src/phase0b_features_eval.py . > logs/features_eval.log 2>&1
echo "EVAL EXIT $?" >> logs/features_eval.log
