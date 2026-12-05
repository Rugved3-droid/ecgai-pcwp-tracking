#!/usr/bin/env bash
# Phase 0b step 5: raw vs processed for all 26 vasodilator records. Run in its own terminal window.
cd "$(dirname "$0")/.."
.venv/Scripts/python -I src/phase0b_raw.py . > logs/raw_compare.log 2>&1
echo "RAW EXIT $?" >> logs/raw_compare.log
