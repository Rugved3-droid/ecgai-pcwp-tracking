#!/usr/bin/env bash
cd "$(dirname "$0")/.."
.venv/Scripts/python -I src/prereg_clean_thresholds.py . 6000 > logs/prereg_thresholds.log 2>&1
echo "EXIT $?" >> logs/prereg_thresholds.log
