#!/usr/bin/env bash
cd "$(dirname "$0")/.."
.venv/Scripts/python -I src/phase2_extract.py . > logs/phase2_extract.log 2>&1
echo "EXIT $?" >> logs/phase2_extract.log
