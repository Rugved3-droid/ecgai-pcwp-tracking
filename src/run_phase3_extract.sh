#!/usr/bin/env bash
cd "$(dirname "$0")/.."
.venv/Scripts/python -I src/phase3_extract.py . > logs/phase3_extract.log 2>&1
echo "EXIT $?" >> logs/phase3_extract.log
