#!/usr/bin/env bash
cd "$(dirname "$0")/.."
.venv/Scripts/python -I src/phase3_pca.py . > logs/phase3_pca.log 2>&1
echo "EXIT $?" >> logs/phase3_pca.log
