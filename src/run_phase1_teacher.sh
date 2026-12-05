#!/usr/bin/env bash
cd "$(dirname "$0")/.."
.venv-teacher/Scripts/python -I src/phase1_teacher.py . > logs/phase1_teacher.log 2>&1
echo "EXIT $?" >> logs/phase1_teacher.log
