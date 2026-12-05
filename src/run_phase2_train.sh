#!/usr/bin/env bash
cd "$(dirname "$0")/.."
for v in base flip; do
  .venv/Scripts/python -I src/phase2_train.py . $v > logs/phase2_train_$v.log 2>&1
  echo "EXIT $v $?" >> logs/phase2_train_$v.log
done
echo ALLDONE > logs/phase2_train_done.log
