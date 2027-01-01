#!/bin/bash
# ./run_rail.sh "board board ..." "variant,variant,..." [timeout seconds per board]
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for b in $1; do
  s=$(date +%s)
  timeout ${3:-170} /home/user/SPD-PI-Analyzer/.venv/bin/python exp_rail.py $b $2 >> out/r_log_$b.txt 2>&1
  echo "$b [$2] exit $? wall $(( $(date +%s) - s ))s"
done
