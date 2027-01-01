#!/bin/bash
# One board per process, one process at a time.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
for b in $1; do
  s=$(date +%s)
  timeout ${3:-300} $PY exp_a_full.py $b 8 361 $2 ${4:-4} 6 > out/a_log_$b.txt 2>&1
  echo "$b exit $? wall $(( $(date +%s) - s ))s | $(tail -1 out/a_log_$b.txt)"
done
