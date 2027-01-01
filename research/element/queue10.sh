#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
for rep in 1 2 3; do
  for cfg in "cavity 1 1 lumped" "cavity 1 0.433 pattern" "cavity 1 0.55 lumped" "ell 1 1 lumped square adaptive" "ell 1 0.433 pattern square adaptive" "ell 1 0.55 lumped square adaptive"; do
    timeout 175 $PY expB.py run $cfg >> out/expB_runs_timing.txt 2>&1
  done
done
for rep in 1 2; do
  for cfg in "ell 0.2 1 lumped square fixed 5 200000" "ell 0.2 0.433 pattern square fixed 5 200000" "ell 0.2 0.55 lumped square fixed 5 200000" \
    "cavity 0.4 1 lumped square fixed 5 200000" "cavity 0.4 0.433 pattern square fixed 5 200000" "cavity 0.4 0.55 lumped square fixed 5 200000"; do
    timeout 175 $PY expB.py run $cfg >> out/expB_runs_timing.txt 2>&1
  done
done
echo queue10 done
