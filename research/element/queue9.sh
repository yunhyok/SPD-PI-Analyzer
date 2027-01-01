#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
for cfg in "cavity 1 1 lumped" "cavity 1 0.433 pattern" "cavity 1 0.55 lumped" "cavity 1 0.4 pattern" "cavity 3 0.433 pattern" "cavity 3 0.4 pattern" "cavity 1.8 0.433 pattern" \
  "cavity 1 0.433 pattern square adaptive" "cavlow 1 0.433 pattern" "cavlow 3 0.433 pattern" "cavlow 1 0.433 pattern square adaptive" \
  "ell 1 0.433 pattern square adaptive" "ell 1 0.433 pattern" "ell 3 0.433 pattern square adaptive" "ellcaps 1 0.433 pattern square adaptive" "ellcaps 1 0.433 pattern" \
  "ell 0.2 0.433 pattern square fixed 5 200000" "cavity 0.4 0.433 pattern square fixed 5 200000"; do
  timeout 175 $PY expB.py run $cfg >> out/expB_runs_pattern.txt 2>&1
done
echo queue9 done
