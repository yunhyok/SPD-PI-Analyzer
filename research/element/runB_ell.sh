#!/bin/bash
# Experiment B, L-shaped boards with via ports: one pipeline process per line, sequential.
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
for board in ell ellcaps; do
  log=out/expB_${board}_runs.txt
  : > $log
  for cfg in "1 lumped" "0.5 lumped"; do
    ( time timeout 175 $PY expB.py run $board 0.4 $cfg ) >> $log 2>&1
  done
  for pitch in 1 1.8 3; do
    for cfg in "1 lumped" "0.625 lumped" "0.5 lumped" "0.5 blend"; do
      timeout 175 $PY expB.py run $board $pitch $cfg >> $log 2>&1
    done
  done
  for pitch in 1.0746 1.934 3.224; do
    for cfg in "1 lumped" "0.5 lumped"; do
      timeout 175 $PY expB.py run $board $pitch $cfg hex >> $log 2>&1
    done
  done
  for pitch in 1 3; do
    for cfg in "1 lumped" "0.625 lumped" "0.5 lumped"; do
      timeout 175 $PY expB.py run $board $pitch $cfg square adaptive >> $log 2>&1
    done
  done
  timeout 120 $PY expB.py table $board > out/expB_${board}_table.txt 2>&1
done
echo done
