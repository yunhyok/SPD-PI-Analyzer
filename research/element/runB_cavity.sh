#!/bin/bash
# Experiment B, cavity boards: one pipeline process per line, sequential.
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
for board in cavity cavlow; do
  log=out/expB_${board}_runs.txt
  : > $log
  for pitch in 1 1.8 3 4.5; do
    for cfg in "1 lumped" "0.625 lumped" "0.5 lumped" "0.5 blend" "0.625 blend"; do
      timeout 175 $PY expB.py run $board $pitch $cfg >> $log 2>&1
    done
  done
  for pitch in 1.0746 1.934 3.224; do
    for cfg in "1 lumped" "0.5 lumped" "0.5 blend"; do
      timeout 175 $PY expB.py run $board $pitch $cfg hex >> $log 2>&1
    done
  done
  for modes in 20 60; do
    timeout 175 $PY expB.py run $board 1 1 lumped square fixed $modes >> $log 2>&1
  done
  for cfg in "1 lumped" "0.5 lumped"; do
    ( time timeout 175 $PY expB.py run $board 0.4 $cfg square fixed 5 200000 ) >> $log 2>&1
  done
  timeout 120 $PY expB.py table $board > out/expB_${board}_table.txt 2>&1
done
echo done
