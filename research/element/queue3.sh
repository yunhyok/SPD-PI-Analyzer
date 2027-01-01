#!/bin/bash
# Finer and adaptive references for the L boards (the x0.4 fixed reference still has corner error), then new tables.
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f "queue1.sh|queue2.sh" > /dev/null; do sleep 5; done
for board in ell ellcaps; do
  log=out/expB_${board}_runs2.txt
  : > $log
  for cfg in "0.2 1 lumped square fixed 5 200000" "0.2 0.5 lumped square fixed 5 200000" "0.4 1 lumped square adaptive" "0.4 0.5 lumped square adaptive"; do
    ( time timeout 175 $PY expB.py run $board $cfg ) >> $log 2>&1
  done
  timeout 120 $PY expB.py table $board > out/expB_${board}_table.txt 2>&1
done
echo queue3 done
