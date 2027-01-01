#!/bin/bash
# Pipeline cavity boards with the repository's default mesh mode (adaptive), three masses.
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f "queue[1-5].sh" > /dev/null; do sleep 5; done
for board in cavity cavlow; do
  log=out/expB_${board}_runs_adaptive.txt
  : > $log
  for pitch in 1 3; do
    for cfg in "1 lumped" "0.625 lumped" "0.5 lumped"; do
      ( time timeout 175 $PY expB.py run $board $pitch $cfg square adaptive ) >> $log 2>&1
    done
  done
  timeout 120 $PY expB.py table $board > out/expB_${board}_table.txt 2>&1
done
echo queue6 done
