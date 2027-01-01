#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
( time MASSES=0.55 timeout 175 $PY expE.py 250 180 10 ) > out/expE_250x180_10GHz_055.txt 2>&1
( time MASSES=0.55 timeout 175 $PY expE.py 420 300 6 ) > out/expE_420x300_6GHz_055.txt 2>&1
( time MASSES=0.55 timeout 175 $PY expE.py 200 150 6 ) > out/expE_200x150_6GHz_055.txt 2>&1
( time MASSES=0.55 timeout 175 $PY expE.py 250 180 10 low ) > out/expE_250x180_10GHz_low_055.txt 2>&1
for cfg in "cavity 1.8 0.55 lumped" "cavity 3 0.55 lumped square adaptive" "cavlow 1 0.55 lumped square adaptive" "ellcaps 1 0.55 lumped" "ellcaps 3 0.55 lumped square adaptive" "cavity 4.5 0.55 lumped"; do
  timeout 175 $PY expB.py run $cfg >> out/expB_runs_055b.txt 2>&1
done
echo queue8 done
