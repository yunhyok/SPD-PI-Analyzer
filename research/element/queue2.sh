#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f queue1.sh > /dev/null; do sleep 5; done
( time timeout 175 $PY expC.py 4 ) > out/expC_part4.txt 2>&1
( time P2ONLY=1 timeout 175 $PY expC.py 2 36 ) > out/expC_part2_n36_p2.txt 2>&1
( time timeout 175 $PY expE.py 250 180 10 ) > out/expE_250x180_10GHz.txt 2>&1
( time timeout 175 $PY expE.py 200 150 6 ) > out/expE_200x150_6GHz.txt 2>&1
( time timeout 175 $PY expE.py 420 300 6 ) > out/expE_420x300_6GHz.txt 2>&1
( time timeout 175 $PY expE.py 250 180 10 low ) > out/expE_250x180_10GHz_low.txt 2>&1
echo queue2 done
