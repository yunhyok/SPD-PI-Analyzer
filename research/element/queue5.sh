#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f "queue1.sh|queue2.sh|queue3.sh|queue4.sh" > /dev/null; do sleep 5; done
( time ALPHAS=0.65,0.625,0.6,0.575,0.55,0.525,0.5,0.45 timeout 175 $PY expD.py 36 12 ) > out/expD_alpha_scan.txt 2>&1
echo queue5 done
