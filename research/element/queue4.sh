#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f "queue1.sh|queue2.sh|queue3.sh" > /dev/null; do sleep 5; done
( time P2ONLY=1 timeout 175 $PY expC.py 2 36 ) > out/expC_part2_n36_p2.txt 2>&1
( time timeout 175 $PY profile_blend.py 1 ) > out/profile_blend_x1.txt 2>&1
echo queue4 done
