#!/bin/bash
# After queue2: whole program on three larger boards; ref16 of three small boards; exact-series analysis input.
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
while ! grep -q "QUEUE2 DONE" out/queue2.log 2>/dev/null; do sleep 5; done
./run_a.sh "cavity cavlow slots4" 2,4 300
./run_rail.sh "row3 lshape slotend" ref16 280
echo QUEUE3 DONE
