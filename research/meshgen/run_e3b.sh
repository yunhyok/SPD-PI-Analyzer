#!/bin/bash
# E3 for the boards with re-entrant corners and the plate: the slow quality passes (q*) and the generators that
# break inside the adaptive loop on web14 and holes (tri_adaptive) are left out.
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
for board in "$@"; do
  for try in $(seq 1 40); do
    timeout 180 /home/user/SPD-PI-Analyzer/.venv/bin/python e3_graded.py $board u gc gk trig 'tri$' tri20 a fine ref cdt25 odt5 >> out/e3_$board.log 2>&1
    code=$?
    echo "$board try $try exit $code (trimmed)" >> out/e3_driver.log
    [ $code -eq 0 ] && break
  done
done
echo "done trimmed $@" >> out/e3_driver.log
