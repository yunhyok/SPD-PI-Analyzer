#!/bin/bash
# Sequential driver of the short experiments: one process at a time, each under 170 s.
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
run() { out=$1; shift; timeout 170 $PY "$@" > out/$out 2>&1; echo "$out exit $?" >> out/misc_driver.log; }
run q1b_passes.txt q1b_more.py passes
run q1b_big3.txt q1b_more.py big 3e9
run q1b_big6.txt q1b_more.py big 6e9
run e6_circles.txt e6_circles.py
run e5_bigplate.txt e5_bigplate.py profile
run e4_cases.txt e4_robust.py
run e4_fuzz0.txt e4_robust.py fuzz 60 0
run e4_fuzz1.txt e4_robust.py fuzz 60 1
echo "done misc" >> out/misc_driver.log
