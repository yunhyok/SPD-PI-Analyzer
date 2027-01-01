#!/bin/bash
# E10: graded rings at the marked re-entrant corners, all boards, one process at a time.
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
for try in $(seq 1 14); do
  timeout 180 /home/user/SPD-PI-Analyzer/.venv/bin/python e10_marked.py neck field slot L sq plate web14 holes >> out/e10.log 2>&1
  code=$?; echo "e10 try $try exit $code" >> out/e3_driver.log
  [ $code -eq 0 ] && break
done
echo "done tail4" >> out/e3_driver.log
