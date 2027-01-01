#!/bin/bash
# Sequential driver of E3: one process at a time, each under 170 s (the script stops itself at 140 s and resumes).
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
for board in "$@"; do
  for try in $(seq 1 40); do
    timeout 180 /home/user/SPD-PI-Analyzer/.venv/bin/python e3_graded.py $board >> out/e3_$board.log 2>&1
    code=$?
    echo "$board try $try exit $code" >> out/e3_driver.log
    [ $code -eq 0 ] && break
  done
done
echo "done $@" >> out/e3_driver.log
