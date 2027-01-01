#!/bin/bash
# After E3: the L board (trimmed E3), the shipped modes on all boards (E9), locally fine references (E9 local).
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
./run_e3b.sh L
for try in $(seq 1 12); do
  timeout 180 $PY e9_modes.py modes plate L slot neck web14 web30 field holes > out/e9_modes.txt 2>&1
  code=$?; echo "e9 modes try $try exit $code" >> out/e3_driver.log
  [ $code -eq 0 ] && break
done
timeout 175 $PY e9_modes.py local plate > out/e9_local_plate.txt 2>&1; echo "e9 local plate exit $?" >> out/e3_driver.log
timeout 175 $PY e9_modes.py local holes > out/e9_local_holes.txt 2>&1; echo "e9 local holes exit $?" >> out/e3_driver.log
echo "done tail" >> out/e3_driver.log
