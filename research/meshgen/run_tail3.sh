#!/bin/bash
# Sequential: hole-boundary references for web14/holes, ring seeds on the fuzz boards, the 24-square board through E3.
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
timeout 175 $PY e9_modes.py webs web14 > out/e9_webs_web14.txt 2>&1; echo "e9 webs web14 exit $?" >> out/e3_driver.log
timeout 175 $PY e9_modes.py webs holes > out/e9_webs_holes.txt 2>&1; echo "e9 webs holes exit $?" >> out/e3_driver.log
timeout 170 $PY e4b_rings.py fuzz 60 0 > out/e4b_fuzz0.txt 2>&1; echo "e4b fuzz exit $?" >> out/e3_driver.log
for try in 1 2 3 4 5 6 7 8; do
  timeout 180 $PY e3_graded.py sq ref_corner u gc4 gc6n16 a fine 'tri$' trigc4 >> out/e3_sq.log 2>&1
  code=$?; echo "sq try $try exit $code" >> out/e3_driver.log
  [ $code -eq 0 ] && break
done
echo "done tail3" >> out/e3_driver.log
