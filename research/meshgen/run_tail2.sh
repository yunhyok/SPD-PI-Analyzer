#!/bin/bash
# The denser corner rings on the boards with re-entrant corners (keys gc4n*, gc6n*, gc8r*, gc12r*).
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
while ! grep -q "done tail" out/e3_driver.log; do sleep 5; done
for board in neck slot field; do
  for try in 1 2 3 4 5 6; do
    timeout 180 /home/user/SPD-PI-Analyzer/.venv/bin/python e3_graded.py $board gc4n gc6n gc8r gc12r >> out/e3_$board.log 2>&1
    code=$?; echo "$board rings try $try exit $code" >> out/e3_driver.log
    [ $code -eq 0 ] && break
  done
done
echo "done rings" >> out/e3_driver.log
