#!/bin/bash
# Sequential driver: one process at a time, each under 170 s; the script resumes from its pickle.
R=/tmp/claude-0/s/861341289722/scratchpad/research/meshgen
cd $R
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$R/debs/x/usr/lib/x86_64-linux-gnu
for board in "$@"; do
  for gen in ref_tri_b ref_current_b ref_tri ref_current a_ b_ c_odt c_lloyd c_hex d_tri_q30 d_tri_q20 e_gmsh6 e_gmsh5; do
    for try in 1 2 3; do
      timeout 170 /home/user/SPD-PI-Analyzer/.venv/bin/python e2_pipeline.py $board $gen >> out/e2_$board.log 2>&1
      code=$?
      [ $code -ne 124 ] && break
    done
    echo "$board $gen exit $code" >> out/e2_driver.log
  done
done
echo "done $@" >> out/e2_driver.log
