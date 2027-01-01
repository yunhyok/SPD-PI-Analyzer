#!/bin/bash
# PI Analyzer v0.4.0 (unmodified copy in variant/) on every case and mesh mode, then the diagnostic
# copy variant_gnd0/ (GND sheet r and ell x 1e-6).  One process at a time; logs in out/.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
cd "$(dirname "$0")"
for c in a b c d e f g; do for m in uniform adaptive fine; do
  timeout 170 $PY run_program.py $c $m 2>&1 || echo "FAILED prog $c $m"
done; done > ../out/program_runs.txt
for c in a b c d e f g; do for m in uniform adaptive; do
  VARIANT=variant_gnd0 TAG=prog0 timeout 170 $PY run_program.py $c $m 2>&1 || echo "FAILED prog0 $c $m"
done; done > ../out/program0_runs.txt
