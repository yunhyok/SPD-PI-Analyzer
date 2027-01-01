#!/bin/bash
# All reference runs, one process at a time, in blocks of 46 frequencies (each well under 3 minutes).
# usage: run_all_reference.sh "TAG H NTHETA" CASE...
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
cd "$(dirname "$0")"
read tag h ring <<< "$1"; shift
for c in "$@"; do
  for first in 0 46 92 138; do
    last=$((first + 46)); [ $last -gt 181 ] && last=181; [ $first -eq 138 ] && last=181
    timeout 900 $PY run_reference.py $c $h $ring mixed coupled $tag $first $last || echo "FAILED $tag $c $first"
  done
  $PY merge.py $tag $c
done
