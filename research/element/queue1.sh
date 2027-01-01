#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
./runB_ell.sh
( time timeout 175 $PY expD.py 36 20 12 ) > out/expD.txt 2>&1
# experiment A: the runs that the interrupted attempt had not reached (one mass per process at lambda/36)
( time timeout 175 $PY expA.py square 36 low 1 "consistent" ) > out/expA_square_36_low_1_consistent.txt 2>&1
( time timeout 175 $PY expA.py square 36 low 1 "5/8 lumped" ) > out/expA_square_36_low_1_5-8lumped.txt 2>&1
for m in "lumped" "consistent" "50/50" "5/8 lumped"; do
  tag=$(echo "$m" | tr -d ' ' | tr '/' '-')
  ( time timeout 175 $PY expA.py hex 36 low 1.0746 "$m" ) > out/expA_hex_36_low_1.0746_$tag.txt 2>&1
done
( time timeout 175 $PY expA.py square 8 low ) > out/expA_square_8_low_1.txt 2>&1
( time timeout 175 $PY expA.py hex 8 low 1.0746 ) > out/expA_hex_8_low_1.0746.txt 2>&1
( time timeout 175 $PY expA.py square 12 fr4 ) > out/expA_square_12_fr4_1.txt 2>&1
echo queue1 done
