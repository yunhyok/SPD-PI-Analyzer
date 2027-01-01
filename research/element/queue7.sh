#!/bin/bash
cd /tmp/claude-0/s/861341289722/scratchpad/research/element
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while pgrep -f "queue[1-6].sh" > /dev/null; do sleep 5; done
( time timeout 175 $PY expF.py 36 12 ) > out/expF.txt 2>&1
( time timeout 175 $PY expA.py square 36 fr4 1 "0.55 lumped" ) > out/expA_square_36_fr4_1_0.55lumped.txt 2>&1
( time timeout 175 $PY expA.py square 20 fr4 1 "0.55 lumped,0.575 lumped" ) > out/expA_square_20_fr4_1_0.55+0.575.txt 2>&1
( time timeout 175 $PY expA.py square 12 fr4 1 "0.55 lumped,0.575 lumped" ) > out/expA_square_12_fr4_1_0.55+0.575.txt 2>&1
( time timeout 175 $PY expA.py square 36 low 1 "0.55 lumped" ) > out/expA_square_36_low_1_0.55lumped.txt 2>&1
( time timeout 175 $PY expA.py square 12 low 1 "0.55 lumped,0.575 lumped" ) > out/expA_square_12_low_1_0.55+0.575.txt 2>&1
for cfg in "cavity 1 0.55 lumped" "cavity 3 0.55 lumped" "cavity 1 0.55 lumped square adaptive" "cavlow 1 0.55 lumped" "cavlow 3 0.55 lumped" "ell 1 0.55 lumped square adaptive" "ell 3 0.55 lumped square adaptive" "ell 1 0.55 lumped" "ellcaps 1 0.55 lumped square adaptive"; do
  timeout 175 $PY expB.py run $cfg >> out/expB_runs_055.txt 2>&1
done
for board in cavity cavlow ell ellcaps; do timeout 120 $PY expB.py table $board > out/expB_${board}_table.txt 2>&1; done
$PY tableA.py > out/tableA.txt 2>&1
echo queue7 done
