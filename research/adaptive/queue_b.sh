#!/bin/bash
# Second session (after the container restart): what queue1..3 had not reached. One process at a time; every step is cached
# by exp_rail.py (an existing out/r_<board>_<key>.npz is not recomputed).
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
SMALL="corner row3 lshape slotend neck2 field2 staple twolayer gpair lowz"
MID="cavity cavlow slots4 vias200"
./run_rail.sh "$MID" ref2,cur 170
./run_rail.sh "$MID" ref4 170
for b in cavity cavlow; do timeout 120 $PY cavity_exact.py $b >> out/exact.txt 2>&1; echo "exact $b exit $?"; done
./run_rail.sh "$SMALL" i_local,i_bet,i_trans,i_uni,u_scale,i_vol,i_zz 170
./run_rail.sh "$SMALL" m_s30,m_s70,m_s90,m_l00,m_l10,m_l40,m_s30l00,m_s70l00,m_s90l00,m_s50l05 170
echo STAGE1 DONE
for b in corner row3 slotend lshape twolayer field2; do
  timeout 170 $PY exp_noise.py $b 1,0.5,0.25 >> out/noise.txt 2>&1; echo "noise $b exit $?"
done
./run_rail.sh "$MID" u_scale,p_top,p_peaks,i_bet,i_local,m_l00 170
./run_rail.sh "$MID" ref8 170
echo STAGE2 DONE
./run_rail.sh "cav3 big8" ref2,cur 170
./run_rail.sh "cav3 big8" ref4 170
./run_rail.sh "cav3 big8" u_scale,p_peaks,i_bet,m_l00 170
timeout 60 $PY cavity_exact.py cav3 >> out/exact.txt 2>&1; echo "exact cav3 exit $?"
./run_rail.sh "$MID" p_log12,p_three,i_vol,i_zz,m_s30,m_s70,m_l40 170
echo STAGE3 DONE
./run_a.sh "cavity cavlow slots4" 2,4 170
echo QUEUEB DONE
