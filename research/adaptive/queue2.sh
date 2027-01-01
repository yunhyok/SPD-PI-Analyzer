#!/bin/bash
# After queue1: mesh-placement noise, then the larger boards, most important first. One process at a time.
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
while ! grep -q "QUEUE1 DONE" out/queue1.log 2>/dev/null; do sleep 5; done
for b in corner row3 slotend lshape twolayer field2; do
  timeout 170 /home/user/SPD-PI-Analyzer/.venv/bin/python exp_noise.py $b 1,0.5,0.25 >> out/noise.txt 2>&1; echo "noise $b exit $?"
done
MID="cavity cavlow slots4 vias200"
./run_rail.sh "$MID" ref2,cur 170
./run_rail.sh "$MID" ref4 280
./run_rail.sh "$MID" u_scale,p_top,p_peaks 170
./run_rail.sh "$MID" i_bet,i_local,m_l00 170
./run_rail.sh "cav3 big8" ref2,cur 280
./run_rail.sh "cav3 big8" ref4 290
./run_rail.sh "cav3 big8" u_scale,p_peaks 280
./run_rail.sh "cav3 big8" i_bet,m_l00 280
./run_rail.sh "$MID" p_log12,i_vol,i_zz,m_s30 170
echo QUEUE2 DONE
