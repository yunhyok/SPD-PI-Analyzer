#!/bin/bash
# Takes over from queue_b.sh after its stage 1 (that queue is then stopped; it is this agent's own process):
# the rest in order of importance. One process at a time.
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/user/SPD-PI-Analyzer/.venv/bin/python
while ! grep -q "STAGE1 DONE" out/queueb.log; do sleep 2; done
Q=$(pgrep -f "^/bin/bash ./queue_b.sh")
if [ -n "$Q" ]; then
  KIDS=$(pgrep -P $Q)
  kill $Q; for k in $KIDS; do kill $k; done
  echo "queue_b $Q stopped after stage 1 (children: $KIDS)"
fi
sleep 2
SMALL="corner row3 lshape slotend neck2 field2 staple twolayer gpair lowz"
MID="cavity cavlow slots4 vias200"
./run_rail.sh "$SMALL" g_071,g_050 120
echo STAGE2G DONE
./run_rail.sh "$MID" u_scale,i_uni,g_071,i_local,i_bet,p_top,p_peaks,m_l40,m_s90,m_l00,p_three 170
echo STAGE2A DONE
for b in corner slotend twolayer cavity; do
  timeout 170 $PY exp_noise.py $b 1,0.5 >> out/noise.txt 2>&1; echo "noise $b exit $?"
done
echo STAGE2B DONE
./run_rail.sh "cav3 big8" ref2,cur 170
timeout 60 $PY cavity_exact.py cav3 >> out/exact.txt 2>&1; echo "exact cav3 exit $?"
./run_rail.sh "cav3 big8" u_scale,g_071,i_local,i_bet,p_peaks,m_l40 170
./run_rail.sh "cav3 big8" ref4 170
./run_rail.sh "slots4 vias200" ref8 170
echo STAGE3 DONE
./run_a.sh "cavity slots4 cavlow" 2,4 170
echo QUEUED DONE
