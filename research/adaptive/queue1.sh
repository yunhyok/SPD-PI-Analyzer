#!/bin/bash
# Rail-level runs of the small boards, after the whole-program batch has ended. One process at a time.
cd /tmp/claude-0/s/861341289722/scratchpad/research/adaptive
while kill -0 21547 2>/dev/null; do sleep 5; done
SMALL="corner row3 lshape slotend neck2 field2 staple twolayer gpair lowz"
./run_rail.sh "$SMALL" ref2,ref4,ref8,cur
./run_rail.sh "$SMALL" p_top,p_toplow,p_three,p_log12,p_low,p_peaks,p_peaks12
./run_rail.sh "$SMALL" i_vol,i_zz,i_local,i_bet,i_trans,i_uni,u_scale
./run_rail.sh "$SMALL" m_s30,m_s70,m_s90,m_l00,m_l10,m_l40,m_s30l00,m_s70l00,m_s90l00,m_s50l05
echo QUEUE1 DONE
