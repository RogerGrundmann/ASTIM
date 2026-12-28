#!/bin/bash
# The fireball tests again with the top at 60 km (ASTIM-HEAT). Needs a program built with 121 levels:
#   make clean && make LEVELS=121, or ASTIM_BIN=... for a separate copy.
#   ./run_high.sh start  hi0, two steps, and the comparison with the 20 km model (output_st0-66)
#   ./run_high.sh 30s    hi1, hi1h, hic (control without pulse) as st1, st1h, stc of run_top.sh
#   ./run_high.sh 10min  hi10 as top10, restart file every 61 s, no 3D output
# Reference: the separate calculations with the top at 60 km (score_buoy.py, calc_inflow.py ref60).
# Criteria, set before the runs:
#  Start: S. after one step t, r, u, v, w, c equal the 20 km model bit by bit from 0 to 15 km
#  30 s:  those of run_fire.sh, unchanged; the air mass limit (0.01 %) now counts all 60 km
#  The separate calculation: sideways wind at every time changed by at most
#   A. 10 % (rms) with half the cell height (high60) or half the cell width (fine60)
#   B. 15 % with the top at 80 km (ref80);  C. wide60 equals the single column at 30 s within 5 %
#  10 min, at 121, 242, 364, 485 and 606 s; against ref60 within 6 cells of the impact, 0.5 to 19.5 km:
#   1. all 5000 steps, no cell repaired
#   2. sideways wind, pressure and temperature change within 25 % (rms), highest sideways wind within 25 %
#   3. air above the impact (0 to 20 km) within 0.10 of the start amount
#   4. hottest air within 15 % of the calculated temperature excess
#   5. total dust falls by at most 0.1 % and grows by at most 0.001 %, mean height within 10 %
#   6. more than 25 deg away: rms vertical wind <= 0.1 m/s at every height, r >= -0.10
#   7. more than 15 deg away: air mass changes by at most 0.01 %
#   8. temperature noise from cell to cell at most 0.05 above the calculation's
# Reported without a limit: air lost through the top, state at 60 km, the same against cell60.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
case "$1" in start) R=hi0;; 30s) R="hi1 hi1h hic";; 10min) R=hi10;; *) echo "start, 30s or 10min"; exit 1;; esac
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T
case "$1" in
start) r hi0 22; python3 score_high.py start;;
30s)   r hi1 8 & r hi1h 7 & r hic 7 & wait; RUN=hi CTRL=hic TOPKM=60 python3 score_fire.py;;
10min) r hi10 22; python3 score_high.py;;
esac
