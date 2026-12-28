#!/bin/bash
# Dust in the finite-volume solver (ASTIM-HEAT): the blast of run_buoy.sh with moving dust, 30 s.
# sd1: 250 steps; sd1h: half the step, 12.1 s; sd0: two steps, for the start amount. Needs output_sb1-66.
# Reference: in one column dust stays with its air, so its place follows from the air mass below it
# in the separate calculation with gravity (score_dust.py).
# Criteria, set before the runs:
#   1. total dust changes by at most 0.1 % from the first step to 30.3 s
#   2. centre column at 12.1 and 30.3 s: concentration within 25 % (rms) of the reference
#   3. mean height of the dust there within 10 % of the reference at 12.1 and 30.3 s
#   4. no negative dust; dust per air mass nowhere more than 0.1 % above its start maximum
#   5. sideways the dust cloud widens by at most 0.1 cells^2 (one old smoothing pass: 0.25)
#   6. the air is not affected: t, r, u, v, w of sd1 equal sb1 bit by bit at 30.3 s
#   7. sd1h: dust near the impact within 10 % (rms) of sd1 at 12.1 s
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="sd1 sd1h sd0"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r sd1 11 & r sd1h 9 & r sd0 4 & wait
python3 score_dust.py
