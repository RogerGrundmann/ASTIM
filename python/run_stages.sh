#!/bin/bash
# The warm bubble of run_bubble.sh with use_common_stages: all cells go through the four Runge-Kutta stages together
# instead of each cell on its own against neighbours held at the start of the step (ASTIM-STEPBRAKE).
# wbby, wbcy, wbny: as wbb, wbc, wbn; wbbyh, wbcyh: half the time step. 12.1 s.
# Criteria, set before the runs: the five of run_bubble.sh, unchanged, and
#   6. no braking by the step: the slope of the wind against calculation A changes by at most 0.02 with half the step
# Expected to be missed again: 3 (r), because the ground keeps its start value of r, which is not changed here.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="wbby wbcy wbny wbbyh wbcyh"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r wbby 3 & r wbcy 3 & r wbny 3 & r wbbyh 7 & r wbcyh 7 & wait
python3 score_bubble.py y; echo "=== half the time step"; python3 score_bubble.py y half
