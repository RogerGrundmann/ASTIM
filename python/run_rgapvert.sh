#!/bin/bash
# Test of the vertical force as the cause of ASTIM-RGAP: run_rgapstart.sh with use_vertical_balance.
# 500 steps, 12 threads, no impact, 41 levels (make clean && make LEVELS=41, or ASTIM_BIN=...).
# Idea: a steady vertical force pushes the air, the cell relaxation holds it back, and the stored
# density rate counts only the push. Without the force the gap should fall.
# Reference run rgapstart, score_gap.py at step 500: gap 0.061, r min -0.071.
# Criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. r min in the slice at step 500 not below -0.115 (10 % deeper than the start state, -0.104 at step 20:
#      the balanced start density is now held instead of fading)
#   3. gap at step 500: <= 0.031 -> main cause;  <= 0.047 -> contributes;  above -> reported as a miss
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_rgapvert-66 ] && { echo "output_rgapvert-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_rgapvert.xml > run_rgapvert.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
