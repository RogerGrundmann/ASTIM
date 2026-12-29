#!/bin/bash
# Test of the upper edge as the second source of ASTIM-RGAP: run_rgapvert.sh with use_balanced_boundary.
# 500 steps, 12 threads, no impact, 41 levels (make clean && make LEVELS=41, or ASTIM_BIN=...).
# Idea: bcRadius sets zero vertical gradient of the total density at the top, but the balanced start
# density has one there; the error moves down at the speed of sound. The switch applies the edge
# conditions to the deviation from the balanced density.
# Reference runs, score_gap.py at step 500: rgapstart gap 0.061, r min -0.071; rgapvert 0.114, -0.146.
# Criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. r min in the slice at step 500 not below -0.115 (10 % deeper than the start state, -0.104)
#   3. gap at step 500: <= 0.031 -> the two sources are the main cause;  <= 0.047 -> they contribute;
#      above -> reported as a miss
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_rgaplid-66 ] && { echo "output_rgaplid-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_rgaplid.xml > run_rgaplid.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
