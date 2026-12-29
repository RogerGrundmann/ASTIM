#!/bin/bash
# Test of use_coriolis_start_rates (ASTIM-RGAP): 500 steps, 12 threads, no impact, otherwise as
# run_rgapcor.sh (with use_coriolis_derivatives), without 3D files. Needs a program with 41 levels
# (make clean && make LEVELS=41), or ASTIM_BIN=... for a separate copy.
# Reference run rgapcor, score_gap.py at step 500: gap 0.063, r min -0.070.
# Criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. r min in the slice at step 500 not below -0.077 (10 % deeper than the reference)
#   3. gap at step 500: <= 0.031 (half the reference) -> main cause of the rest
#                       <= 0.047 (25 % less)          -> contributes
#                       above 0.047                   -> does not explain it, reported as a miss
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_rgapstart-66 ] && { echo "output_rgapstart-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_rgapstart.xml > run_rgapstart.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
