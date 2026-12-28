#!/bin/bash
# Test of use_full_density_rate (ASTIM-RGAP): 500 steps, 12 threads, no impact, otherwise as run_sign.sh.
# Reference: output_sign-66 of 2026-12-27 (deleted; scores of score_gap.py kept here):
#   gap   0.025 / 0.042 / 0.064 / 0.063 / 0.067 / 0.077 at steps 20 / 100 / 200 / 300 / 400 / 500
#   r min -0.104 / -0.096 / -0.081 / -0.072 / -0.076 / -0.066
# Criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. r min in the slice at step 500 not below -0.073 (10 % deeper than the reference)
#   3. gap at step 500: <= 0.039 (half the reference) -> main cause of the rest
#                       <= 0.058 (25 % less)          -> contributes
#                       above 0.058                   -> does not explain it, reported as a miss
# This switch only changes the start, so the gap at steps 20 and 100 is reported as well.
cd "$(dirname "$0")" || exit 1
[ -e output_rgaprate-66 ] && { echo "output_rgaprate-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_rgaprate.xml > run_rgaprate.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
