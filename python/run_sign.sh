#!/bin/bash
# Test of use_correct_pressure_sign (ASTIM-RSIGN): 500 steps, 12 threads, no impact, relaxation on.
# Compared with output_noimp-66 (same setup, original sign). Score: score_gap.py.
# Pass criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. the density change stops growing: r min in the slice at step 500 not below -0.116
#      (10 % deeper than -0.105 at step 20; original sign reached -0.226)
#   3. mismatch (gap) at step 500 <= 0.181, 25 % of the original 0.724
# 1 to 3 met -> the sign was the main cause of ASTIM-RNEG. 2 or 3 missed -> reported as a miss.
# Known and left as is: no Coriolis in the acceleration derivatives, start value of zr without
# the full inflow term. Both can leave a remaining mismatch.
cd "$(dirname "$0")" || exit 1
[ -e output_sign-66 ] && { echo "output_sign-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_sign.xml > run_sign.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
