#!/bin/bash
# Control for run_fix.sh: same 500 steps, 12 threads, but use_impact = false. output_noimp-66.
# Question (ASTIM-RNEG): does total density turn negative without the impact?
# Reference output_fix-66 at step 500: 1.53 % of cells negative, minimum -0.061 kg/m3.
# Decision rule, set before the run, on the step-500 restart file, poleward of 52 deg:
#   negative cells >= 75 % of the reference count -> the background flow causes it
#   negative cells <= 25 %                        -> the impact causes it
#   in between                                    -> both contribute, no single cause claimed
cd "$(dirname "$0")" || exit 1
[ -e output_noimp-66 ] && { echo "output_noimp-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_noimp.xml > run_noimp.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
