#!/bin/bash
# 500 steps from the start with use_isothermal_stratosphere and use_true_density on
# (commit bf93c88), 12 threads, output_fix-66. Compared with output-66 (24 Jul, settings unknown).
# Pass criteria, set before the run:
#   1. exit 0, 500 steps, no nan in the log or the slices
#   2. coldest air stays at or above -100 C at every written step
#   3. total density is positive in every cell of the longitude-277 slice at every written step
# Reported without a limit: hottest air, centre wind and dust reach against output-66.
cd "$(dirname "$0")" || exit 1
[ -e output_fix-66 ] && { echo "output_fix-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_fix.xml > run_fix.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
