#!/bin/bash
# First test of use_shock_solver (ShockSolver.h, ASTIM-HEAT): the impact pulse of run_blast.sh, 30 s.
# sh1: pulse (sh1h: half the step, 12.1 s); shc: no pulse; shx: weak compressed pulse (2 % warmer), 12.1 s.
# Reference: the one-dimensional shock calculation of score_blast.py, starting at rest like this solver.
# Criteria, set before the runs (1 to 7 with the limits of run_blast.sh and run_blast2.sh):
#   1. no cell at or within 0.01 of the wave solver's bounds, none repaired
#   2. centre column at 12.1 and 30.3 s: pressure excess and vertical wind within 25 % (rms)
#   3. highest pressure excess there within 25 % at 12.1 and 30.3 s
#   4. sideways cell-to-cell noise of density and vertical wind at most 0.05 above the calculation's
#   5. more than 25 deg away: rms vertical wind <= 0.1 m/s
#   6. sh1h against sh1 at 12.1 s: vertical wind near the impact within 10 % (rms)
#   7. shc: rms vertical wind <= 0.1 m/s, r >= -0.10 up to 30.3 s
#   8. shx: weak pulse at 12.1 s: vertical wind within 15 % (rms)
#   9. mass: the pulse's extra mass changes by at most 1 % up to 30.3 s
# In one dimension a simpler solver on 500 m cells is off by 28 / 25 / 26 % at 12 s, so 2 and 3 may be missed narrowly.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="sh1 sh1h shc shx"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=6 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_shock.py
