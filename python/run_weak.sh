#!/bin/bash
# use_thermal_pressure with a weak pulse, 2 % warmer (about 6 C) at 2 km, no shock (ASTIM-HEAT).
# No smoothing. wa: warm air at normal density, wb: at normal pressure, wc: no pulse; 1/0 = new/old
# force, h = half the step. Every score is the run minus its control wc. Criteria, set before the runs:
#   1. no cell at or within 0.01 of the limiter's bounds
#   2. wa1, 12.1 s: vertical wind above the pulse centre within 15 % (rms) of a separate
#      one-dimensional calculation (score_weak.py)
#   3. wa1, 24.2 s: density fall in the warm core within 10 % of the same calculation
#   4. wa0: old force ignores the warm air: fastest vertical wind <= 10 % of wa1 at 12.1 s
#   5. wb1: new force leaves air at normal pressure alone: fastest wind <= 10 % of wb0 at 6.1 s
#   6. wa1h: vertical wind within 10 % (rms) of wa1 at 12.1 s
#   7. wa1, 3.0 s: stored wind rates of all three directions within 10 % (rms) of the force
#      computed from the density and temperature fields
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="wa1 wa1h wa0 wb1 wb0 wc1 wc0"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=3 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_weak.py
