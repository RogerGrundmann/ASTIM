#!/bin/bash
# run_blast.sh repeated with use_momentum_rate (wind rates reset every 5 steps), same pulse (ASTIM-HEAT).
# kr0: no smoothing (kr0h: half the step, 12.1 s); kr50: smoothing every 6.1 s; krc: no pulse; krx: weak pulse.
# Criteria: 1 to 6 as in run_blast.sh, for kr0 and kr50 (passes if one of them meets 1 to 5, and 6 holds). Also:
#   7. krc: the background stays calm up to 30.3 s: rms vertical wind <= 0.1 m/s, r >= -0.10, no cell at bounds
#   8. krx: the weak pulse still matches the one-dimensional calculation at 12.1 s: wind within 15 % (rms)
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="kr0 kr0h kr50 krc krx"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=${2:-5} "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r kr0 & r kr0h & r kr50 & r krc 4 & r krx 4 & wait
python3 score_blast.py new
