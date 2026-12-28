#!/bin/bash
# Fireball: air of 2000 C at normal density 2 km above the ground (pressure about x7.9), with buoyancy and
# dust, 30 s, finite-volume solver (ASTIM-HEAT). sf1: 250 steps; sf1h: half the step, 12.1 s; sf0: two steps,
# for the start amount of dust. Control without pulse: output_sbc-66 of run_buoy.sh.
# Reference: separate one-dimensional calculation with gravity (score_buoy.py, score_fire.py).
# Criteria, set before the runs, at 12.1 and 30.3 s in the column above the impact unless stated:
#   1. no cell repaired
#   2. pressure excess, vertical wind and temperature excess within 25 % (rms)
#   3. highest pressure excess within 25 %, hottest air within 15 % of the temperature excess
#   4. dust concentration within 25 % (rms), its mean height within 10 %
#   5. sideways cell-to-cell noise of density and vertical wind at most 0.05 above the calculation's
#   6. more than 25 deg away: rms vertical wind <= 0.1 m/s
#   7. air mass of the pulse region changes by at most 0.01 % of the column mass there, dust by at most 0.1 %
#   8. sf1h: vertical wind near the impact within 10 % (rms) of sf1 at 12.1 s
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="sf1 sf1h sf0"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r sf1 11 & r sf1h 9 & r sf0 4 & wait
python3 score_fire.py
