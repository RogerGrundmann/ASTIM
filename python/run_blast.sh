#!/bin/bash
# Impact pulse whose temperature belongs to its density (pulse_type 3, strength 0.85: density x4.7,
# pressure x8.6, about 250 C at 2 km), 30 s (ASTIM-HEAT).
# ki0: new force and cooling, no smoothing; ki0h: half the step, 12.1 s; ki50: smoothing every 6.1 s;
# ko0: original force, no cooling, no smoothing (comparison only).
# Reference: separate one-dimensional shock calculation (score_blast.py). In 30 s sound covers 10 km,
# a tenth of a cell sideways, so each column stands for itself.
# Criteria, set before the runs, for ki0 and ki50 (the test passes if one of them meets all):
#   1. no cell at or within 0.01 of the limiter's bounds up to 30.3 s
#   2. centre column at 12.1 and 30.3 s: pressure excess and vertical wind within 25 % (rms)
#   3. highest pressure excess in that column within 25 % at 12.1 and 30.3 s
#   4. sideways cell-to-cell noise of density and vertical wind at most 0.05 above the calculation's
#   5. more than 25 deg away: rms vertical wind <= 0.1 m/s
#   6. ki0h against ki0 at 12.1 s: vertical wind near the impact within 10 % (rms)
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="ki0 ki0h ki50 ko0"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=6 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_blast.py
