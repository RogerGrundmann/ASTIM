#!/bin/bash
# use_buoyancy in the finite-volume solver (ASTIM-HEAT).
# sb1: impact pulse of run_blast.sh, 30 s (sb1h: half the step, 12.1 s); sbc: no pulse;
# sbw: air 2 % warmer at normal pressure, 12.1 s; swn: the same without buoyancy.
# Reference: one column with true density and gravity, 50 m cells, separate code (score_buoy.py).
# Criteria, set before the runs:
#   1. no cell repaired
#   2. sb1, centre column at 12.1 and 30.3 s: pressure excess (relative to the background) and
#      vertical wind within 25 % (rms), highest pressure excess within 25 %
#   3. sbw at 6.1 and 12.1 s: vertical wind above the pulse centre within 25 % (rms) of the calculation
#   4. swn: without buoyancy the same warm air stays: fastest wind <= 10 % of sbw's at 6.1 s
#   5. sbc: rms vertical wind <= 0.1 m/s, r >= -0.10 up to 30.3 s
#   6. sb1: rms vertical wind more than 25 deg away <= 0.1 m/s; sb1h within 10 % (rms) of sb1
#   7. true mass of the pulse changes by at most 1 % between 6.1 and 30.3 s
# A warm layer hundreds of km wide cannot rise like a narrow plume in seconds: it lifts the column
# above it and starts to swing. That swing is what 3 measures.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="sb1 sb1h sbc sbw swn"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=5 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_buoy.py
