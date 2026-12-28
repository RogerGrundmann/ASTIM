#!/bin/bash
# use_expansion_cooling with use_thermal_pressure, weak pulses, no smoothing (ASTIM-HEAT).
# xa1: 2 % warmer air at normal density (xa1h: half the step). xb1: at normal pressure.
# xs1: compressed air (2 % denser, 0.8 % warmer); xs0: the same with the original sound force and
# no cooling. xc1: no pulse. Needs the outputs wb0 and wc0 of run_weak.sh. Criteria, set before the runs:
#   1. no cell at or within 0.01 of the limiter's bounds
#   2. xa1, 12.1 s: vertical wind above the pulse centre within 15 % (rms) of the separate
#      one-dimensional calculation (score_weak.py, with cooling)
#   3. xa1, 24.2 s: density fall and remaining warmth of the core within 10 % of that calculation
#      (2 % warmer air should end about 1.43 % thinner and 1.43 % warmer)
#   4. xb1: air at normal pressure stays at rest: fastest wind <= 10 % of wb0 at 6.1 s
#   5. xs1: vertical wind within 10 % (rms) of xs0 at 12.1 s: the normal speed of sound is back
#   6. xa1h: vertical wind within 10 % (rms) of xa1 at 12.1 s
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="xa1 xa1h xb1 xs1 xs0 xc1"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=4 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_cool.py
