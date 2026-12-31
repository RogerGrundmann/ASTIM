#!/bin/bash
# Does use_buoyancy in the wave solver push a weak warm bubble with the right strength (ASTIM-BUOYANCY)?
# Air up to 2 % warmer around 2 km height, r unchanged (r acts as the pressure in this solver: pulse_type 1), at the
# impact point, Earth-sized grid: hundreds of km wide, so one column can be compared with a one-dimensional calculation.
# wbb: bubble; wbc: no bubble; wbn: bubble without buoyancy; wbs, wbt: wbb, wbc with smoothing (every 5 steps of double
# length = the cadence of the basic run). 12.1 s, 61 levels. Always bubble run minus run without bubble.
# References (score_bubble.py), separate codes, 50 m cells:
#   A the equations of the wave solver in one column            -> is the switch programmed correctly?
#   B a true gas with gravity, thinning air and cooling (score_buoy.py) -> is the lift as strong as in reality?
# Criteria, set before the runs:
#   1. exit 0, no nan, no cell at a bound of the limiter in wbb
#   2. vertical wind of the centre column within 10 % (rms) of A at 6.1 and 12.1 s
#   3. change of r in the centre column within 15 % (rms) of A at 6.1 and 12.1 s
#   4. without buoyancy (wbn) the fastest wind is at most 5 % of wbb's at 6.1 s
#   5. vertical wind of the centre column within 25 % (rms) of B at 6.1 and 12.1 s
# wbs is only reported: what the smoothing takes away.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
R="wbb wbc wbn wbs wbt"
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=${THREADS:-4} "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; for n in $R; do r $n & done; wait
python3 score_bubble.py
