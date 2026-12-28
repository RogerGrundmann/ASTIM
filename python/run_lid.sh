#!/bin/bash
# Test of use_balanced_boundary (ASTIM-POLE-LOSS): Earth-sized planet, no impact, 2 x time step,
# 1500 steps = 182 s, with (lid1) and without (lid0) the switch, 12 threads each, side by side.
# Criteria for lid1 at 182 s, set before the runs (score_lid.py, from the restart files):
#   1. no cell at the limiter's bounds
#   2. lowest density change r >= -0.10 (-0.068 at the start)
#   3. zonal-mean r poleward of 60 deg drifts by at most 0.01 from its value at 36 s at every
#      height above the ground cell
#   4. rms vertical wind <= 0.1 m/s (the prescribed cells have 0.014)
# lid0 is the control and should lose density. 1 to 4 met -> long impact runs can be tried.
# ASTIM_BIN: another build of the same source, e.g. with -O2 (4 steps bit-identical).
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for n in lid0 lid1; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=12 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r lid0 & r lid1 & wait
python3 score_lid.py
