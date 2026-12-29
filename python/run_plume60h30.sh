#!/bin/bash
# The basic run (config_fixsign.xml) with the top at 30 instead of 20 km, from the start to 60 s, 12 threads.
# The rising air reaches 20 km between 42 and 49 s. Needs a program built with 61 levels:
#   make clean && make LEVELS=61, or ASTIM_BIN=... for a separate copy.
# Compared with output_fixsign-66 (to 30 s) and output_plume60-66 (to 60 s), score_plume60h30.py.
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan, r min far from the impact (poleward of 52 deg) >= -0.15
#   2. up to 42 s (step 700) equal to the 41-level run within 30 deg of the impact: dust reach within 1 deg,
#      dust top within 0.5 km, hottest air within 1 %, mean wind at the centre within 0.5 m/s
#   3. the new top is high enough: at 61 s no air within 30 deg rises faster than 0.5 m/s at 29.5 km
# Reported without a limit: the same differences at 48 to 61 s = effect of the 20 km top.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plume60h30-66 ] && { echo "output_plume60h30-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_plume60h30.xml > run_plume60h30.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
