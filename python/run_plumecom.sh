#!/bin/bash
# The basic run (config_plumefrz.xml) with use_common_stages: all cells go through the four Runge-Kutta stages
# together, without the braking by the time step (ASTIM-STEPBRAKE). 1000 steps (61 s), 61 levels.
# Compared with output_plumefrz-66 (longitude-277 slice, every 100 steps): score_plumefrz.py plumecom plumefrz.
# Criteria, set before the run (is it stable enough for a new default?):
#   1. exit 0, 1000 steps, no nan
#   2. at most 10 cells at a bound of the limiter, density change poleward of 52 deg >= -0.15, total density positive
#   3. not rougher: dust noise at most 10 % above the basic run
# Lines 4 and 5 of the score (same plume, same centre wind) are no criteria here: without the brake the plume may
# differ. They are reported, also against output_plumebal3d-66 (original scheme), which hardly has the brake.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumecom-66 ] && { echo "output_plumecom-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=${THREADS:-20} "$B" x config_plumecom.xml > run_plumecom.log 2>&1; rc=$?
date; echo "exit $rc"; [ $rc = 0 ] || exit $rc
echo "=== against the basic run"; python3 score_plumefrz.py plumecom plumefrz
echo "=== against the original scheme"; python3 score_plumefrz.py plumecom plumebal3d
