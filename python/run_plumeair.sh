#!/bin/bash
# The basic run (config_plumecom.xml) with use_free_mountain_air: air cells beside one-cell-wide mountains are no longer
# held still (ASTIM-HELDAIR). 1000 steps (61 s), no lift, nothing else changed.
# Compared with output_plumecom-66 (longitude-277 slice, every 100 steps): score_plumefrz.py plumeair plumecom.
# Criteria, set before the run (can the switch become the default without changing the plume much?):
#   1. exit 0, 1000 steps, no nan
#   2. at most 10 cells at a bound of the limiter, density change poleward of 52 deg >= -0.15, total density positive
#   3. dust noise at most 10 % above the basic run
#   4. same plume: dust width at the ground and greatest width within 2 deg, top within 0.5 km, mean square width and
#      hottest air within 5 %
#   5. mean vertical wind at the centre up to 5 km within 1 m/s
# The slice runs through the cells concerned (13 N and 19 N, 277 E).
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumeair-66 ] && { echo "output_plumeair-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=${THREADS:-20} "$B" x config_plumeair.xml > run_plumeair.log 2>&1; rc=$?
date; echo "exit $rc"; [ $rc = 0 ] || exit $rc
python3 score_plumefrz.py plumeair plumecom
