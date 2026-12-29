#!/bin/bash
# The plume (config_plume60h30.xml: impact, top at 30 km) with the corrected background of run_rgaplid.sh:
# use_coriolis_derivatives, use_coriolis_start_rates, use_vertical_balance, use_balanced_boundary.
# 500 steps (30 s), 12 threads, 61 levels (make, or ASTIM_BIN=...). Question: does the plume keep its shape?
# Compared with output_plume60h30-66 at step 500 by score_plumebal.py. Criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. dust reach within 1 deg, dust top within 0.5 km, reach at 1 / 3 / 5 / 7 km height within 2 deg, hottest air within 5 %,
#      mean vertical wind at the centre within 1 m/s
#   3. density change farther than 67 deg from the impact not below -0.115
# Reported without a limit: the gap (score_gap.py).
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumebal-66 ] && { echo "output_plumebal-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_plumebal.xml > run_plumebal.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
