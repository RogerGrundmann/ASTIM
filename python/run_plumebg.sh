#!/bin/bash
# Background of the plume run: run_plumebal.sh / run_plumebal60.sh (corrected background, top at 30 km) without
# the impact, 1000 steps (61 s) in one go, 12 threads, 61 levels (make, or ASTIM_BIN=...). Slices every 100 steps,
# no 3D files. Plume run minus this run = what the impact causes; u_pert also holds the wind over the terrain.
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan
#   2. slice at 83 W, vertical wind up to 12 km: before the pressure wave arrives (step 300) plume run minus this
#      run at 45-70 S and at 50-70 N is at most 0.1 m/s
#   3. lowest density change at step 1000 not below -0.115
# Waits for run_pw.sh, so that both use 12 threads alone.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumebg-66 ] && { echo "output_plumebg-66 exists, stopping"; exit 1; }
while pgrep -f 'run_pw\.sh' > /dev/null; do sleep 5; done
date; OMP_NUM_THREADS=12 "$B" x config_plumebg.xml > run_plumebg.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
