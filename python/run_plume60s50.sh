#!/bin/bash
# How much of the plume's shape is smoothing: the basic run (config_fixsign.xml) from the start to 60 s,
# smoothing every 50 steps instead of every 10. 41 levels, 12 threads as the basic run.
# Compared with output_fixsign-66 (to 30 s) and output_plume60-66 (to 60 s), longitude-277 slice.
# Slices every 100 steps instead of 20 to save time; the calculation is not affected.
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan
#   2. usable: at most 10 cells of the slice where r or T sits at a bound of the limiter, r min far from
#      the impact (poleward of 52 deg) >= -0.15, total density positive
#   3. the shape holds if the greatest dust width at 61 s is at least 3 deg more than at the ground and
#      lies above 1 km; otherwise the overhang is an effect of the smoothing
#   4. smoothing share of the widening 30 to 61 s: 1 - (growth of the rms width squared here / basic run)
#      * correction for the 10 passes left; the estimate from one run was 3/4
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plume60s50-66 ] && { echo "output_plume60s50-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_plume60s50.xml > run_plume60s50.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
