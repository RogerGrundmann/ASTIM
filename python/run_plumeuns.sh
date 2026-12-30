#!/bin/bash
# The basic run (config_plumebal3d.xml) with use_unsmoothed_dust_heat: dust, temperature and their stored rates
# left out of the smoothing every 10 steps; density and wind smoothed as before (ASTIM-SMOOTHING).
# 1000 steps (61 s), 61 levels (make, or ASTIM_BIN=...), no 3D files. 12 threads as the basic run: the results
# depend slightly on the number of threads (4 against 12: 0.16 C, 0.2 m/s after 4 steps).
# Compared with output_plumebal3d-66 and output_plumebals50-66, longitude-277 slice: score_plumeuns.py.
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan
#   2. usable: at most 10 cells of the slice at a bound of the limiter (density -0.5, temperature), density change
#      far from the impact (poleward of 52 deg) >= -0.15, total density positive
#   3. smooth enough: dust noise at most 0.28 (highest value of the run with smoothing every 50 steps), and the
#      hottest air grows by at most 5 % between two slices (nothing heats it after the start)
#   4. the widening after 30 s is gone: growth of the rms width squared from 30 to 61 s at most a quarter of the basic run
#   5. the overhang holds: at 61 s at least 3 deg wider than at the ground, above 1 km
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumeuns-66 ] && { echo "output_plumeuns-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_plumeuns.xml > run_plumeuns.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
