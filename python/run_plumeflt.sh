#!/bin/bash
# The basic run (config_plumefrz.xml) with dust_heat_filter_order 4 and 6: dust, temperature and their rates smoothed
# every 10 steps with a filter that damps ripples but does not widen the plume (ASTIM-SMOOTHING).
# usage: run_plumeflt.sh ORDER      1000 steps (61 s), 61 levels (make, or ASTIM_BIN=...), no 3D files, THREADS (11)
# Compared with output_plumefrz-66, longitude-277 slice, every 100 steps: score_plumeflt.py plumefltORDER.
# Criteria, set before the runs, as in run_plumeuns.sh:
#   1. exit 0, 1000 steps, no nan
#   2. at most 10 cells of the slice at a bound of the limiter, density change poleward of 52 deg >= -0.15,
#      total density positive
#   3. smooth enough: dust noise at most 0.28; hottest air and greatest dust grow by at most 5 % between two slices
#   4. the widening after 30 s is gone: growth of the rms width squared from 30 to 61 s at most a quarter of the basic run
#   5. the overhang holds: at 61 s at least 3 deg wider than at the ground, above 1 km
cd "$(dirname "$0")" || exit 1
R=plumeflt$1; [ -e "config_$R.xml" ] || { echo "usage: run_plumeflt.sh 4|6"; exit 1; }
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e "output_$R-66" ] && { echo "output_$R-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$R.xml > run_$R.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
