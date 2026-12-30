#!/bin/bash
# The basic run (config_plumebal3d.xml) with use_frozen_neighbours: every cell reads its neighbours from a copy of
# the state at the start of the time step instead of the arrays being changed (ASTIM-THREADS).
# 1000 steps (61 s), 61 levels (make, or ASTIM_BIN=...), no 3D files. 20 threads: with the switch the result does not
# depend on their number (1, 4, 12 threads byte-identical, 4 steps).
# Compared with output_plumebal3d-66, longitude-277 slice, every 100 steps: score_plumefrz.py.
# Criteria, set before the run (for a possible new default: stable, and the same plume):
#   1. exit 0, 1000 steps, no nan
#   2. at most 10 cells at a bound of the limiter, density change poleward of 52 deg >= -0.15, total density positive
#   3. not rougher: dust noise at most 10 % above the basic run
#   4. same plume: width at the ground and greatest width within 2 deg, top within 0.5 km, mean width squared and
#      hottest air within 5 %
#   5. mean vertical wind at the centre to 5 km within 1 m/s
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumefrz-66 ] && { echo "output_plumefrz-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=${THREADS:-20} "$B" x config_plumefrz.xml > run_plumefrz.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
