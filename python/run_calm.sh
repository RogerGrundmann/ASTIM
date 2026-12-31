#!/bin/bash
# Does use_buoyancy leave the balanced start state of the basic run undisturbed (ASTIM-BUOYANCY)?
# The basic run (config_plumefrz.xml) without impact, 1000 steps (61 s), 61 levels: calm0 without, calmb with buoyancy.
# With the switch the smoothing and the boundary conditions act on the deviation from the start temperature, so
# calmb - calm0 contains that too. Restart files at 250, 500, 750, 1000 steps. Score: score_calm.py.
# Criteria, set before the runs (air cells, levels 1 to 59, without the pole rows):
#   1. exit 0, 1000 steps, no nan
#   2. calmb - calm0, vertical wind: rms at most 0.1 m/s, greatest at most 1 m/s, at every restart file
#   3. calmb - calm0, horizontal wind: rms at most 0.1 m/s
#   4. no runaway: rms of the vertical wind difference grows from 30 to 61 s at most twice as much as from 0 to 30 s
#   5. lowest density change of calmb at most 0.01 below that of calm0
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for x in calm0 calmb; do [ -e output_$x-66 ] && { echo "output_$x-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
date +%T; r calm0 & a=$!; r calmb & b=$!; wait $a; ra=$?; wait $b; rb=$?
[ $ra = 0 ] && [ $rb = 0 ] && python3 score_calm.py
