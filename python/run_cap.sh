#!/bin/bash
# Short test before the plume with buoyancy (ASTIM-BUOYANCY): the basic run (config_plumecom.xml) with the bound of the
# stored rates raised from 1 (5.4 m/s2 for the wind) to 1000, 100 steps (6 s), cap0 without, capb with buoyancy.
# Restart files every 25 steps. Score: score_cap.py, also against output_plumecom-66 at step 100.
# Criteria, set before the runs, for each run:
#   1. exit 0, 100 steps, no nan
#   2. at most 10 cells at a bound (temperature, r, wind, rates), at every restart file
#   3. density change poleward of 52 deg >= -0.15, total density positive (longitude-277 slice)
#   4. dust noise at step 100 at most 0.28 (basic run 0.238)
#   5. no runaway: the greatest stored rate of the wind at step 100 is not above that at step 50
# Reported, no limit: what the higher bound alone changes (cap0 against plumecom), what buoyancy adds (capb against cap0).
# The run to 61 s follows only if both runs meet all five.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for n in cap0 capb; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r cap0 & r capb & wait
python3 score_cap.py
