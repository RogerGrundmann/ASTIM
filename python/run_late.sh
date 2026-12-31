#!/bin/bash
# Buoyancy switched on after the blast (ASTIM-BUOYANCY). The bound of the stored rates (1 = 5.4 m/s2) cuts the blast of
# the impact down; with a high bound from the start the run is unstable (run_cap.sh). In the basic run the pressure
# forces fall below 5.4 m/s2 by step 500 (30 s). So: latep, lead-in to step 500 with bound 1 and no lift; then from the
# same state 100 steps with bound 20 (109 m/s2), lateb with lift, late0 without. Filter of order 4, as planned for 61 s.
# Criteria, set before the runs. If all are met, both runs are continued to step 1000.
#   0. latep at step 500: pressure force and stored wind rates below the bound 1, lift below the bound 20
#   1. exit 0, all steps, no nan
#   2. lateb and late0: at most 10 cells at a bound (temperature, r, wind, rates), every 25 steps
#   3. density change poleward of 52 deg >= -0.15, total density positive (longitude-277 slice, step 600)
#   4. dust noise of lateb at step 600 at most 1.25 times that of late0
#   5. no runaway: greatest stored wind rate of lateb at step 600 not above that at step 525
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1; F='[66Ma_Golonka.xyz]_ImpactSound_500.bin'
for n in latep late0 lateb; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
date +%T; r latep ${THREADS:-20} || exit 1
for n in late0 lateb; do mkdir output_$n-66 && ln "output_latep-66/$F" output_$n-66/ || exit 1; done
r late0 11 & r lateb 11 & wait
python3 score_late.py
