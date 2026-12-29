#!/bin/bash
# run_plumebal.sh (plume with the corrected background) continued from 30 to 60 s: steps 501 to 1000,
# 12 threads, 61 levels (make, or ASTIM_BIN=...). Starts from the restart file of output_plumebal-66,
# which is only linked, never written. The 3D file is written at step 1000.
# Compared with output_plume60h30-66 at step 1000: score_plumebal.py plumebal60 1000. Criteria, set before the run:
#   1. exit 0, step 1000 reached, no nan
#   2. no jump at the restart: in the slice at 83 W the hottest air changes from step 500 to 520 by no more
#      than twice a fifth of its change from 400 to 500
#   3. dust reach within 1 deg, dust top within 0.5 km, reach at 1 / 3 / 5 / 7 km height within 2 deg,
#      overhang on the north side within 2 deg, hottest air within 5 %, mean vertical wind at the centre
#      within 1 m/s, density change farther than 67 deg from the impact not below -0.115
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumebal60-66 ] && { echo "output_plumebal60-66 exists, stopping"; exit 1; }
F='[66Ma_Golonka.xyz]_ImpactSound_500.bin'
[ -e "output_plumebal-66/$F" ] || { echo "restart file missing"; exit 1; }
mkdir output_plumebal60-66 && ln -s "../output_plumebal-66/$F" "output_plumebal60-66/$F" || exit 1
date; OMP_NUM_THREADS=12 "$B" x config_plumebal60.xml > run_plumebal60.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
