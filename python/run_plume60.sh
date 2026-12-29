#!/bin/bash
# The earlier plume (run_fixsign.sh, basic run) continued from 30 to 60 s: steps 501 to 1000, 12 threads.
# Same settings; needs a program built with 41 levels (make clean && make LEVELS=41), or ASTIM_BIN=... for a separate copy.
# Starts from the restart file of output_fixsign-66, which is only linked, never written.
# Criteria, set before the run:
#   1. exit 0, step 1000 reached, no nan
#   2. no jump at the restart: hottest air and widest dust (longitude-277 slice) change from step 500 to
#      520 by no more than twice their change from 480 to 500
#   3. far from the impact (poleward of 52 deg, same slice) r min >= -0.15, total density positive
# Reported without a limit, every 100 steps: dust and hot-air width by height, dust top.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plume60-66 ] && { echo "output_plume60-66 exists, stopping"; exit 1; }
F='[66Ma_Golonka.xyz]_ImpactSound_500.bin'
[ -e "output_fixsign-66/$F" ] || { echo "restart file missing"; exit 1; }
mkdir output_plume60-66 && ln -s "../output_fixsign-66/$F" "output_plume60-66/$F" || exit 1
date; OMP_NUM_THREADS=12 "$B" x config_plume60.xml > run_plume60.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
