#!/bin/bash
# The plume with the corrected background (run_plumebal.sh) from the start to 61 s in one go, 3D files every
# 100 steps, for the page plume3d_60s. 1000 steps, 12 threads, 61 levels (make, or ASTIM_BIN=...).
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan
#   2. slices at steps 100 to 500 byte-identical to output_plumebal-66 (same settings)
#   3. step 1000 against output_plumebal60-66 (restarted at 500), score_plumebal.py values: dust reach within 0.5 deg,
#      dust top within 0.5 km, hottest air within 1 %, centre wind within 0.5 m/s
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumebal3d-66 ] && { echo "output_plumebal3d-66 exists, stopping"; exit 1; }
date; OMP_NUM_THREADS=12 "$B" x config_plumebal3d.xml > run_plumebal3d.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
