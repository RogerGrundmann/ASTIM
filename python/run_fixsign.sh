#!/bin/bash
# 500 steps with the impact and use_correct_pressure_sign = true (commit 17aee32), 12 threads.
# Compared with output_fix-66: same calculation settings, original sign.
# Pass criteria, set before the run:
#   1. exit 0, 500 steps, no nan
#   2. far from the impact (poleward of 52 deg, longitude-277 slice) the density change does not
#      grow: r min at step 500 >= -0.116 (original sign: below -0.2)
#   3. coldest air stays at or above -100 C, total density and pressure positive in the slice
# Reported without a limit, at steps 100 .. 500, both runs measured by the same code:
#   hottest air, dust reach and top, wind at the impact centre, peak and reach of the pressure wave.
cd "$(dirname "$0")" || exit 1
[ -e output_fixsign-66 ] && { echo "output_fixsign-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_fixsign.xml > run_fixsign.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
