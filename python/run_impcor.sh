#!/bin/bash
# 500 steps with the impact and use_coriolis_derivatives = true (commit c1941f3), 12 threads.
# Compared with output_fixsign-66: same settings without the switch.
# Criteria, set before the run (all at step 500, reference in brackets):
#   1. exit 0, 500 steps, no nan
#   2. longitude-277 slice: r min >= -0.073 (-0.066), gap <= 0.087 (0.087, score_gap.py)
#   3. coldest air >= -100 C, total density and pressure positive in the slice
#   4. impact changes little: hottest air within 45 C (893), dust reach within 1.0 deg (15.9)
# 1 to 3 met -> safe as a default. 4 missed -> not an error by itself, but the user decides.
# Reported without a limit, steps 100 .. 500: centre wind, fastest wind, dust top, pressure wave
#   (cmp_impact.py output_impcor-66:output_rgapcor-66).
cd "$(dirname "$0")" || exit 1
[ -e output_impcor-66 ] && { echo "output_impcor-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_impcor.xml > run_impcor.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
