#!/bin/bash
# As run_lid2.sh (use_balanced_boundary, use_temperature_gradient) plus use_continuity_rate.
# Criteria at 182 s, the same as before, set before the run (lid2 in brackets):
#   1. no cell at the limiter's bounds (0)
#   2. lowest density change r >= -0.10 (-0.287)
#   3. polar drift from 36 s <= 0.01 at every height (0.033)
#   4. rms vertical wind <= 0.1 m/s (0.197)
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_lid3-66 ] && { echo "output_lid3-66 exists, stopping"; exit 1; }
date +%T; OMP_NUM_THREADS=${T:-12} "$B" x config_lid3.xml > run_lid3.log 2>&1; echo "exit $? $(date +%T)"
python3 score_lid.py lid2 lid3
