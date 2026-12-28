#!/bin/bash
# As run_lid.sh with use_balanced_boundary, plus use_temperature_gradient (ASTIM-POLE-LOSS).
# Criteria at 182 s, the same as for lid1, set before the run (lid1 in brackets):
#   1. no cell at the limiter's bounds (0)
#   2. lowest density change r >= -0.10 (-0.295)
#   3. polar drift from 36 s <= 0.01 at every height (0.046)
#   4. rms vertical wind <= 0.1 m/s (0.187)
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_lid2-66 ] && { echo "output_lid2-66 exists, stopping"; exit 1; }
date +%T; OMP_NUM_THREADS=${T:-12} "$B" x config_lid2.xml > run_lid2.log 2>&1; echo "exit $? $(date +%T)"
python3 score_lid.py lid1 lid2
