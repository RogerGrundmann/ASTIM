#!/bin/bash
# The 2000 C fireball of run_fire.sh for 10 minutes: 5000 steps of 0.121 s, no smoothing (ASTIM-HEAT).
# 3D output every 61 s, restart file every 121 s. Needs output_sf0-66 for the start state.
# Criteria, set before the run, at every restart file from 121 to 606 s (score_fire10.py):
#   1. all 5000 steps, no cell repaired
#   2. hottest air never above its 30 s value of 1005 C
#   3. more than 25 deg from the impact: rms vertical wind <= 0.1 m/s, r >= -0.10
#   4. more than 15 deg from the impact: air mass changes by at most 0.01 %
#   5. total dust never grows, and falls by at most 0.1 %
#   6. sideways cell-to-cell noise of the temperature excess at most 0.05 above the start's
#   7. the dust cloud widens by at most 3.3 cells^2 (sound covers 1.8 cells in 10 minutes)
# Reported without a limit: air lost through the open top, heights, winds, jet.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_fire10-66 ] && { echo "output_fire10-66 exists, stopping"; exit 1; }
date +%T; OMP_NUM_THREADS=${T:-22} "$B" x config_fire10.xml > run_fire10.log 2>&1; echo "exit $? $(date +%T)"
python3 score_fire10.py
