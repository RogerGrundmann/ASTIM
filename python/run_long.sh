#!/bin/bash
# Impact on the Earth-sized planet, 10 minutes (5000 steps of 0.121 s), all six corrections on:
# use_earth_radius, use_vertical_balance, use_coriolis_derivatives, use_balanced_boundary,
# use_temperature_gradient, use_continuity_rate. 3D output every 61 s, restart file every 121 s.
# Criteria at every restart file (121 .. 606 s), set before the run (score_long.py):
#   1. all 5000 steps, no cell at the limiter's bounds
#   2. the hottest air keeps falling
#   3. more than 15 deg from the impact: r >= -0.10, rms vertical wind <= 0.1 m/s
#   4. global mean density change moves by at most 0.005 from its value at 121 s
#   5. mismatch of stored and wind-implied density rate near the impact <= 0.01
# 1 to 5 met -> the six switches can become defaults. Reported without a limit: wave, dust, jet.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_long10-66 ] && { echo "output_long10-66 exists, stopping"; exit 1; }
date +%T; OMP_NUM_THREADS=${T:-12} "$B" x config_long10.xml > run_long10.log 2>&1; echo "exit $? $(date +%T)"
python3 score_long.py
