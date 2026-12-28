#!/bin/bash
# Weaker smoothing (ASTIM-SMOOTHING): impact on the Earth-sized planet, all six corrections on,
# 2 x time step, 1000 steps = 121 s, density rate reset every 5 steps in all runs.
# sm50 / sm250 / sm0: smoothing every 50 / 250 steps / never. Reference: every 5 steps
# (output_imp1-66 at 30 s, output_long10-66 at 121 s). Three runs side by side, 8 threads each.
# Criteria at 121 s, set before the runs (score_smooth.py):
#   1. no cell at the limiter's bounds
#   2. dust width^2 grows from 30 to 121 s by at most 10 % of the reference's growth
#   3. total dust changes by at most 10 % from 30 to 121 s
#   4. grid noise (2-cell wave share, near the impact) of density change and vertical wind <= 0.10
#   5. more than 25 deg from the impact: r >= -0.10, rms vertical wind <= 0.1 m/s
# The strongest smoothing that meets all five is the one proposed.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for n in sm50 sm250 sm0; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=8 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r sm50 & r sm250 & r sm0 & wait
python3 score_smooth.py
