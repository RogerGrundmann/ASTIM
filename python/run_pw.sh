#!/bin/bash
# Which of the four switches of the corrected background makes the air at the centre of the plume sink faster
# (-24.1 against -20.8 m/s at 30 s, run_plumebal.sh)? Three runs like run_plumebal.sh, one part off in each:
#   noder   use_coriolis_derivatives off
#   nostart use_coriolis_start_rates off
#   nobal   use_vertical_balance and use_balanced_boundary off (the second needs the first)
# 500 steps each, 12 threads, 61 levels (make, or ASTIM_BIN=...), one after another. Score: score_pw.py.
# Criteria, set before the runs:
#   1. exit 0, 500 steps, no nan
#   2. leaving a part out takes back at least 50 % of the difference of 3.4 m/s -> main cause;
#      at least 25 % -> contributes; less -> not the cause. No part at 25 % -> only the combination acts,
#      reported as unexplained. The shares need not add up to 100 %.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for x in noder nostart nobal; do [ -e output_pw_$x-66 ] && { echo "output_pw_$x-66 exists, stopping"; exit 1; }; done
for x in noder nostart nobal; do
    echo "$x $(date +%T)"; OMP_NUM_THREADS=12 "$B" x config_pw_$x.xml > run_pw_$x.log 2>&1 || { echo "$x failed"; exit 1; }
done
date +%T
