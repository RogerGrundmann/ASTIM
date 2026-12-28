#!/bin/bash
# Time step test: impact on the Earth-sized planet (use_earth_radius, use_vertical_balance,
# use_coriolis_derivatives on), 1 / 2 / 5 / 10 x dt = 0.001, smoothing equally often per second.
# Compared at the same model time, 6.1 s and 30.3 s, by score_dt.py from the restart files.
# Criteria, set before the runs, at 30.3 s against 1 x:
#   1. relative difference of temperature, density change, dust and each wind component <= 0.10
#      (rms within 15 deg of the impact, over the rms of the 1 x departure from the zonal median)
#   2. hottest air within 45 C
#   3. not more cells at the limiter's bounds than with 1 x. The limiter also replaces nan, so
#      "no nan" would say nothing.
# The largest step that meets all three is the one proposed. 10 x is continued to 303 s to look for
# slow growth: cells at the bounds must not increase and the hottest air must keep falling.
# Three lanes at a time, 8 threads each.
cd "$(dirname "$0")" || exit 1
for f in 1 2 5 10; do [ -e output_dt$f-66 ] && { echo "output_dt$f-66 exists, stopping"; exit 1; }; done
[ -x ../cli/yucatan ] || exit 1
r(){ OMP_NUM_THREADS=8 ../cli/yucatan x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T
r dt1 &
{ r dt2; r dt5; } &
{ r dt10; r dt10b; } &
wait
python3 score_dt.py
