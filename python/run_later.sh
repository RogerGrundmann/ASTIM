#!/bin/bash
# As run_lateh.sh (bound 100, from output_latep-66 step 500), with use_advection_rate: the stored rates of temperature and
# dust are set back to what the wind gives every 10 steps. Without it the lift came with false heating (ASTIM-BUOYANCY).
# late0r without, latebr with lift. 100 steps; only if criteria 1 to 6 are met, both go on to step 1000 (61 s).
# Criteria, set before the runs, for steps 525 to 600 and again for steps 600 to 1000:
#   1. exit 0, no nan
#   2. at most 10 cells at a bound (temperature, r, wind, rates) in either run, at every restart file
#   3. density change poleward of 52 deg >= -0.15, total density positive (longitude-277 slice, last step)
#   4. dust noise of latebr at the last step at most 1.25 times that of late0r
#   5. no runaway: greatest stored wind rate of latebr at the last step not above that at step 525
#   6. total heat of latebr (temperature excess x volume x (1 + r), which the equations conserve) never above 1.02 times
#      that at step 500 (run_lateh.sh with lift: 1.15)
# Reported, no limit: shape, height and wind of the plume with and without lift.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1; F='[66Ma_Golonka.xyz]_ImpactSound_500.bin'
[ -e "output_latep-66/$F" ] || { echo "run_late.sh first"; exit 1; }
for n in late0r latebr; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
both(){ r $1 & a=$!; r $2 & b=$!; wait $a; ra=$?; wait $b; rb=$?; [ $ra = 0 ] && [ $rb = 0 ]; }
for n in late0r latebr; do mkdir output_$n-66 && ln "output_latep-66/$F" output_$n-66/ || exit 1; done
date +%T; both late0r latebr || exit 1
python3 score_late.py 600 r 100 1.02 || { echo "a limit was missed, not continued"; exit 0; }
echo "=== continued to step 1000"; both late0rl latebrl || exit 1
python3 score_late.py 1000 r 100 1.02
