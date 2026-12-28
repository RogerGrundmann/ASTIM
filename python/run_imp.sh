#!/bin/bash
# Does use_continuity_rate leave the impact intact? Earth-sized planet, impact, 2 x time step, 30 s.
# imp0: use_balanced_boundary + use_temperature_gradient. imp1: the same + use_continuity_rate.
# output_dt2-66 (none of the three) is scored as well.
# Criteria for imp1 against imp0 at 30.3 s, set before the runs (score_imp.py):
#   1. not more cells at the limiter's bounds than imp0
#   2. hottest air within 45 C, dust reach within 1 deg
#   3. relative difference (as in score_dt.py) <= 0.10 for temperature and dust
#   4. the same for density change and vertical wind (the pressure wave)
# 4 can miss without being an error: the original start of the impact stores a density rate far
# below the one the wind implies. Then the mismatch stored / implied rate and the density budget
# near the impact, also scored, tell which run conserves mass.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for n in imp0 imp1; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=12 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r imp0 & r imp1 & wait
python3 score_imp.py
