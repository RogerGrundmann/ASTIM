#!/bin/bash
# Test of use_thermal_pressure (ASTIM-HEAT), Earth-sized planet, all six corrections on, 30 s,
# smoothing every 6.1 s (50 steps at 2 x), density rate reset every 0.6 s, rate_limit 1000.
# hp0: impact, switch off. hp1: impact, on. hp1h: as hp1 with half the step. hpq: no impact, on.
# Criteria, set before the runs (score_heat.py):
#   1. hpq, 30 s: the background stays at rest: rms vertical wind <= 0.1 m/s, r >= -0.10
#   2. hp1: no cell at the limiter's bounds for t, r, wind, rates (1000) at 6.1 .. 30.3 s
#   3. hp1: the hot air expands: highest pressure (rho*T over the background) at 30 s at most
#      half of hp0's
#   4. hp1: grid noise of density change and vertical wind <= 0.10 (score_smooth.py) at 30 s
#   5. hp1 against hp1h at 30 s: highest pressure within 10 %, fastest vertical wind within 20 %
# Heat itself cannot fall yet: expansion cooling is a later step.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
for n in hp0 hp1 hp1h hpq; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=6 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T; r hp0 & r hp1 & r hp1h & r hpq & wait
python3 score_heat.py
