#!/bin/bash
# Continues run_latef.sh from step 1000 to 2000 (61 to 121 s), late0f without, latebf with lift, settings unchanged:
# does the plume with lift settle, and does it come close to the model top at 30 km (ASTIM-BUOYANCY)?
# Criteria, set before the run:
#   1. to 6. as in run_latef.sh, at every restart file (every 100 steps), 3 to 5 at the last step; 6b (ground as half a
#      layer) is already missed at step 1000 (1.026)
#   7. hot air and dust stay below 25 km, wind at 29.5 km at most 10 % of the fastest rising air
# Settled means: fastest rising air at step 2000 at most 80 % of its greatest, and the dust top rises at most 1 km from
# step 1800 to 2000. This is the question, not a limit.
# The weak wave of the blast (about 1 to 4 m/s) reaches the top at about 85 s, in both runs.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1; P='[66Ma_Golonka.xyz]_ImpactSound_'
for n in late0f latebf; do
    [ -e "output_$n-66/${P}1000.bin" ] || { echo "run_latef.sh first"; exit 1; }
    [ -e "output_$n-66/${P}1100.bin" ] && { echo "output_$n-66 is already continued, stopping"; exit 1; }
done
r(){ OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
date +%T; r late0fm & a=$!; r latebfm & b=$!; wait $a; ra=$?; wait $b; rb=$?
[ $ra = 0 ] && [ $rb = 0 ] || exit 1
python3 score_late.py 2000 f 100 1.02 bg
python3 score_top.py f
