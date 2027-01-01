#!/bin/bash
# Continues run_lateg.sh from step 600 to 1000 (61 s) although limit 5 was missed at step 600 (greatest stored wind rate
# 68 against 65 m/s2 at step 525): agreed by the user, to see whether the plume settles. Same six limits as in
# run_lateg.sh, limit 5 unchanged (ASTIM-BUOYANCY).
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1; P='[66Ma_Golonka.xyz]_ImpactSound_'
for n in late0g latebg; do
    [ -e "output_$n-66/${P}600.bin" ] || { echo "run_lateg.sh first"; exit 1; }
    [ -e "output_$n-66/${P}700.bin" ] && { echo "output_$n-66 is already continued, stopping"; exit 1; }
done
r(){ OMP_NUM_THREADS=${THREADS:-11} "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
date +%T; r late0gl & a=$!; r latebgl & b=$!; wait $a; ra=$?; wait $b; rb=$?
[ $ra = 0 ] && [ $rb = 0 ] || exit 1
python3 score_late.py 1000 g 100 1.02 bg
