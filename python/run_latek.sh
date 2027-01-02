#!/bin/bash
# As run_latef.sh and run_latefm.sh with lift, with use_rising_air_cooling as well: rising air cools by 9.8 K per km times
# T/T_start (ASTIM-BUOYANCY). Does the plume stop rising? From output_latep-66 step 500 to 600, 1000 (61 s), 2000 (121 s),
# each part only if the limits of the one before are met. The cooling sets in with the lift, so the run without lift is
# the one of run_latef.sh (output_late0f-66), and output_latebf-66 is the same run without cooling.
# Criteria, set before the run (agreed 2027-01-02):
#   1. to 5. as in run_latef.sh
#   6. total heat as there, never above 1.02 times step 500, after adding back the heat taken by the cooling (6b, the
#      ground as half a layer, is reported without limit)
#   7. as in run_latefm.sh: hot air and dust below 25 km, wind at 29.5 km at most 10 % of the fastest rising air
#   8. from step 1600 to 2000 (97 to 121 s) the dust top rises at most half as far as without cooling
# Reported: settled or not, as in run_latefm.sh.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1; P='[66Ma_Golonka.xyz]_ImpactSound_'
for f in latep-66/${P}500 late0f-66/${P}2000 latebf-66/${P}2000; do [ -e "output_$f.bin" ] || { echo "output_$f.bin is missing"; exit 1; }; done
[ -e output_latebk-66 ] && { echo "output_latebk-66 exists, stopping"; exit 1; }
r(){ OMP_NUM_THREADS=${THREADS:-22} "$B" x config_$1.xml > run_$1.log 2>&1; rc=$?; echo "$1 exit $rc $(date +%T)"; return $rc; }
s(){ python3 score_late.py $1 k 100 1.02 bg || { echo "a limit was missed (or the score failed), not continued"; exit 0; }; }
mkdir output_latebk-66 && ln "output_latep-66/${P}500.bin" output_latebk-66/ || exit 1
date +%T; r latebk || exit 1; s 600
echo "=== continued to step 1000"; r latebkl || exit 1; s 1000
echo "=== continued to step 2000"; r latebkm || exit 1; s 2000
python3 score_top.py k
