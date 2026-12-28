#!/bin/bash
# The fireball tests again with calm normal air above the open top (ASTIM-HEAT). Before, the solver
# copied the air below the top, and in run_fire10.sh air poured in without limit.
#   ./run_top.sh 30s   st1, st1h, st0 as sf1, sf1h, sf0 of run_fire.sh, and stc, the control without pulse
#   ./run_top.sh 10min top10 as run_fire10.sh (needs output_st0-66)
# Criteria: those written in run_fire.sh and run_fire10.sh, unchanged. The single-column calculation
# has calm air above the top as well; up to 30 s this changes nothing in it below the top.
# Known before the runs: the air mass limit of run_fire.sh (0.01 %) does not allow for the shock
# leaving through the top, so it is expected to be missed again.
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
case "$1" in 30s) R="st1 st1h st0 stc";; 10min) R=top10;; *) echo "30s or 10min"; exit 1;; esac
for n in $R; do [ -e output_$n-66 ] && { echo "output_$n-66 exists, stopping"; exit 1; }; done
r(){ OMP_NUM_THREADS=$2 "$B" x config_$1.xml > run_$1.log 2>&1; echo "$1 exit $? $(date +%T)"; }
date +%T
if [ "$1" = 30s ]; then r st1 7 & r st1h 7 & r stc 7 & r st0 2 & wait; RUN=st CTRL=stc python3 score_fire.py
else r top10 22; RUN10=top10 python3 score_fire10.py; fi
