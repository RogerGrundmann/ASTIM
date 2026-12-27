#!/bin/bash
# Control for run_noimp.sh: same 500 steps, 12 threads, no impact, but use_cell_relaxation = false.
# Question (ASTIM-RNEG): does the cell relaxation pull the stored density rate away from the wind?
# Score: score_gap.py, gap at step 500. Reference output_noimp-66: 0.724.
# Decision rule, set before the run:
#   gap <= 25 % of the reference (0.181) -> the relaxation is the cause
#   gap >= 75 % (0.543)                  -> the relaxation is ruled out
#   in between                           -> only part of the cause
# The prescribed cells are expected to fade in this run.
cd "$(dirname "$0")" || exit 1
[ -e output_norelax-66 ] && { echo "output_norelax-66 exists, stopping"; exit 1; }
[ -x ../cli/yucatan ] || exit 1
date; OMP_NUM_THREADS=12 ../cli/yucatan x config_norelax.xml > run_norelax.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
