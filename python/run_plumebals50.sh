#!/bin/bash
# How much of the plume's shape is smoothing, on the corrected background: the basic run (config_plumebal3d.xml)
# from the start to 61 s, smoothing every 50 steps instead of every 10. 61 levels (make, or ASTIM_BIN=...),
# 12 threads, no 3D files. run_plume60s50.sh is the same test on the old background.
# Compared with output_plumebal3d-66, longitude-277 slice: score_plumebals50.py.
# Control first: 100 steps of the basic run with this program, slice byte-identical to output_plumebal3d-66,
# otherwise the test does not start. CTL = folder for its files.
# Criteria, set before the run:
#   1. exit 0, 1000 steps, no nan
#   2. usable: at most 10 cells of the slice where r sits at the lower bound of the limiter, r min far from
#      the impact (poleward of 52 deg) >= -0.15, total density positive
#   3. the overhang holds if the greatest dust width at 61 s is at least 3 deg more than at the ground and
#      lies above 1 km; otherwise it is an effect of the smoothing
#   4. the smoothing shares of the old background hold if the share of the growth of the rms width squared is
#      31 to 61 % from 6 to 30 s (46 % before) and at least 80 % from 30 to 61 s (97 % before)
cd "$(dirname "$0")" || exit 1
B=${ASTIM_BIN:-../cli/yucatan}; [ -x "$B" ] || exit 1
[ -e output_plumebals50-66 ] && { echo "output_plumebals50-66 exists, stopping"; exit 1; }
CTL=${CTL:-$(mktemp -d)}; S='[66Ma_Golonka.xyz]_Yuc_zonal_277_100.vtk'
sed -e "s#<output_path>[^<]*<#<output_path>$CTL/ctl<#" -e 's#<nm>1000<#<nm>100<#' \
    -e 's#<paraview_panorama_flag>true<#<paraview_panorama_flag>false<#' config_plumebal3d.xml > "$CTL/ctl.xml"
date; OMP_NUM_THREADS=12 "$B" x "$CTL/ctl.xml" > "$CTL/ctl.log" 2>&1 || { echo "control failed"; exit 1; }
cmp "$CTL/ctl-66/$S" "output_plumebal3d-66/$S" || { echo "control differs from the basic run, stopping"; exit 1; }
echo "control identical"
date; OMP_NUM_THREADS=12 "$B" x config_plumebals50.xml > run_plumebals50.log 2>&1; rc=$?
date; echo "exit $rc"; exit $rc
