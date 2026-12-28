#!/bin/bash
# Sideways inflow of the 10-minute fireball run (output_top10-66) against a separate calculation in
# height and distance (calc_inflow.py, ASTIM-HEAT). ref: four cells per model cell, 125 m high;
# fine: eight per model cell; high: 250 m high; cell: as wide as the model's; wide: no sideways edge.
# Criteria, set before the runs. The calculation is averaged over the model's cells.
#  The calculation itself:
#   A. wide equals the single-column calculation at 30 s: wind and pressure within 5 % (rms)
#   B. fine and high change the sideways wind of ref by at most 10 % (rms) at every time
#  The model against ref, at 121, 242, 364, 485 and 606 s, within 6 cells of the impact, 0.5 to 19.5 km:
#   1. sideways wind within 25 % (rms), its highest value within 25 %
#   2. pressure and temperature change within 25 % (rms)
#   3. air above the impact within 0.05 of the start amount
#   4. temperature at 2 km, row through the centre (warm ring), within 25 % (rms)
#   5. temperature noise from cell to cell at most 0.05 above the calculation's
#   6. dust left at 606 s within 0.03 of the start amount
# Reported without a limit: the same against cell, which shows the share of the model's cell width.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; mkdir -p output_inflow
python3 calc_inflow.py ref 4 125 & python3 calc_inflow.py fine 8 125 & python3 calc_inflow.py high 4 250 &
python3 calc_inflow.py cell 1 125 & python3 calc_inflow.py wide 4 125 wide & wait
python3 score_inflow.py
