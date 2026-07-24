# Meridional / zonal / radial / dust movies

Scripts that build animated GIFs from the ParaView `.vtk` slice files in
`python/output-66/`. Each reads the per-step slice files, renders one frame per
step, and writes a GIF into `python/`.

## Run

```
cd ASTIM/python
python3 movies/make_meridional_movie.py   # -> python/meridional_movie.gif
python3 movies/make_zonal_movie.py        # -> python/zonal_movie.gif
python3 movies/make_radial_movie.py       # -> python/radial_movie.gif
python3 movies/make_dust_movie.py         # -> python/dust_movie.gif
python3 movies/make_combined_movie.py     # -> python/combined_movie.gif (2x2)
```

Requires `numpy` and `matplotlib` (uses the `pillow` GIF writer; no ffmpeg
needed).

## What each shows

- **meridional** – `zonal_277` plane (lat x height): streamlines of the in-plane
  flow `(v, u)` over vertical-velocity `u` shading.
- **zonal** – `longal_70` plane (lon x height, 20N): streamlines `(w, u)` over `u`.
- **radial** – `radial_1` plane (lat x lon map, ~0.5 km): horizontal streamlines
  `(w, v)` over `u`.
- **dust** – `zonal_277` dust on a log scale, with faint flow streamlines.
- **combined** – all four in one 2x2 movie with a shared step/time header.

## Notes / knobs (edit near the top of each script)

- `steps = range(20, 501, 20)` — frame cadence; matches the run's
  `n_print_max = 20`. Change to `range(100, 501, 100)` for every-100 frames.
- Grid is hard-coded `IM,JM,KM = 41,181,361` and `L_atm=20000, a_0=330, dt=0.001`
  (physical time per step = `dt*L_atm/a_0`). Update if the config changes.
- Colour scales are fixed across frames from a 97th-percentile of `|u|` (velocity)
  or the global max (dust) so frames are comparable.
- `D = ".../python/output-66"` is an absolute path — edit for a different run/Ma.
- Output GIFs land in `python/` and are intentionally *not* committed (large,
  regenerable); only these scripts are tracked.
