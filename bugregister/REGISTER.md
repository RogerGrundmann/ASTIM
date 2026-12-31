# ASTIM bug register

The live register of ASTIM. Until 2026-12-31 its rows were in the shared register of ATOM_Precipitation.
Full rows of closed entries: [ARCHIVE.md](ARCHIVE.md).

**Rules:** rewrite rows in place, never append day logs. IDs are permanent and never reused. Every row has exactly
one state and one next action. States: OPEN (no cause or fix) · FIX WRITTEN (code, not measured) · MEASURING (named
run) · DECIDE (result in, the user decides) · BLOCKED (on an ID) · CLOSED (moves to the closed list with a reason).
When a fix lands, ask which other rows rested on the removed behaviour and reopen them.

## Open rows

| ID | item | state | next action |
|---|---|---|---|
| ASTIM-BUOYANCY | the wave solver of the basic run has no buoyancy: hot air is not pushed upwards | MEASURING (run_calm.sh, started 2026-12-31). Switch written: use_buoyancy now also acts in the wave solver, default off, lift g*(T/T_start - 1). Off: byte-identical to `b3b4a41` over 4 steps (config_plumefrz, config_sbw; config_fixsign with 1 and 6 threads). On: independent of the thread count (5, 12) | score the calm start (score_calm.py); if its limits hold, a weak warm bubble against a separate one-dimensional calculation; then the basic run with buoyancy and dust_heat_filter_order 4 to 61 s |

## Closed

**Closed 2026-12-30 -- fixed, default on (`61140ac` switch, `8269dd2` default, user)**: ASTIM-THREADS (two loops read neighbours from arrays being changed; use_frozen_neighbours). Accepted miss: centre wind 1.01 m/s against the limit of 1. Runs with the switch off (all configs before config_plumefrz.xml) still need equal thread counts to compare. Full row verbatim in [ARCHIVE.md](ARCHIVE.md).

**Closed 2026-12-29 -- known limits of the chosen basic run (user)**. Full rows verbatim in [ARCHIVE.md](ARCHIVE.md).
- ASTIM-HEAT -- the finite-volume solver (use_shock_solver, use_buoyancy, use_expansion_cooling) works and stays available, off by default; the basic run has no cooling by expansion and no buoyancy.
- ASTIM-SMOOTHING -- known limit: about half of the dust widening up to 30 s and nearly all after that is the smoothing; stays every 10 steps. Confirmed 2026-12-30 on the new basic run (run_plumebals50.sh, `8192e0f`, output_plumebals50-66, all limits met): share 46 % at 6-30 s, 96 % at 30-61 s (one slice, approximate); at 61 s every 50 against every 10 steps: greatest dust width 25 / 35 deg, top 7.5 / 10.5 km, hottest +1248 / +470 C, overhang 4 / 9 deg. Leaving dust and heat out of the smoothing (switch use_unsmoothed_dust_heat, default off; run_plumeuns.sh, 2026-12-30): NOT a solution, dust noise 0.84 at 61 s (limit 0.28), all other limits met; the plume then stops growing (13 deg wide, top 5 km, still +2427 C). FILTER OF HIGHER ORDER (dust_heat_filter_order, default 2 = as before; AtomUtils::filter_ripples, no flux into rock; run_plumeflt.sh, 2026-12-30, 61 s against output_plumefrz-66): order 4 and 6 stable, widening 30-61 s 0.18 / 0.04 of the basic run (limit 0.25), overhang 5 / 7 deg; MISSED: dust noise 0.295 / 0.313 (limit 0.28). After the fact: without cells in or next to rock the noise of order 4 is steady (0.124 at 6 s, 0.113 at 61 s, as every 50 steps 0.115), order 6 grows (0.145 to 0.189). Order 4 plume at 61 s: 14 deg at the ground, 19 at most, top 5.5 km, hottest +1858 C (basic run 25 / 35 deg, 10.5 km, +465 C). Default and basic run: user to decide.
- ASTIM-METRIC -- known limit of the basic run: planet with the ground 20 km from the centre, 1 deg = 350 m; use_earth_radius stays available, off by default.
- ASTIM-CELLS -- the relaxation (cell_relax_tau 5 s) stays on; use_vertical_balance is on by default since 2026-12-29 (`293711d`); cause of the fading without relaxation not found.

**Closed 2026-12-29 -- fixed, default on (`f67d93c`, `bf93c88`, user)**: ASTIM-RHO. The start pulse stays as it is (user): it heats as for a 1000x compression while its density peak is 3.7x the true background. Full row verbatim in [ARCHIVE.md](ARCHIVE.md).

**Closed 2026-12-29 -- fixed by switches (user)**: ASTIM-POLE-LOSS (the six of run_long.sh: use_balanced_boundary, use_vertical_balance, use_coriolis_derivatives on by default since 2026-12-29 `293711d`; use_continuity_rate, use_temperature_gradient, use_earth_radius still off by default; 10-minute impact run met all 5 limits). A run with the switches off still loses density near the poles at larger time steps. Full row verbatim in [ARCHIVE.md](ARCHIVE.md).

Closed 2026-12-29, fixed (`9b5375e`): ASTIM-RGAP. Closed 2026-12-27: ASTIM-TMIN, ASTIM-RNEG, ASTIM-RSIGN, ASTIM-CONFIG.
Full rows in [ARCHIVE.md](ARCHIVE.md).

## State and notes

DEFAULT LEVELS=61 since 2026-12-29 (`da529a2`, pushed; user; top 30 km; Makefile, cImpactModel.h, setup.py; default build byte-identical to the program of run plume60h30, LEVELS=41 to the old one); older runs and restart files need make clean && make LEVELS=41. USER DECISION 2026-12-30: the BASIC RUN of ASTIM is python/config_plumefrz.xml (run_plumefrz.sh, output_plumefrz-66, no 3D files, 61 levels, 1000 steps = 61 s, the four corrected-background switches and use_frozen_neighbours on = shipped defaults). It replaces python/config_plumebal3d.xml (output_plumebal3d-66, with 3D files, shown on both web pages; basic run for part of 2026-12-30), which replaced python/config_fixsign.xml (output_fixsign-66, 41 levels, 500 steps, those four off; basic run until 2026-12-30, "basic run" in older scripts and rows means this one; draft "Chicxulub plume in 3D" a43694fa). Known difference: stronger sinking at the centre, -24.1 against -20.8 m/s at 30 s, 98 % from use_vertical_balance with use_balanced_boundary. Decided 2026-12-29, still valid: the user prefers the earlier plume's shape to the fireball runs (new solver, LEVELS=121, draft 683bbeeb). The new solver stays in the code, off. Dust weight and the six ASTIM-POLE-LOSS switches together as defaults: dropped (three of them are on since `293711d`, see the closed list). Continuation 30 -> 60 s DONE (run_plume60.sh, score_plume60.py, output_plume60-66, page plume3d_60s = artifact 9c0659ed, committed 84b9eef): no nan, far r min -0.079 -> -0.003 (limit -0.15), restart smooth (hottest, rms dust width); the widest-dust jump test formally MISSED (28 -> 29 deg, one cell; 0 change before). At 61 s: dust 26 deg at the ground, 35 deg at 3 km, top 10.5 km, hottest +471 C, centre still sinking 5.5 m/s. Dust rms width^2 +16.1 deg^2 in 50 smoothing passes; filter alone (0.25 per pass) 12.5 = ~3/4 (slice estimate). TOP AT 30 KM (run_plume60h30.sh, make LEVELS=61, output_plume60h30-66, score_plume60h30.py, committed 1e33e17): all limits met; dust, heat and centre wind equal the 20 km run to 61 s (dust reach 19.84 deg both, hottest 500.1 C both). The 20 km top cut off the rising front from ~45 s and roughly doubled the wind there (max 4.1 against 1.9 m/s at 20 km, 61 s); the front (> 1.5 m/s) is at 23.5 km at 61 s, 0.04 m/s at 29.5 km. Use 61 levels beyond ~42 s. L_atm is the length scale of everything, not a way to raise the top. Caution told to the user: the plume's width comes largely from the smoothing (ASTIM-SMOOTHING), not separated in fixsign itself.
