# ASTIM

![Simulated dust cloud of the impact 30, 61, 91 and 121 seconds after the impact](plume_rise.png)

*The impact plume in the first two minutes. The hot air is lighter than its surroundings and carries the dust from 5 km
to 16.5 km height; on the way it cools from about 2100 °C to 310 °C in this slice. The rise slows down, but has not
ended after 121 s. Run with the lift of hot air and the cooling of rising air (`use_buoyancy`,
`use_rising_air_cooling`, both off by default); state of this work: ASTIM-BUOYANCY in the
[bug register](bugregister/REGISTER.md). Figure: `python/plot_plume_rise.py`.*

**Asteroid Impact Model** — a 3-D atmospheric simulation of the Chicxulub event,
the asteroid impact ~66 million years ago that struck the Yucatán peninsula
(Mexico) at the close of the Cretaceous. The model tracks the resulting impact
plume as it expands from the strike point and propagates around the entire
planetary atmosphere, transporting heat, momentum, and dust across the globe.

An optional **background atmospheric circulation** — a prescribed zonal jet plus
Hadley/Ferrel/polar overturning cells — can be switched on so that the impact is
carried by, and in turn deforms, a realistic global flow. The impact and the
circulation are advanced together in the single velocity field and are therefore
two-way coupled; the impact response is recovered diagnostically as the departure
from the (live) zonal-mean background (see *Background circulation & coupling*).

## Scope

- Impact location and time — Yucatán, ~66 Ma (Cretaceous–Paleogene boundary).
- The plume is followed as it spreads through the **complete** atmosphere, not
  only locally above the impact: shock-front reflection, refraction, and global
  redistribution of the disturbance are all part of the simulated regime.
- Initial topography is taken from the **EarthByte** paleogeography
  reconstructions (`data/Paleotopography/`), so the surface relief used for the
  bottom boundary corresponds to the late-Cretaceous land–sea distribution
  rather than present-day continents.

## Numerics

- 3-D, compressible Euler equations on a spherical-shell grid (radial, lateral,
  longitudinal).
- Each scalar equation is split into two coupled 1st-order ODEs and integrated
  with a 4-stage Runge–Kutta scheme. Advective first derivatives use a
  minmod slope-limited upwind reconstruction (to suppress 2Δx odd–even
  decoupling at steep fronts); second-derivative terms stay centred. Boundaries
  are periodic in φ, 2-point Neumann at the poles (θ) and outer radius, and
  reflecting at the bottom topography.
- The **Coriolis force** (traditional approximation) is included, scalable via
  `coriolis_scale`.
- Wall reflection at the topography uses a tabulated von-Neumann two-shock
  reflection model (regular vs. Mach reflection) keyed to the local
  Mach number and incidence angle.

---

## Physics & Numerics

- **Domain:** spherical shell, 61 × 181 × 361 grid points (r × θ × φ), ~4.0 million cells
- **Vertical extent:** 0 → 30 km in 500 m levels (61 levels; `L_atm` = 20 km is the length scale of the equations, not the top)
- **Dynamics:** finite-difference discretisation of the 3-D compressible Euler equations in spherical coordinates; each scalar equation split into two coupled 1st-order ODEs; slope-limited upwind advection; Coriolis (traditional approximation)
- **Time integration:** 4-stage Runge–Kutta inner loop; `dt = 0.001` non-dim, characteristic time `L_atm/a_0 ≈ 61 s` (so 1000 steps ≈ 61 s of physical time)
- **Parallelism:** OpenMP shared-memory threading
- **Initial state:** density and dust disturbance centred on the impact site (Yucatán); standard-atmosphere temperature profile; optional balanced meridional density structure supporting the prescribed jet; Shapiro 1-2-1 wiggle-damping applied to all initial fields
- **Boundary conditions:**
  - Periodic in longitude (φ); 2-point Neumann at poles (θ) and outer radius
  - Bottom boundary follows the **EarthByte** late-Cretaceous topography
  - Wall reflection uses a tabulated von-Neumann two-shock model (regular vs. Mach reflection) keyed to local Mach and incidence angle, with a stability-driven cap on the reflection factor
- **Stability aids:** periodic Shapiro damping inside the time loop (the radial pass on velocity is separately scalable, as it is the dominant jet-momentum sink); value-limiting clamps on temperature and dust concentration

---

## Background circulation & coupling

With `use_basic_circulation` on, a steady global flow is laid down at start-up and
seeded into the prognostic velocity field:

- a **zonal jet** (`w`), kept from spinning down by `initBalancedState`, which
  gives the initial density field the meridional structure the jet requires
  (`use_balanced_state`);
- **Hadley/Ferrel/polar overturning cells** (`u, v` in the meridional plane).

Because the impact disturbance is added to the *same* velocity field, the
circulation advects the impact and the impact deforms the circulation — a genuine
two-way coupling through the nonlinear dynamics.

- **Live background diagnostic:** `u_atm/v_atm/w_atm` are (re)computed each output
  as the **zonal mean** of the evolving total field, so the reported background
  responds to the impact rather than being frozen. The impact response is the
  departure `u_pert = u − u_atm` (likewise `v_pert`, `w_pert`).
- **Cell persistence:** a dry, unforced meridional overturning is not a steady
  state, so the prescribed cells would otherwise collapse within ~100 steps.
  `use_cell_relaxation` nudges the zonal mean of `u, v` back toward the prescribed
  cells with e-folding time `cell_relax_tau` (seconds). Only the mean is nudged —
  a uniform shift across longitude — so `u_pert` (the impact response) is
  preserved exactly.

---

## Tracked Fields

| Symbol | Quantity | Non-dim scale |
|--------|----------|---------------|
| `r`    | density perturbation | `r_0` (kg/m³) |
| `t`    | temperature | `t_0` (K) |
| `p`    | pressure (diagnostic) | MPa, derived from `ρc²/γ` |
| `c`    | dust concentration | `c_0_land` |
| `u, v, w` | total velocity components (radial, lateral, longitudinal) | `a_0` |
| `u_atm, v_atm, w_atm` | background circulation (live zonal mean) | `a_0` |
| `u_pert, v_pert, w_pert` | impact response (total − background) | `a_0` |
| `z*`   | first time-derivative of each primary field | `(scale · a_0/L_atm)` |
| `Mach` | local Mach number | dimensionless |

---

## Repository Layout

```
ASTIM/
├── asteroid/         # core model (cImpactModel, BC_Imp, InitVariables,
│                     #             SolutionProcedureImp, ParaView, IOFiles)
├── lib/              # array types, config parser, FFT, utilities
├── cli/              # command-line driver (yucatan)
├── python/           # Cython bindings (pyastim) + driver scripts
│   └── movies/       # scripts that render output slices to animated GIFs
├── impact/           # run directory (XML config, Jupyter notebook, output)
├── data/             # paleotopography (EarthByte) and run data
├── paper/            # documentation / publication drafts
├── tinyxml2/         # vendored XML library
├── param.py          # code-generation script (auto-generates parameter files)
└── Makefile
```

---

## Build

**Dependencies:** C++11 compiler, OpenMP, Python 3, Cython, NumPy.

```bash
# Generate parameter files and build CLI + Python extension + libastim.a
make

# CLI binary only
make yucatan

# Python extension only
make python

# Clean
make clean

# other tops: 121 levels of 500 m = 60 km, 41 = 20 km (default 61 = 30 km); start from a clean tree
make clean && make LEVELS=121
# runs, restart files and scoring scripts from before 2026-12-29 need 41 levels, unless they say otherwise
make clean && make LEVELS=41
```

The `param.py` script auto-generates several `.inc`/`.pyx` files that parameterise
the model; it runs automatically as part of the build.

---

## Usage

### Command-line

The driver takes a config path and an XML file name. Run it from the config's
directory, since `bathymetry_path` in the config is resolved relative to the
working directory:

```bash
cd cli
./yucatan . config_astim.xml
```

### Python

```python
import sys
sys.path.insert(0, "impact")
import pyastim

model = pyastim.ImpactModel()
model.load_config("impact/config_astim.xml")
model.run()
```

### Jupyter

The reference notebook is `impact/YUCATAN.ipynb` (driven through `pyastim`).

### Continuing a run

`nm` is the maximum number of time steps **per run**. After a run finishes, a
restart (transfer) file `[<bathymetry>]_ImpactSound_<N>.bin` is written (binary by
default; `transfer_binary = false` for ASCII `.transfer`), where `N` is the
absolute step reached. To continue, set `nm_last = N` in the config and launch
again — the run loads that state and advances for another `nm` steps.
Intermediate checkpoints can be written on their own cadence via
`checkpoint_interval`.

### Output & visualisation

Output is written into `<output_path>-<Ma>/` (e.g. `output-66/`) as VTK/VTS files
for ParaView, every `n_print_max` steps:

- `*_radial_<i>_<n>.vtk` — horizontal (lat × lon) slice near the surface
- `*_zonal_<k>_<n>.vtk` — meridional (lat × height) slice at one longitude
- `*_longal_<j>_<n>.vtk` — zonal (lon × height) slice at one latitude
- `*_panorama_<n>.vts` — full 3-D structured grid (carries `Velocity`,
  `Velocity_Atm`, `Velocity_Pert`)

The slices carry the total, background (`*_atm`) and impact-response (`*_pert`)
velocity as both scalar components and in-plane vectors. The scripts in
`python/movies/` render these into animated GIFs (see the movies below).

---

## Key configuration

Selected parameters in `config_astim.xml` (full list generated by `param.py`):

| Parameter | Meaning |
|-----------|---------|
| `Ma` | time slice in Ma (66 = Chicxulub) |
| `nm`, `nm_last` | steps this run / absolute step already reached (restart) |
| `dt` | time step in units of `L_atm`/`a_0` = 60.6 s (default 0.001 = 0.0606 s) |
| `damp_interval` | steps between two smoothing passes (default 10); keep `dt` × `damp_interval` when changing `dt` |
| `n_print_max` | steps between ParaView outputs |
| `checkpoint_interval` | steps between restart checkpoints (0 = end only) |
| `jr`, `kr` | lateral / longitudinal centre of the impact disturbance |
| `use_impact` | start with the impact pulse and its dust (default true; false = background flow only, a control run) |
| `pulse_strength` | peak of the start pulse (default 1000: density over background; for types 1 to 3 the relative temperature excess, e.g. 0.02) |
| `pulse_type` | 0 = original compression (default), 1 = warm air at normal density, 2 = warm air at normal pressure, 3 = compressed air as in a sound wave (tests) |
| `use_basic_circulation` | lay down the prescribed jet + overturning cells |
| `use_balanced_state` | balance the initial density against the jet |
| `use_earth_radius` | ground at the Earth's radius, one degree = 111 km (default false: the original, ground 20 km from the centre, one degree = 349 m) |
| `use_correct_pressure_sign` | pressure part of the acceleration derivatives (density equation, wind advection) with the sign of the momentum equations (default true; false = the original, opposite sign) |
| `use_coriolis_derivatives` | include the Coriolis force in the acceleration derivatives (default true; false: the original, left out) |
| `use_temperature_gradient` | include the change of temperature in the derivatives of the pressure force (default false: the original, temperature taken as constant) |
| `use_continuity_rate` | set the stored density rate back to the one implied by the wind after every smoothing pass (default false: the original, never) |
| `continuity_interval` | with `use_continuity_rate`, `use_momentum_rate` or `use_advection_rate`: reset every N steps (default 0: after every smoothing pass) |
| `use_momentum_rate` | set the stored wind rates back to the ones the forces give, every `continuity_interval` steps (default false: never) |
| `use_advection_rate` | set the stored rates of temperature and dust back to the ones the wind gives, every `continuity_interval` steps (default false: never) |
| `use_closed_ground` | no air, heat or dust passes through the ground; the ground level follows the equations (default false: ground level open) |
| `use_free_mountain_air` | air cells beside narrow mountains move freely (default true; false: the original, held at zero wind and density change) |
| `use_thermal_pressure` | ideal-gas pressure force including the temperature gradient, for the deviation from the balanced start state; needs `use_vertical_balance` (default false: density gradient only) |
| `rate_limit` | bound of the limiter for the stored rates (default 1) |
| `use_expansion_cooling` | air cools when it expands and warms when compressed; meant for use with `use_thermal_pressure` (default false: temperature only carried by the wind) |
| `use_shock_solver` | second solver for strong waves, conserving mass, momentum and energy; dust moves with the air but has no weight, calm normal air above the open top, buoyancy with `use_buoyancy`; needs `use_vertical_balance` and a start from step 0 (default false: original wave solver) |
| `use_buoyancy` | light air is pushed up. Wave solver: lift by the temperature above the start state, needs `use_vertical_balance`; with `use_shock_solver`: true air density at every height, waves also grow in thin air (default false) |
| `buoyancy_start` | with `use_buoyancy` in the wave solver: the lift sets in after this time step (default 0: from the start) |
| `use_rising_air_cooling` | with `use_buoyancy` in the wave solver: rising air cools by 9.8 K per km times T/T_start, sinking air warms; sets in with the lift (default false) |
| `use_full_density_rate` | start value of the density rate with the wind divergence times 1 + r (default false: the original, times r) |
| `panorama_real_coordinates` | panorama files on the true sphere in km (default true; false: flat box of grid indices); `python/panorama_real.py` converts older files and makes the globe view |
| `use_coriolis_start_rates` | start values of the stored wind rates with the Coriolis force (default true; false: the original, left out) |
| `use_vertical_balance` | hold the vertical pressure force of the balanced start density by a constant opposite force (default true; false: the original, not held) |
| `use_balanced_boundary` | density conditions at lid, ground and terrain corners act on the deviation from the balanced start density; needs `use_vertical_balance` (default true; false: the original) |
| `use_isothermal_stratosphere` | hold the start temperature constant above the tropopause (default true; false = the original profile, which cools up to the lid) |
| `use_true_density` | background density p/(R T) in kg/m³ with the impact pulse unchanged (default true; false = the original, 273x too small) |
| `use_relative_density_output` | write total density as background × (1 + relative change) (default true; false = background + change × `r_0`, which can go negative aloft); output only |
| `use_relative_pressure_output` | write total pressure as R·T·background density × (1 + relative change) (default true; false = background pressure + impact pressure, which can go negative aloft); output only |
| `use_coriolis`, `coriolis_scale` | Coriolis force and its multiplier |
| `use_cell_relaxation`, `cell_relax_tau` | keep the Hadley/Ferrel/polar cells alive (e-folding time, s) |
| `shapiro_radial_velocity` | strength of the radial Shapiro pass on velocity (jet-momentum sink) |
| `use_unsmoothed_dust_heat` | leave temperature and dust out of the regular smoothing, which widens the plume (default false: the original, all fields smoothed) |
| `dust_heat_filter_order` | order of the regular smoothing of dust and temperature (default 2: the original 1-2-1 filter; 4, 6, ...: damps ripples of a few cells only and does not widen the plume) |
| `use_frozen_neighbours` | read neighbouring cells from a copy of the state, so that results do not depend on the number of threads (default true; false: the original, from the arrays being changed) |
| `use_common_stages` | all cells go through the four Runge-Kutta stages together, so that motion is not braked by the time step; also independent of the number of threads (default true; false: the original, each cell on its own, with neighbours as set by `use_frozen_neighbours`) |
| `transfer_binary` | binary (`.bin`) vs ASCII (`.transfer`) restart files |

---

## Status

Work in progress — preparing for Jupyter-notebook usage.

![Optional Text](impact_1.png)

![Optional Text](impact_2.png)

![Optional Text](impact_3.png)

---

## Movies

Combined multi-panel movie from a 500-step run (66 Ma), one frame every 20 steps:
the meridional (lat × height), zonal (lon × height), horizontal (lat × lon
surface map) and dust planes side by side. Streamlines show the in-plane flow;
shading is vertical velocity (red = rising, blue = sinking), except the dust panel
(log-scaled dust concentration).

![Combined multi-panel movie](python/combined_movie.gif)

The individual per-plane movies (meridional / zonal / radial / dust) can be
regenerated with the scripts in [`python/movies/`](python/movies/).

---

## Author

Roger Grundmann — roger.grundmann@web.de
