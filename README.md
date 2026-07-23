# ASTIM

**Asteroid Impact Model** — a 3-D atmospheric simulation of the Chicxulub event,
the asteroid impact ~66 million years ago that struck the Yucatán peninsula
(Mexico) at the close of the Cretaceous. The model tracks the resulting impact
plume as it expands from the strike point and propagates around the entire
planetary atmosphere, transporting heat, momentum, and dust across the globe.
A basic circulation atmospheric flow can be added to observe the transport of the 
impact occurences. 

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
  with a 4-stage Runge–Kutta scheme; the spatial operator uses centred
  finite differences with periodic-φ, polar-θ, and reflecting bottom boundaries.
- Wall reflection at the topography uses a tabulated von-Neumann two-shock
  reflection model (regular vs. Mach reflection) keyed to the local
  Mach number and incidence angle.

---

## Physics & Numerics

- **Domain:** spherical shell, 41 × 181 × 361 grid points (r × θ × φ), ~2.7 million cells
- **Vertical extent:** 0 → 16 km (atmospheric column above the impact surface)
- **Dynamics:** finite-difference discretisation of the 3-D compressible Euler equations in spherical coordinates; each scalar equation split into two coupled 1st-order ODEs
- **Time integration:** 4th-order Runge–Kutta inner loop, characteristic time `L_atm/a_0 ≈ 47 s`
- **Parallelism:** OpenMP shared-memory threading
- **Initial state:** density and dust disturbance centred on the impact site (Yucatán); standard-atmosphere temperature profile; Shapiro 1-2-1 wiggle-damping applied to all initial fields
- **Boundary conditions:**
  - Periodic in longitude (φ); 2-point Neumann at poles (θ) and outer radius
  - Bottom boundary follows the **EarthByte** late-Cretaceous topography
  - Wall reflection uses a tabulated von-Neumann two-shock model (regular vs. Mach reflection) keyed to local Mach and incidence angle, with a stability-driven cap on the reflection factor
- **Stability aids:** periodic Shapiro damping inside the time loop; value-limiting clamps on temperature and dust concentration

---

## Tracked Fields

| Symbol | Quantity | Non-dim scale |
|--------|----------|---------------|
| `r`    | density perturbation | `r_0` (kg/m³) |
| `t`    | temperature | `t_0` (K) |
| `p`    | pressure (diagnostic) | MPa, derived from `ρc²/γ` |
| `c`    | dust concentration | `c_0_land` |
| `u, v, w` | velocity components (radial, lateral, longitudinal) | `a_0` |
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
```

The `param.py` script auto-generates several `.inc`/`.pyx` files that parameterise
the model; it runs automatically as part of the build.

---

## Usage

### Command-line

```bash
./cli/yucatan cli/config_astim.xml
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
transfer file `[<bathymetry>]_ImpactSound_<N>.transfer` is written, where `N` is
the absolute step reached. To continue, set `nm_last = N` in the config and
launch again — the run will load that state and advance for another `nm` steps.

Output is written as VTK / VTS files for visualisation in ParaView.

---

## Status

Work in progress — preparing for Jupyter-notebook usage.

![Optional Text](impact_1.png)

![Optional Text](impact_2.png)

![Optional Text](impact_3.png)

---

## Author

Roger Grundmann — roger.grundmann@web.de
