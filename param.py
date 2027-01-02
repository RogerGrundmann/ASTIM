# Given a parameter definition, generates necessary C++, Python and XML bindings
# coding=utf-8

def main():
    # read the input definition
    # name, description, datatype, default
    PARAMS = {
        'common': [
            ('bathymetry_path', '', 'string', '../data/Paleotopography'),
            ('BathymetrySuffix', '', 'string', 'Ma_Golonka.xyz'),
#            ('BathymetrySuffix', '', 'string', 'Ma_smooth.xyz'),
#            ('verbose', '', 'bool', False),
            ('verbose', '', 'bool', True),
            ('output_path', 'directory where model outputs should be placed (must end in /)', 'string', 'output'),
            ('paraview_panorama_flag','flag to control if create paraview panorama', 'bool', True),
            ('panorama_real_coordinates', 'panorama on the true sphere in km, z to the north pole, wind vectors turned to match (false = original flat box of grid indices)', 'bool', True),
       ],










        'asteroid': [
            ('L_atm', 'extension of the asteroid shell in m, 20000 m/40 steps = 500 m', 'double', 20000.0),

            ('Ma', 'time slice', 'int', 66),

            ('a_0', 'speed of sound in m/s', 'double', 330.0),
            ('kappa', 'kappa, isentropic exponent ', 'double', 1.4),
            ('R_air', 'specific gas constant of air in J/(Kg * K) ', 'double', 287.1),
            ('g', 'gravitational acceleration of the earth in m/s²', 'double', 9.8066),
            ('u_0', 'annual mean of surface wind velocity in m/s, 8 m/s compare to 28.8 km/h', 'double', 8.0),
            ('t_0', 'temperature of dry air in kg/m³ at 20°C', 'double', 273.15),
            ('r_0', 'density of dry air in kg/m³ at 20°C', 'double', 1.2041),
            ('p_0', 'pressure at sea level in hPa', 'double', 1013.25),

            ('c_0_land', 'density of dust in kg/m³', 'double', 1680.0),
            ('c_0_water', 'density of water vapour in kg/m³', 'double', 0.0173),

            ('jr', 'lateral center position of density disturbance', 'int', 75),
            ('kr', 'longitudinal center position of density disturbance', 'int', 275),

# use_impact = false starts without the density / temperature pulse and without
# its dust, everything else unchanged: a control run of the background flow.

            ('use_impact', 'start with the impact pulse and its dust (false = background flow only)', 'bool', True),

# Pulse for tests (ASTIM-HEAT): pulse_type 0 = original, density and temperature raised
# together as in a sound wave, pulse_strength 1000 = peak density over background.
# 1 = warm air at normal density, 2 = warm air at normal pressure, 3 = compressed air as
# in a sound wave: pulse_strength is
# then the peak temperature excess as a share of the temperature, e.g. 0.02.

            ('pulse_strength', 'peak of the start pulse (type 0: density over background, 1 to 3: relative temperature excess)', 'double', 1000.0),
            ('pulse_type', 'start pulse: 0 = original compression, 1 = warm air at normal density, 2 = warm air at normal pressure, 3 = compressed air as in a sound wave', 'int', 0),

# Steady atmospheric circulation as a base velocity field. When true, the
# Hadley/Ferrel/polar cell profile from VelocityInitializer is laid down before
# the impact disturbance, so the density bump is advected by the basic flow.

#            ('use_basic_circulation', 'lay down a steady Hadley/Ferrel/polar cell velocity field as base flow', 'bool', False),
            ('use_basic_circulation', 'lay down a steady Hadley/Ferrel/polar cell velocity field as base flow', 'bool', True),

# Coriolis. ASTIM had no rotation at all, so a prescribed zonal jet had nothing
# to balance it and spun down with an e-folding time of ~113 s. The traditional
# approximation is used (keep only the radial component of Omega): the
# theta/phi momentum equations gain +2*Om*cos(the)*w and -2*Om*cos(the)*v.
#
# coriolis_coeff below is the NON-DIMENSIONAL 2*Omega*L/a_0. Which L is the open
# question, because the code's spherical metric is not Earth-scaled: rad runs
# 1.0 -> 2.0 in units of L_atm, so one degree of latitude is rm*dthe*L_atm =
# 349 m rather than 111 km.
#   L = L_atm    -> 2*Om*L_atm/a_0    = 8.8e-3, Rossby ~ 15  (rotation barely acts)
#   L = r_earth  -> 2*Om*r_earth/a_0  = 2.82,   Rossby ~ 0.05 (Earth-like)
# The second is the default: it is what makes rotation act on the resolved
# latitudes, and it matches what ATOM_Precipitation found when its own
# L_atm-based coefficient left the trades unregenerated (ATM_CORIOLIS_SCALE).
# coriolis_scale is a plain multiplier on top, for sweeping.

# A prescribed jet decays unless the density field is in balance with it. With
# u = v = 0 and d/dphi = 0 the theta-momentum equation of THIS model reduces to
#     dr/dtheta * t/r_c = w^2*cot(the) + C*cos(the)*w*rm
# (centrifugal + Coriolis on the left of the pressure gradient). initBalancedState
# integrates that meridionally and adds the result to r, using the same C the RHS
# uses, so the initial state satisfies the model's own equations rather than an
# externally imposed balance.

# The space derivatives of du/dt, dv/dt, dw/dt drive the density equation and the
# advective part of the wind equations. Their pressure part -t/r_c*grad(r) entered
# with the opposite sign, so density gradients grew instead of spreading as sound.
# The direct pressure force in the wind equations always had the right sign.
# use_correct_pressure_sign = true uses the sign of the first-order equations.

# The radius ran from 1.0 to 2.0 in units of L_atm, i.e. the ground lay 20 km from
# the centre and one degree was 349 m (ASTIM-METRIC). use_earth_radius = true puts
# the ground at r_earth/L_atm = 318.55, so one degree is 111 km, and scales the
# Coriolis coefficient with L_atm, the length the equations are scaled with.

            ('use_earth_radius', 'ground at r_earth from the centre, Coriolis scaled with L_atm (false = original, ground 20 km from the centre, Coriolis scaled with r_earth)', 'bool', False),

            ('use_correct_pressure_sign', 'pressure part of the acceleration derivatives (density equation, wind advection) with the sign of the momentum equations (false = original, opposite sign)', 'bool', True),

# The derivatives of the pressure force t/r_c*grad(r) treated t as constant. The
# source this leaves in the density equation is the same at all heights and drives
# air from the poles to the equator (ASTIM-POLE-LOSS). Default false = original.

            ('use_temperature_gradient', 'include the change of temperature in the derivatives of the pressure force (false = original, temperature taken as constant); needs use_correct_pressure_sign', 'bool', False),

# The solver steps the density by a stored rate dr/dt that nothing ties to the wind,
# so every small error in its equation adds up (ASTIM-RGAP, ASTIM-POLE-LOSS).
# use_continuity_rate = true sets it back to the rate the wind implies (conservation
# of mass) after every smoothing pass, i.e. every damp_interval steps.

            ('use_continuity_rate', 'set the stored density rate back to the one implied by the wind after every smoothing pass (false = original, never)', 'bool', False),
            ('continuity_interval', 'with use_continuity_rate, use_momentum_rate or use_advection_rate: reset every N time steps (0 = after every smoothing pass)', 'int', 0),

# The stored rates of the wind drift in the same way: in a blast they came to push the
# air down although no force did (ASTIM-HEAT). use_momentum_rate = true sets them back to
# the acceleration that pressure, wind and Coriolis force give, at the same steps.

            ('use_momentum_rate', 'set the stored wind rates back to the ones implied by the forces, every continuity_interval steps (false = original, never)', 'bool', False),

# And so do the stored rates of temperature and dust: with buoyancy the hottest air went on
# heating although the wind brought no heat (ASTIM-BUOYANCY). use_advection_rate = true sets
# them back to what the wind carries, - V*grad(t) and - V*grad(c) (the temperature also with
# the cooling by expansion if that is on), at the same steps.

            ('use_advection_rate', 'set the stored rates of temperature and dust back to the ones the wind gives, every continuity_interval steps (false = original, never)', 'bool', False),

# The ground level was no wall: air flowed up out of the hot ground and brought heat along
# (ASTIM-BUOYANCY). use_closed_ground = true sets the vertical wind there to zero, and
# temperature, density, dust and the wind along the ground follow the equations in the
# ground level. With use_momentum_rate the ground then no longer copies the air above.

            ('use_closed_ground', 'no air, heat or dust passes through the ground, the ground level follows the equations (false = original, ground level open)', 'bool', False),

# Behind every rock face the boundary condition sets density change, wind and stored rates to
# zero, meant for the inside of the rock. Where a mountain is one cell wide that cell is air,
# and it was held still (ASTIM-HELDAIR). use_free_mountain_air = true zeroes rock cells only.

            ('use_free_mountain_air', 'air cells beside narrow mountains move freely (false = original, they are held at zero wind and density change)', 'bool', True),

# The pressure force t/r_c*grad(r) is that of a sound wave, whose warming it contains
# through the sound speed. Air that is hot for another reason (the impact) exerts no
# force. use_thermal_pressure = true uses (1/kappa)*(t/r_c*grad(r) + grad(t)) for the
# deviation from the balanced start state (ASTIM-HEAT); it needs use_vertical_balance.
# Smoothing and the boundary conditions for t (and smoothing for r) then act on that
# deviation too. Until expansion cooling is added, sound is slower by sqrt(kappa).
# rate_limit is the limiter's bound for all stored rates; hot air needs far more than 1.

            ('use_thermal_pressure', 'pressure force of the ideal gas, with the temperature gradient, for the deviation from the balanced start state (false = original, density gradient only)', 'bool', False),
            ('rate_limit', 'bound of the limiter for the stored rates zt, zr, zu, zv, zw, zc (non-dim)', 'double', 1.0),

# use_expansion_cooling = true adds -(kappa-1)*t*div(V) to the temperature equation:
# air cools when it expands and warms when compressed. Meant for use_thermal_pressure
# = true (the original force already contains the warming of a sound wave); the two
# together give the normal speed of sound. With use_continuity_rate the stored
# temperature rate is reset along with the density rate.

            ('use_expansion_cooling', 'air cools when it expands and warms when compressed (false = original, temperature only carried by the wind)', 'bool', False),

# Second solver for strong waves (ShockSolver.h): finite volumes that conserve mass,
# momentum and energy. It contains the pressure force, the cooling by expansion and the
# Coriolis force, and holds the balanced start state exactly, so the switches of the
# wave solver, the smoothing and the cell relaxation have no effect with it. It needs
# use_vertical_balance, use_basic_circulation, use_balanced_state and nm_last = 0. Dust
# moves with the air and its total is conserved; it has no weight and does not settle.

            ('use_shock_solver', 'solve with finite volumes that conserve mass, momentum and energy, for strong waves (false = original wave solver)', 'bool', False),

# With use_buoyancy = true the finite volumes hold the true mass of the air, background
# density times 1 + r. Gravity then acts against the balanced start state: air that is
# lighter than its surroundings is pushed up, and waves grow in the thin upper air.
# In the wave solver, whose density change is that of a sound wave and does not contain
# the lightness of hot air, it adds the lift g*(t/t_start - 1) to the vertical equation
# (ASTIM-BUOYANCY). Smoothing and boundary conditions of t then act on the deviation
# from the start temperature. Rising air cools only with use_rising_air_cooling. It needs
# use_vertical_balance.

            ('use_buoyancy', 'light air is pushed up: in the wave solver a lift by the temperature above the start state, with use_shock_solver true air density at every height (false = no buoyancy)', 'bool', False),

# Rising air comes under lower pressure, expands and cools (ASTIM-BUOYANCY). The density change
# of the wave solver does not contain the expansion with height, so without this hot air stays
# lighter than its surroundings at every height. use_rising_air_cooling = true adds
# - g/cp * (t/t_start) * u to the temperature equation, cp = kappa*R/(kappa-1): 9.8 K per km for air
# as warm as its surroundings, in proportion more for hotter air; sinking air warms. It sets in with
# the lift (buoyancy_start), needs use_buoyancy, and excludes use_expansion_cooling and use_shock_solver.

            ('use_rising_air_cooling', 'with use_buoyancy in the wave solver: rising air cools by 9.8 K per km times t/t_start, sinking air warms (false = temperature only carried by the wind)', 'bool', False),

# The bound of the stored rates cuts down the blast of the impact, and would cut the lift
# as well (ASTIM-BUOYANCY). With buoyancy_start = N the lift of the wave solver sets in
# after step N, e.g. in a run resumed there with a higher rate_limit. Smoothing and boundary
# conditions of t act on the deviation from the start temperature from the beginning.

            ('buoyancy_start', 'with use_buoyancy in the wave solver: the lift sets in after this time step (0 = from the start)', 'int', 0),

# Two gaps left in the density equation after that (ASTIM-RGAP). The Coriolis
# force acts in the wind equations but was left out of the same space derivatives,
# so the density equation does not see its divergence. And the start value of dr/dt
# multiplies the divergence of the wind by r instead of the density 1 + r.
# Both default false = original.

            ('use_coriolis_derivatives', 'include the Coriolis force in the acceleration derivatives (density equation, wind advection); needs use_coriolis (false = original, left out)', 'bool', True),
            ('use_full_density_rate', 'start value of the density rate with the divergence times 1 + r (false = original, times r)', 'bool', False),

# initVelocity starts the stored wind rates zv, zw without the Coriolis force, although the
# solver steps them with it. The error stays, as nothing ties the rates to the forces later.

            ('use_coriolis_start_rates', 'start values of the wind rates dv/dt, dw/dt with the Coriolis force; needs use_coriolis (false = original, left out)', 'bool', True),

# The balanced start density varies with height, but the vertical equation has no
# gravity or buoyancy term to hold that pressure force, so the zonal-mean vertical
# wind grew steadily (ASTIM-CELLS). use_vertical_balance = true adds the constant
# opposite force. It needs use_balanced_state and use_correct_pressure_sign.

            ('use_vertical_balance', 'hold the vertical pressure force of the balanced start density by a constant opposite force (false = original, not held)', 'bool', True),

# The lid sets the density to zero vertical gradient and the ground copies the cell
# above, both against the balanced start density, which varies with height. The
# unbalanced force at both ends drained the polar air (ASTIM-POLE-LOSS).
# use_balanced_boundary = true applies the same rules to the deviation from the
# balanced density. It needs use_vertical_balance.

            ('use_balanced_boundary', 'density conditions at the lid, the ground and terrain corners act on the deviation from the balanced start density; needs use_vertical_balance (false = original, on the density change itself)', 'bool', True),

# Shapiro wiggle-damping. ATOM_Precipitation (1e59daa) identified the RADIAL
# Shapiro pass on u/v/w as the dominant jet-momentum sink - the jet's vertical
# shear is exactly what a 1-2-1 filter in i attacks. This scales that pass only;
# 1.0 reproduces the original behaviour bit-for-bit (damp_wiggles runs k, then j,
# then i, so splitting the call preserves the order), 0.0 disables it. The
# lateral/longitudinal passes and all damping of t/r/c are untouched.

            ('shapiro_radial_velocity', 'strength multiplier for the radial Shapiro pass on u/v/w (1.0 = original, 0.0 = off)', 'double', 1.0),

# The regular smoothing spreads dust and heat: about half of the plume's widening up
# to 30 s and nearly all after that (ASTIM-SMOOTHING). use_unsmoothed_dust_heat = true
# leaves temperature, dust and their stored rates out of it; density and wind are still
# smoothed. The one-time smoothing of the start state is not changed.

            ('use_unsmoothed_dust_heat', 'leave temperature and dust out of the smoothing every damp_interval steps (false = original, all fields smoothed)', 'bool', False),

# Order of the regular smoothing for dust, temperature and their rates. The 1-2-1 filter
# (2) widens the plume with every pass; from order 4 on only ripples of a few cells are
# damped, with small overshoots at most and without flux into rock (AtomUtils::filter_ripples).

            ('dust_heat_filter_order', 'order of the smoothing of dust and temperature: 2 = original 1-2-1 filter, 4, 6, ... = damps ripples only', 'int', 2),

# The time step stores its intermediate stages in the arrays the neighbouring cells read,
# and the start wind is corrected in place. A cell then sees the neighbours below, north
# and west already advanced and the others not, and the result depends on the number of
# threads (ASTIM-THREADS). use_frozen_neighbours = true reads the neighbours from a copy
# of the state, for all cells alike.

            ('use_frozen_neighbours', 'read the neighbouring cells from a copy of the state at the start of the time step, results then independent of the number of threads (false = original, from the arrays being changed)', 'bool', True),

# With frozen neighbours each cell goes through the four Runge-Kutta stages against
# neighbours held at the start of the step, which brakes every motion in proportion to
# the time step (ASTIM-STEPBRAKE). use_common_stages = true takes all cells through the
# stages together, so that the neighbours belong to the same stage. Boundary cells are
# still updated once per step. Independent of the number of threads as well.

            ('use_common_stages', 'all cells go through the four Runge-Kutta stages together, no braking by the time step (false = original, each cell on its own)', 'bool', True),

            ('use_balanced_state', 'give the initial density field the meridional structure that balances the prescribed jet', 'bool', True),

            ('use_coriolis', 'include the Coriolis force (traditional approximation)', 'bool', True),
            ('omega', 'angular velocity of the earth in rad/s', 'double', 7.29e-5),
            ('r_earth', 'mean earth radius in m, sets the Coriolis length scale', 'double', 6371000.0),
            ('coriolis_scale', 'multiplier on the Coriolis coefficient 2*omega*r_earth/a_0 (1.0 = nominal)', 'double', 1.0),

            ('tropopause_pole', 'tropopause height at the poles in m', 'double', 8000.0),
            ('tropopause_equator', 'tropopause height at the equator in m', 'double', 15000.0),

# The COSMO start profile cools all the way to the lid if nothing stops it: at
# 20 km it gives -209 C over the poles and would reach 0 K at 21.4 km. With
# use_isothermal_stratosphere the temperature is held constant above the
# tropopause and p_stat / rho continue hydrostatically on that temperature.
# false reproduces the original start profile bit for bit. Set it the same way
# for a resumed run: the background is rebuilt at every start.

            ('use_isothermal_stratosphere', 'hold the start temperature constant above the tropopause (false = original profile, cooling up to the lid)', 'bool', True),

# The original background density is p/(R T) divided once more by t_0 = 273.15,
# i.e. 273x too small (0.0043 instead of 1.18 kg/m3 at the equator surface).
# use_true_density = true gives p/(R T). The background enters only the size of
# the impact pulse and the total density that is written out, and the pulse is
# rescaled by 1/t_0, so the impact itself is unchanged. It also writes and
# prints rho in kg/m3 (the original output multiplies by r_0 and by 100).
# false reproduces the original bit for bit.

            ('use_true_density', 'background density p/(R T) in kg/m3, impact pulse unchanged (false = original, 273x too small)', 'bool', True),

# The solver carries density as a relative change r against a uniform reference
# (r_c = 1 + r). The original output adds r*r_0 to the stratified background,
# which goes negative aloft where the background is thin. With
# use_relative_density_output the total is rho_bg*(1 + r). Output only.

            ('use_relative_density_output', 'write total density as rho_bg*(1 + r) (false = original rho_bg + r*r_0); output only', 'bool', True),

# The same for the written total pressure: p = rho R T with rho = rho_bg*(1 + r)
# instead of p_stat_bg + p. Independent of the density switch. Output only.

            ('use_relative_pressure_output', 'write total pressure as R*T*rho_bg*(1 + r) (false = original p_stat_bg + p); output only', 'bool', True),

# The prescribed Hadley/Ferrel/polar cells are not a balanced steady state (a dry
# unforced meridional overturning has nothing to hold it), so they collapse into a
# single growing cell within ~100 steps. This relaxes the ZONAL MEAN of u/v back
# toward the prescribed cells each step; because only the mean is nudged (uniformly
# across longitude) the impact's departure from the mean (u_pert) is untouched.
# cell_relax_tau is the e-folding time in seconds; smaller = stronger.

            ('use_cell_relaxation', 'relax the zonal-mean meridional circulation toward the prescribed Hadley/Ferrel/polar cells so they persist', 'bool', True),
            ('cell_relax_tau', 'e-folding time in seconds for the cell relaxation (smaller = stronger; only the zonal mean is nudged, so u_pert is preserved)', 'double', 5.0),

# nm = max number of time steps per run.
# nm_last = absolute step count produced by the previous run (0 = fresh start).
# The run loops over n = nm_last+1 .. nm_last+nm and saves a transfer file
# tagged with the absolute step nm_last+nm so the next run can resume from it
# by setting nm_last to that value.

#            ('nm', 'max number of time steps per run', 'int', 100),
#            ('nm_last', 'absolute step count from previous run (0 = fresh start)', 'int', 0),
            ('nm', 'max number of time steps per run', 'int', 200),
            ('nm_last', 'absolute step count from previous run (0 = fresh start)', 'int', 100),

# Time step in units of L_atm/a_0 = 60.6 s. The smoothing runs every damp_interval
# steps, so with a larger dt it acts less often per second: keep dt*damp_interval.

            ('dt', 'time step in units of L_atm/a_0, 0.001 = 0.0606 s', 'double', 0.001),
            ('damp_interval', 'smooth all fields every N time steps (0 = never)', 'int', 10),

            ('n_print_max', 'number of time steps before printing results', 'int', 20),
            ('panorama_max', 'number of time steps before printing panorama', 'int', 100),

# Restart (transfer) files. transfer_binary picks the format:
#   true  -> [<bathymetry>]_ImpactSound_<n>.bin       binary, bit-exact, ~257 MB
#   false -> [<bathymetry>]_ImpactSound_<n>.transfer  ASCII, 8 decimals, ~364 MB
# <n> is the ABSOLUTE step, so successive runs leave a chain of restart points
# instead of overwriting each other. ImpactSoundIn prefers .bin and falls back
# to .transfer, so older ASCII restart files stay usable.
# checkpoint_interval writes an extra restart file every N steps (0 = only at
# the end of the run), so a long run can be resumed from an intermediate state
# after a crash instead of from the start.
# transfer_exact is a fallback: the RK coefficient arrays stopped being
# carry-over state once SolutionProcedureImp evaluated RK_RHS before substage 1,
# so the 12 prognostic fields now reproduce an uninterrupted run on their own.

            ('transfer_binary', 'write restart files as binary .bin instead of ASCII .transfer', 'bool', True),
            ('transfer_exact', 'also store the 18 RK coefficient arrays in the restart file (643 MB instead of 257 MB); not needed since RK_RHS is evaluated before substage 1', 'bool', False),
            ('checkpoint_interval', 'write a restart file every N steps (0 = only at the end of the run)', 'int', 0),

       ]
    }
    XML_READ_FUNCS = {
        "string": "FillStringWithElement",
        "double": "FillDoubleWithElement",
        "int": "FillIntWithElement",
        "bool": "FillBoolWithElement"
    }

    def write_cpp_defaults(filename, classname, sections):
        with open(filename, 'w') as f:
            f.write("// header files\n")
            f.write("// THIS FILE IS AUTOMATICALLY GENERATED BY param.py\n")
            f.write("// ANY CHANGES WILL BE OVERWRITTEN AT COMPILE TIME\n")
            f.write("\n")
            f.write("void %s::SetDefaultConfig() {\n" % classname)
            for section in sections:
                f.write('\n  // %s section\n' % section)
                for slug, desc, ctype, default in PARAMS[section]:
                    rhs = default
                    if ctype == 'string':
                        rhs = '"%s"' % default
                    elif ctype == 'bool':
                        if default:
                            rhs = 'true'
                        else:
                            rhs = 'false'
                    f.write('  %s = %s;\n' % (slug, rhs))
            f.write("}")

    def write_cpp_load_config(filename, classname, sections):
        with open(filename, 'w') as f:
            f.write("// config files\n")
            f.write("// THIS FILE IS AUTOMATICALLY GENERATED BY param.py\n")
            f.write("// ANY CHANGES WILL BE OVERWRITTEN AT COMPILE TIME\n")
            f.write("\n")

            for section in sections:
                f.write('\n  // %s section\n' % section)
                element_var_name = 'elem_%s' % section
                f.write('\n  if (%s) {\n' % (element_var_name))

                for slug, desc, ctype, default in PARAMS [section]:
                    func_name = XML_READ_FUNCS [ctype]
                    f.write('    Config::%s(%s, "%s", %s);\n' % (func_name, element_var_name, slug, slug))
                f.write("  }\n")

    def write_cpp_headers(filename, sections, is_extern=False):
        with open(filename, 'w') as f:
            f.write("// header files\n")
            f.write("// THIS FILE IS AUTOMATICALLY GENERATED BY param.py\n")
            f.write("// ANY CHANGES WILL BE OVERWRITTEN AT COMPILE TIME\n")
            f.write("\n")
            if is_extern:
                f.write("#include<string>\n\n")
                f.write("using namespace std;\n")
            for section in sections:
                f.write('\n// %s section\n' % section)
                for slug, desc, ctype, default in PARAMS [section]:
                    if is_extern:
                        f.write('   extern %s %s;\n' % (ctype, slug))
                    else:
                        f.write('%s %s;\n' % (ctype, slug))
            if is_extern:
                f.write("}\n")

    def write_pxi(input_filename, output_filename, substitutions):
        data = open(input_filename, 'r').read()
        indent = '    '
        for key, classname, sections in substitutions:
            rep = ''
            for section in sections:
                rep += '%s# %s section\n' % (indent, section)
                for slug, desc, ctype, default in PARAMS[section]:
                    rep += '%sproperty %s:\n' % (indent, slug)
                    rep += '%s    def __get__(%s self):\n' % (indent, classname)
                    rep += '%s        self._check_alive()\n' % indent
                    rep += '%s        return self._thisptr.%s\n' % (indent, slug)
                    rep += '%s\n' % indent
                    rep += '%s    def __set__(%s self, value):\n' % (indent, classname)
                    rep += '%s        self._check_alive()\n' % indent
                    rep += '%s        self._thisptr.%s = <%s> value\n' % (indent, slug, ctype)
                    rep += '%s\n' % indent
            data = data.replace('{{ %s }}' % key, rep)
        with open(output_filename, 'w') as f:
            f.write("""# pxi files\n""")
            f.write("# THIS FILE IS AUTOMATICALLY GENERATED BY param.py\n")
            f.write("# ANY CHANGES WILL BE OVERWRITTEN AT COMPILE TIME\n")
            f.write(data)

    def write_pxd(filename, model, sections):
        with open(filename, 'w') as f:
            # Sadly, Cython docs are incorrect on usage of 'include', so we must include a whole lot of boilerplate
            f.write("""# pxd files\n""")
            f.write("""# THIS FILE IS AUTOMATICALLY GENERATED BY param.py
# ANY CHANGES WILL BE OVERWRITTEN AT COMPILE TIME
cdef extern from "c%sModel.h":
    cppclass c%sModel:
        c%sModel() except +  # NB! std::bad_alloc will be converted to MemoryError
        void LoadConfig(const char *filename)
        void Run()
""" % (model, model, model))
            for section in sections:
                f.write('        # %s section\n' % section)

                for slug, desc, ctype, default in PARAMS [section]:
                    f.write('        %s %s\n' % (ctype, slug))

    def write_config_xml(filename, sections):
        with open(filename, 'w') as f:
            f.write("""<!-- THIS FILE IS GENERATED AUTOMATICALLY BY param.py. DO NOT EDIT. -->""")
            f.write('<astim>')
            for section in sections:
                f.write('    <%s>\n' % section)
                for slug, desc, ctype, default in PARAMS [section]:
                    if ctype == 'bool':
                        default = str(default).lower()  # Python uses True/False, C++, uses true/false
                    f.write('        <%s>%s</%s>  <!-- %s (%s) -->\n' % (slug, default, slug, desc, ctype))
                f.write('    </%s>\n' % section)
            f.write('</astim>')

    asteroid_sections = ['common', 'asteroid']

    for filename, classname, sections in [
        ('asteroid/cImpactDefaults.cpp.inc', 'cImpactModel', asteroid_sections),
   ]:
        write_cpp_defaults(filename, classname, sections)

    for filename, classname, sections in [
        ('asteroid/ImpactLoadConfig.cpp.inc', 'cImpactModel', asteroid_sections),
   ]:
        write_cpp_load_config(filename, classname, sections)

    for filename, sections in [
        ('asteroid/ImpactParams.h.inc', asteroid_sections),
   ]:
        write_cpp_headers(filename, sections)

    write_pxi('python/pyastim.pyx.template', 'python/pyastim.pyx', [
        ('impact_params', 'Impact', asteroid_sections)])

    for filename, model, sections in [
        ('python/asteroid_pxd.pxi', 'Impact', asteroid_sections),
   ]:
        write_pxd(filename, model, sections)

    for filename, sections in [
        ('python/config_astim.xml', asteroid_sections),
   ]:
        write_config_xml(filename, sections)

    for filename, sections in [
        ('cli/config_astim.xml', asteroid_sections),
   ]:
        write_config_xml(filename, sections)

    for filename, sections in [
        ('impact/config_astim.xml', asteroid_sections),
   ]:
        write_config_xml(filename, sections)

if __name__ == '__main__':
    main()
