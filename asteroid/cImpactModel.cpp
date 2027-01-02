/* Programm zur Berechnung radialer linearer Schallausbreitung 1. Ordnung
Runge-Kutta 4. Ordnung zur Lösung von Differentialgleichungen 2. Ordnung
d2p/dt2 = c2/r2 * d/dr(r2 dp/dr) + c2/(r2*sin(theta)) * d/dtheta(sin(theta) dp/dtheta)) + c2/(r2*sin2(phi)) * d2p/dphi2   */

#include "cImpactModel.h"
#include "SolutionProcedureImp.h"
#include "ShockSolver.h"
#include "InitVariables.h"
#include "BC_Imp.h"
#include "VelocityInitializer.h"

#include <cmath>
#include <memory>
#include <algorithm>

using namespace std;
using namespace tinyxml2;
using namespace AtomUtils;

cImpactModel* cImpactModel::m_model = NULL;

const double cImpactModel::pi180 = 180.0/M_PI;                          // pi180 = 57.3
const double cImpactModel::the_degree = 1.0;                            // compares to 1° step size laterally
const double cImpactModel::phi_degree = 1.0;                            // compares to 1° step size longitudinally
const double cImpactModel::dthe = the_degree / pi180; 
const double cImpactModel::dphi = phi_degree / pi180;
const double cImpactModel::dr = 0.025;                                  // 0.025 x 40 = 1.0 compares to 16 km : 40 = 400 m for 1 radial step

const double cImpactModel::the0 = 0.0;                                  // 
const double cImpactModel::phi0 = 0.0;                                  // 
const double cImpactModel::r0 = 1.0; 

cImpactModel::cImpactModel():
    has_welcome_msg_printed(false){
    // If Ctrl-C is pressed, quit
        signal(SIGINT, exit);
    // set default configuration
        SetDefaultConfig();
        m_model = this;
        rad.initArray_1D(im, 0); // radial coordinate direction
        the.initArray_1D(jm, 0); // lateral coordinate direction
        phi.initArray_1D(km, 0); // longitudinal coordinate direction
        rad.Coordinates(im, r0, dr);
        the.Coordinates(jm, the0, dthe);
        phi.Coordinates(km, phi0, dphi);
}
/*
*
*/
cImpactModel::~cImpactModel(){
    m_model = NULL;
}
/*
*
*/
#include "cImpactDefaults.cpp.inc"
/*
*
*/
void cImpactModel::LoadConfig(const char *filename){
    XMLDocument doc;
    XMLError err = doc.LoadFile(filename);
    if(err){
        doc.PrintError();
        throw std::invalid_argument("   couldn't load config file inside cImpactModel");
    }
    XMLElement *astim = doc.FirstChildElement("astim");
    if(!astim){
        return;
    }
    XMLElement* elem_common = doc.FirstChildElement("astim")->FirstChildElement("common");
    if(!elem_common){
        return;
    }
    XMLElement* elem_asteroid = doc.FirstChildElement("astim")->FirstChildElement("asteroid");
    if(!elem_asteroid){
        return;
    }
#include "ImpactLoadConfig.cpp.inc"
}
/*
*
*/
void cImpactModel::Run(){

    auto begin_total = std::chrono::high_resolution_clock::now();

    #ifdef _OPENMP
        printf("\n\n   number of processors: %d\n\n", omp_get_num_procs());

    #pragma omp parallel
        {
            printf("   thread %d of %d in \"Desktop-Dell-XPS 8960\"\n", 
                omp_get_thread_num(), omp_get_num_threads());
        }
    #else
        printf("   OpenMP is not supported\n");
    #endif
        printf("   ended\n\n");

    output_path = output_path + "-" + std::to_string(Ma);
    mkdir(output_path.c_str(), 0777);
    m_model = this;
    n = 1;
    n_print = 1;
    panorama = 1;
    time = 0.0;  // actual non-dimensional time adding the time steps

    if(!has_welcome_msg_printed)
        print_welcome_msg();

    resetArrays();    

    // Set here, not in the constructor: the config is only known now.
    if(use_earth_radius)
        rad.Coordinates(im, r_earth / L_atm, dr);

    cout.precision(6);
    cout.setf(ios::fixed);

    string bathymetry_name = std::to_string(Ma) + BathymetrySuffix;
    string bathymetry_filepath = bathymetry_path + "/" + bathymetry_name;

    std::cout << std::endl << "   Output is being written to " << output_path << std::endl;
    std::cout << "   Ma = " << Ma << std::endl;
    std::cout << "   bathymetry_path = " << bathymetry_path << std::endl;
    std::cout << "   bathymetry_filepath = " << bathymetry_filepath << std::endl << std::endl;

    BC_Imp(*this).bcMountainSurface(bathymetry_filepath);

    // nm  = max number of time steps for THIS run.
    // nm_last = absolute step count saved by the previous run (0 = fresh).
    // The loop advances n from nm_last+1 to nm_last+nm; the final state is
    // saved with the absolute step number so the next run can resume.
    const int n_target = nm_last + nm;

    // Prescribed steady circulation as the INITIAL background/base velocity
    // field. Recomputed on every startup (including resumes) because the transfer
    // file does not persist u_atm/v_atm/w_atm — the prescribed field is
    // deterministic from grid + a_0, so regenerating it reproduces the original
    // run's initial basic flow exactly. It is seeded into u/v/w by initVelocity
    // and evolves there; during the run updateBackgroundCirculation() overwrites
    // u_atm/v_atm/w_atm with the live zonal mean of that evolving field, so the
    // reported background responds to the impact rather than staying frozen.
    if(use_basic_circulation){
        init_tropopause_layers();
        VelocityInitializer(*this).compute();
        damp_wiggles(u_atm, nullptr, true, true, true);
        damp_wiggles(v_atm, nullptr, true, true, true);
        damp_wiggles(w_atm, nullptr, true, true, true);
        // Freeze the prescribed cells' zonal mean as the relaxation target. Done
        // on every startup (including resumes), before u/v/w are seeded, while
        // u_atm/v_atm still hold the prescribed field rather than the live mean.
        captureCellReference();
    }

    if(dust_heat_filter_order < 2 || dust_heat_filter_order % 2 != 0){
        std::cerr << "ERROR: dust_heat_filter_order must be 2, 4, 6, ..." << std::endl;
        std::abort();
    }

    // Radial Shapiro on the velocity family is the dominant jet-momentum sink
    // (ATOM_Precipitation 1e59daa reached the same conclusion for its trades).
    // damp_wiggles runs k, then j, then i, so issuing the horizontal pass first
    // and the radial one second preserves the original order exactly;
    // shapiro_radial_velocity = 1.0 is therefore bit-identical to the old
    // single call.
    auto damp_velocity = [&](Array& f){
        damp_wiggles(f, nullptr, false, true, true);
        if(shapiro_radial_velocity > 0.0)
            damp_wiggles(f, nullptr, true, false, false, 0.5 * shapiro_radial_velocity);
    };

    // Smoothing of t and r. With use_thermal_pressure (t also with use_buoyancy) it acts on
    // the deviation from the balanced start state: smoothing the state itself would leave a force.
    // order 2: the 1-2-1 filter; higher: filter_ripples
    auto damp_deviation = [&](Array& f, const std::vector<double>& ref, int order = 2){
        auto shift = [&](double sign){
            if(ref.empty()) return;
            #pragma omp parallel for collapse(2) schedule(static)
            for(int i = 0; i < im; i++)
                for(int j = 0; j < jm; j++)
                    for(int k = 0; k < km; k++)
                        f.x[i][j][k] += sign * ref[i*jm + j];
        };
        shift(-1.0);
        if(order == 2) damp_wiggles(f, nullptr, true, true, true);
        else filter_ripples(f, h, order);
        shift(1.0);
    };

    if(nm_last == 0){
        InitVariables iv(*this);

        iv.initTemperatureData();
        iv.initVerticalBalance();
        damp_deviation(t, t_ref);

        iv.initDisturbance();
        if(pulse_type == 0){                                            // the test pulses are smooth and must keep their balance
            damp_deviation(t, t_ref);
            damp_wiggles(r,   nullptr, true, true, true);
        }

        iv.initDust();
        damp_wiggles(c,   nullptr, true, true, true);

        // Must come after initDisturbance (which ASSIGNS r) and before
        // initVelocity, whose predictor reads the density gradient.
        if(use_basic_circulation && use_balanced_state)
            iv.initBalancedState();

        iv.initVelocity();
        damp_velocity(u);
        damp_velocity(v);
        damp_velocity(w);

        n = 1;
    } else {
        ImpactSoundIn(bathymetry_name, nm_last);
        n = nm_last + 1;

        // The hydrostatic background is frozen at init and is a function of the
        // grid alone, so it is not carried in the transfer file — rebuild it
        // here without touching the loaded prognostic state. Leaving it at the
        // resetArrays() zero made every resumed run report p_stat and rho as
        // the bare perturbation, i.e. ~1013 hPa and ~1.2 kg/m³ too low.
        InitVariables(*this).initHydrostaticBackground(false);
        InitVariables(*this).initVerticalBalance();
    }

    if(use_buoyancy && t_ref.empty()){
        std::cerr << "ERROR: use_buoyancy needs use_vertical_balance, use_basic_circulation and "
                     "use_balanced_state" << std::endl;
        std::abort();
    }

    if(use_rising_air_cooling && (!use_buoyancy || use_shock_solver || use_expansion_cooling)){
        std::cerr << "ERROR: use_rising_air_cooling needs use_buoyancy, without use_shock_solver and "
                     "use_expansion_cooling" << std::endl;
        std::abort();
    }

    MachNumber();

    // The finite volumes have their own walls. They read the start state here, because
    // the mountain boundary conditions below overwrite the pulse in air next to land.
    std::unique_ptr<ShockSolver> shock;
    if(use_shock_solver){
        if(r_ref.empty() || nm_last != 0){
            std::cerr << "ERROR: use_shock_solver needs use_vertical_balance, use_basic_circulation, "
                         "use_balanced_state and nm_last = 0" << std::endl;
            std::abort();
        }
        shock.reset(new ShockSolver(*this));
    }

    // Boundary conditions belong to a fresh initial condition only. A state
    // read back from a transfer file has already been through them inside the
    // time loop, and the topography BCs are NOT idempotent: re-applying them
    // moves ~6% of the cells by O(0.1-2) before the first step is even taken,
    // which is what used to make a resumed run drift off the trajectory of the
    // equivalent uninterrupted run.
    if(nm_last == 0){
        BC_Imp(*this).bcRadius();
        BC_Imp(*this).bcTheta();
        BC_Imp(*this).bcPhi();

        BC_Imp(*this).bcMountReflection();
        BC_Imp(*this).bcMountCorners();
        BC_Imp(*this).bcMountInterior();
    }

//    goto Printout;

    if(use_closed_ground && !shock) closeGround(false);

    while(n <= n_target){

        auto begin = std::chrono::high_resolution_clock::now();

        // The solver steps only the change of the lift, so its value goes into the stored
        // rate of the vertical wind once when it sets in; likewise the cooling of rising air.
        if(buoyancy_start > 0 && n == buoyancy_start + 1) addLiftToRate();

        if(shock) shock->step();
        else {
            SolutionProcedureImp(*this).run();                              // solving 2. order differential equations by the 4.step Runge-Kutta solver

            // Sanitise + clamp BEFORE bc / damping: Inf or NaN that escaped the RK
            // step gets smeared into neighbours by Shapiro damping and by the bc
            // extrapolation otherwise, which makes the failure spread instead of
            // staying confined. Cleaning first keeps the rest of the step honest.
            ValueLimitationImp();

            BC_Imp(*this).bcRadius();
            BC_Imp(*this).bcTheta();
            BC_Imp(*this).bcPhi();

            BC_Imp(*this).bcMountReflection();
            BC_Imp(*this).bcMountCorners();
            BC_Imp(*this).bcMountInterior();

            // Periodic Shapiro wiggle-damping: suppresses 2-Δx oscillations that
            // accumulate near the CFL ceiling without changing physical wave speed.
            // Tune damp_interval down (more aggressive) if running near dt = CFL_max.
            // damp_interval = 15 at dt = 0.001 caused explosions.
            const bool smooth_now = (damp_interval > 0) && (n % damp_interval == 0);
            if(smooth_now){
                // The filter spreads dust and heat by 0.25 cells^2 per pass, most of the
                // plume's late widening (ASTIM-SMOOTHING). use_unsmoothed_dust_heat leaves
                // t, c and their stored rates out; density and wind are always smoothed.
                // dust_heat_filter_order > 2 takes a filter for them that damps only ripples.
                const std::vector<double> none;
                if(!use_unsmoothed_dust_heat) damp_deviation(t, t_ref, dust_heat_filter_order);
                damp_deviation(r, r_ref);
                if(!use_unsmoothed_dust_heat) damp_deviation(c, none, dust_heat_filter_order);
                damp_velocity(u);
                damp_velocity(v);
                damp_velocity(w);
                // Damp the z* time-derivative shadows too. The forcings ft/fr
                // depend on dudt/dvdt/dwdt = zu/zv/zw, so undamped z* wiggles
                // turn into a feedback loop that drives zr / zt extreme under
                // asymmetric advection. Damping them at the same cadence as the
                // primary fields breaks the loop.
                if(!use_unsmoothed_dust_heat) damp_deviation(zt, none, dust_heat_filter_order);
                damp_wiggles(zr, nullptr, true, true, true);
                if(!use_unsmoothed_dust_heat) damp_deviation(zc, none, dust_heat_filter_order);
                damp_velocity(zu);
                damp_velocity(zv);
                damp_velocity(zw);
            }

            const bool reset_now = continuity_interval > 0 ? n % continuity_interval == 0 : smooth_now;
            if(use_continuity_rate && reset_now) resetDensityRate();
            if(use_momentum_rate && reset_now) resetWindRates();
            if(use_advection_rate && reset_now) resetAdvectionRates();

            // Hold the prescribed Hadley/Ferrel/polar cells against their natural
            // collapse by relaxing the zonal-mean meridional flow toward them. Runs
            // every step; touches only the mean, so the impact response is preserved.
            relaxCellsToReference();

            if(use_closed_ground) closeGround(true);
        }

        MachNumber();
        Residuum();

        initMsg();
        printMinMax();

        if(n_print == n_print_max){
            writeData(bathymetry_name, output_path, n);
            n_print = 0;
        }

        // Restart checkpoints keep their own cadence, independent of the
        // ParaView print interval, so a long run can be picked up from the last
        // checkpoint after a crash. The terminal step is saved after the loop.
        if((checkpoint_interval > 0) && (n % checkpoint_interval == 0) && (n != n_target)){
            ImpactSoundOut(bathymetry_name, n);
        }

        n++;
        n_print++;
        panorama++;
        time = time + dt;
        time_step = time * L_atm/a_0;
        space_step = time_step * a_0;
        if(n > n_target) break;

        auto end = std::chrono::high_resolution_clock::now();
        auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
        printf("\n time measured: %.3f seconds for one time step\n", elapsed.count() * 1e-9);

    }  // end while

//    Printout:
    // Final transfer-file save at the absolute target step.
    n = n_target;
    printMinMax();
    writeData(bathymetry_name, output_path, n);


    auto end_total = std::chrono::high_resolution_clock::now();
    auto elapsed_total = std::chrono::duration_cast<std::chrono::nanoseconds>(end_total - begin_total);


    printf("\n total time measured: %.3f seconds for nm = %i time steps (absolute step %i)\n",
           elapsed_total.count() * 1e-9, nm, n_target);

    cout << "\n     successfully terminated Asteroid Impact code for time-slice    Ma = " << Ma
        << endl << "     reached absolute step " << n_target
        << " (this run advanced nm = " << nm << " steps from nm_last = " << nm_last << ")" << endl
        << "     to continue, set nm_last = " << n_target << " in config" << endl << endl;

    cout << "***** end of the C++-program for the 3D linear sound propagation of 2. order *****";
    cout << endl;

    return;
}
/*
*
*/
// ----------------------------------------------------------------------------
// updateBackgroundCirculation
//
// The prescribed jet is only the INITIAL state of u_atm/v_atm/w_atm — it is
// seeded into u/v/w at init and then evolves there under the full nonlinear RHS,
// fully two-way coupled with the impact (the circulation advects the impact; the
// impact deforms the circulation). This routine keeps the *background* the model
// reports in step with that evolution by redefining it as the zonal mean of the
// live total field:
//
//     u_atm(i,j,*) = mean_k u(i,j,k)          (likewise v_atm, w_atm)
//
// so the impact response written to file, u_pert = u - u_atm, is the departure
// from a mean that has itself responded to the impact, not from a frozen jet.
//
// The mean is taken over the 360 distinct meridians k = 0 .. km-2; k = km-1 is
// the wrap-around duplicate of k = 0 and is excluded so it is not counted twice.
// The result is a zonally symmetric field, written into every k.
// ----------------------------------------------------------------------------
void cImpactModel::updateBackgroundCirculation(){
    const int nk = km - 1;                          // distinct meridians (phi periodic)

    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            double us = 0.0, vs = 0.0, ws = 0.0;
            for(int k = 0; k < nk; k++){
                us += u.x[i][j][k];
                vs += v.x[i][j][k];
                ws += w.x[i][j][k];
            }
            const double um = us / (double)nk;
            const double vm = vs / (double)nk;
            const double wm = ws / (double)nk;
            for(int k = 0; k < km; k++){
                u_atm.x[i][j][k] = um;
                v_atm.x[i][j][k] = vm;
                w_atm.x[i][j][k] = wm;
            }
        }
    }
    return;
}
/*
*
*/
// ----------------------------------------------------------------------------
// captureCellReference
//
// Freeze the zonal mean of the prescribed cells (u_atm/v_atm as laid down by
// VelocityInitializer) into u_cell_ref/v_cell_ref, the target the relaxation
// pulls the live mean back toward. Averaged over the km-1 distinct meridians
// and written into every k (constant in longitude).
// ----------------------------------------------------------------------------
void cImpactModel::captureCellReference(){
    const int nk = km - 1;
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            double us = 0.0, vs = 0.0;
            for(int k = 0; k < nk; k++){
                us += u_atm.x[i][j][k];
                vs += v_atm.x[i][j][k];
            }
            const double um = us / (double)nk;
            const double vm = vs / (double)nk;
            for(int k = 0; k < km; k++){
                u_cell_ref.x[i][j][k] = um;
                v_cell_ref.x[i][j][k] = vm;
            }
        }
    }
    return;
}
/*
*
*/
// ----------------------------------------------------------------------------
// relaxCellsToReference
//
// Newtonian relaxation of the meridional circulation toward the prescribed
// cells. A dry unforced overturning is not a steady state, so the prescribed
// Hadley/Ferrel/polar cells collapse within ~100 steps; this nudges them back.
//
// Only the ZONAL MEAN of u/v is relaxed, applied as a uniform shift across all
// longitudes at each (i,j):
//     u(i,j,k) += alpha * ( u_cell_ref(i,j) - mean_k u(i,j,.) )
// so the departure from the mean — the impact response u_pert — is preserved
// exactly. w (the zonal jet) is left to the density balance that already holds
// it. alpha = dt_phys / tau, with dt_phys = dt * L_atm / a_0.
// ----------------------------------------------------------------------------
void cImpactModel::relaxCellsToReference(){
    if(!use_cell_relaxation || cell_relax_tau <= 0.0) return;

    const int nk = km - 1;
    double alpha = (dt * L_atm / a_0) / cell_relax_tau;   // fraction relaxed per step
    if(alpha > 1.0) alpha = 1.0;

    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            double us = 0.0, vs = 0.0;
            for(int k = 0; k < nk; k++){
                us += u.x[i][j][k];
                vs += v.x[i][j][k];
            }
            const double du = alpha * (u_cell_ref.x[i][j][0] - us / (double)nk);
            const double dv = alpha * (v_cell_ref.x[i][j][0] - vs / (double)nk);
            for(int k = 0; k < km; k++){
                u.x[i][j][k] += du;
                v.x[i][j][k] += dv;
                un.x[i][j][k] = u.x[i][j][k];
                vn.x[i][j][k] = v.x[i][j][k];
            }
        }
    }
    return;
}
/*
*
*/
/*
    r.printArray(im,jm,km);
    u.printArray(im, jm, km, a_0);
    fr.printArray(im,jm,km);
    fu.printArray(im,jm,km);
    zr.printArray(im,jm,km);
    zu.printArray(im,jm,km);
    dzr.printArray(im,jm,km);
    dzu.printArray(im,jm,km);
*/
/*
*
*/
// ----------------------------------------------------------------------------
// init_tropopause_layers
// Populate tropopause_layers[j] (length jm) with the radial index of the
// tropopause at latitude row j. The height varies symmetrically pole→equator
// per Versiera di Agnesi (a³/(a² + x²)), driven by tropopause_pole and
// tropopause_equator. Layer index = round(height / layer_height_per_index).
// ----------------------------------------------------------------------------
void cImpactModel::init_tropopause_layers(){
    tropopause_layers.assign(jm, 0);

    const int j_max  = jm - 1;
    const int j_half = j_max / 2;

    // Pick the parameter x_max so that Agnesi(tropopause_equator, x_max) ==
    // tropopause_pole. The Versiera of half-width tropopause_equator falls
    // from its peak (=tropopause_equator) to tropopause_pole at this x.
    const double x_max = tropopause_equator
        * std::sqrt(tropopause_equator / tropopause_pole - 1.0);

    const double dh = L_atm / (double)il;              // m per radial step

    for(int j = 0; j <= j_half; j++){
        const double x = x_max * (double)(j_half - j) / (double)j_half;
        const double h = AtomUtils::Agnesi(x, tropopause_equator);      // a³/(a²+x²)
        int layer = (int)std::round(h / dh);
        if(layer < 0)      layer = 0;
        if(layer > im - 1) layer = im - 1;
        tropopause_layers[j]         = layer;
        tropopause_layers[j_max - j] = layer;
    }
}
/*
*
*/
void cImpactModel::resetArrays(){
    h.initArray(im, jm, km, 0.0);

    Mach.initArray(im, jm, km, 0.0);
    velocity.initArray(im, jm, km, 0.0);
    speed_sound.initArray(im, jm, km, 1.0);

    t.initArray(im, jm, km, 0.0);
    r.initArray(im, jm, km, 0.0);
    p.initArray(im, jm, km, 0.0);
    p_stat.initArray(im, jm, km, 0.0);
    rho.initArray(im, jm, km, 0.0);

    p_stat_bg.initArray(im, jm, km, 0.0);
    rho_bg.initArray(im, jm, km, 0.0);

    u_atm.initArray(im, jm, km, 0.0);
    v_atm.initArray(im, jm, km, 0.0);
    w_atm.initArray(im, jm, km, 0.0);
    u_cell_ref.initArray(im, jm, km, 0.0);
    v_cell_ref.initArray(im, jm, km, 0.0);

    u.initArray(im, jm, km, 0.0);
    v.initArray(im, jm, km, 0.0);
    w.initArray(im, jm, km, 0.0);
    c.initArray(im, jm, km, 0.0);

    tn.initArray(im, jm, km, 0.0);
    rn.initArray(im, jm, km, 0.0);
    un.initArray(im, jm, km, 0.0);
    vn.initArray(im, jm, km, 0.0);
    wn.initArray(im, jm, km, 0.0);
    cn.initArray(im, jm, km, 0.0);

    zt.initArray(im, jm, km, 0.0);
    zr.initArray(im, jm, km, 0.0);
    zu.initArray(im, jm, km, 0.0);
    zv.initArray(im, jm, km, 0.0);
    zw.initArray(im, jm, km, 0.0);
    zc.initArray(im, jm, km, 0.0);

    ztn.initArray(im, jm, km, 0.0);
    zrn.initArray(im, jm, km, 0.0);
    zun.initArray(im, jm, km, 0.0);
    zvn.initArray(im, jm, km, 0.0);
    zwn.initArray(im, jm, km, 0.0);
    zcn.initArray(im, jm, km, 0.0);

    ft.initArray(im, jm, km, 0.0);
    fr.initArray(im, jm, km, 0.0);
    fu.initArray(im, jm, km, 0.0);
    fv.initArray(im, jm, km, 0.0);
    fw.initArray(im, jm, km, 0.0);
    fc.initArray(im, jm, km, 0.0);

    K_t.initArray(im, jm, km, 0.0);
    K_r.initArray(im, jm, km, 0.0);
    K_u.initArray(im, jm, km, 0.0);
    K_v.initArray(im, jm, km, 0.0);
    K_w.initArray(im, jm, km, 0.0);
    K_c.initArray(im, jm, km, 0.0);

    K_dt.initArray(im, jm, km, 0.0);
    K_dr.initArray(im, jm, km, 0.0);
    K_du.initArray(im, jm, km, 0.0);
    K_dv.initArray(im, jm, km, 0.0);
    K_dw.initArray(im, jm, km, 0.0);
    K_dc.initArray(im, jm, km, 0.0);

    residuum.initArray(im, jm, km, 0.0);
    aux.initArray(im, jm, km, 0.0);
    return;
}
/*
*
*/
void cImpactModel::Residuum(){
    cout << endl << "      ASTIM: Residuum begin ......................." << endl;
    double dr2 = 2.0 * dr;
    double dthe2 = 2.0 * dthe;
    double dphi2 = 2.0 * dphi;
    double rm = 0.0, sinthe = 0.0, rmsinthe = 0.0, tathe = 0.0;
//    double drdr = 0.0, drdthe = 0.0, drdphi = 0.0, 
     double   dudr = 0.0, dvdthe = 0.0, dwdphi = 0.0;

//    #pragma omp parallel for
    for(int j = 1; j < jm-1; j++){
        // Same polar clamp as the RHS and the initialiser, so the residuum
        // diagnostic is computed with the metric the solver actually uses
        // rather than the unclamped one.
        sinthe = std::max(0.4, sin(the.z[j]));
        tathe = sinthe / cos(the.z[j]);

        for(int k = 1; k < km-1; k++){
            for(int i = 1; i < im-1; i++){
                rm = rad.z[i];
                rmsinthe = rm * sinthe;
/*
                drdr = (r.x[i+1][j][k] - r.x[i-1][j][k])/dr2;
                drdthe = (r.x[i][j+1][k] - r.x[i][j-1][k])/dthe2;
                drdphi = (r.x[i][j][k+1] - r.x[i][j][k-1])/dphi2;
*/
                dudr = (u.x[i+1][j][k] - u.x[i-1][j][k])/dr2;
                dvdthe = (v.x[i][j+1][k] - v.x[i][j-1][k])/dthe2;
                dwdphi = (w.x[i][j][k+1] - w.x[i][j][k-1])/dphi2;
/*
                residuum.x[i][j][k] = - r.x[i][j][k]/rm // compressible
                    * (2.0 * u.x[i][j][k] 
                    + rm * dudr + v.x[i][j][k]/tathe 
                    + dvdthe + dwdphi/sinthe)
                    - u.x[i][j][k] * drdr
                    - v.x[i][j][k]/rm * drdthe
                    - w.x[i][j][k]/rmsinthe * drdphi;
*/
                residuum.x[i][j][k] = 
                    2.0 * u.x[i][j][k]/rm + dudr // incompressible
                    + v.x[i][j][k]/(rm * tathe) + dvdthe/rm 
                    + dwdphi/(rmsinthe);
            }
        }
    }

    cout << "      ASTIM: Residuum end ......................." << endl;
    return;
}
void cImpactModel::freezeNeighbours(int f, const Array& a){
    Array& b = nb_state[f];
    if(!b.x) b.initArray(im, jm, km, 0.0);
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++)
            std::copy(a.x[i][j], a.x[i][j] + km, b.x[i][j]);
}
/*
*
*/
void cImpactModel::restoreVariables(double coeff){

    // Only refresh interior cells: the RK loop in SolutionProcedureImp::run
    // updates *n on i=1..im-2, j=1..jm-2, k=1..km-2 only. Touching the boundary
    // cells here used to overwrite the initial-condition values (e.g. t at i=0)
    // with the still-zero *n shadow, collapsing the surface temperature to 0 K.
    // Boundary cells are now left untouched here and refreshed by the bc*
    // routines after the time step.
//    #pragma omp parallel for
    for(int i = 1; i < im-1; i++){
        for(int j = 1; j < jm-1; j++){
            for(int k = 1; k < km-1; k++){

                t.x[i][j][k] = coeff * tn.x[i][j][k];
                r.x[i][j][k] = coeff * rn.x[i][j][k];
                u.x[i][j][k] = coeff * un.x[i][j][k];
                v.x[i][j][k] = coeff * vn.x[i][j][k];
                w.x[i][j][k] = coeff * wn.x[i][j][k];
                c.x[i][j][k] = coeff * cn.x[i][j][k];

                zt.x[i][j][k] = coeff * ztn.x[i][j][k];
                zr.x[i][j][k] = coeff * zrn.x[i][j][k];
                zu.x[i][j][k] = coeff * zun.x[i][j][k];
                zv.x[i][j][k] = coeff * zvn.x[i][j][k];
                zw.x[i][j][k] = coeff * zwn.x[i][j][k];
                zc.x[i][j][k] = coeff * zcn.x[i][j][k];
            }
        }
    }
}
/*
*
*/
void cImpactModel::MachNumber(){
    cout << endl << "      ASTIM: MachNumber begin ......................." << endl;

    // 1 MPa = 1e6 Pa = 1e4 hPa.  p (MPa) → p (hPa) via *1e4 so it can be
    // added to p_stat_bg, which is stored in hPa.
    constexpr double MPa_to_hPa = 1.0e4;
    const double to_kgm3 = use_true_density ? 1.0 : t_0;

    #pragma omp parallel for
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < km; k++){

                velocity.x[i][j][k] = sqrt(u.x[i][j][k] * u.x[i][j][k]
                                         + v.x[i][j][k] * v.x[i][j][k]
                                         + w.x[i][j][k] * w.x[i][j][k]) * a_0;  // |V| in m/s

                speed_sound.x[i][j][k] = sqrt(kappa * R_air * fabs(t.x[i][j][k] * t_0));

                Mach.x[i][j][k] = velocity.x[i][j][k]/speed_sound.x[i][j][k];

                p.x[i][j][k] = 1.0e-6 * speed_sound.x[i][j][k]
                    * speed_sound.x[i][j][k] * r.x[i][j][k] * r_0 / kappa;  // p = ρc²/γ in MPa

                // Live total fields, mirroring how t already carries the full
                // temperature: rebuild rho and p_stat each iteration as the
                // hydrostatic background plus the perturbation. This stops
                // them from "vanishing" — i.e. lagging behind as the impact
                // wave moves through — and makes them comparable to t.

                // r is relative to a uniform reference (the solver uses 1 + r),
                // so the switch applies it as a factor on the local background.
                rho.x[i][j][k]    = use_relative_density_output
                                  ? rho_bg.x[i][j][k] * (1.0 + r.x[i][j][k])
                                  : rho_bg.x[i][j][k] + r.x[i][j][k] * r_0;

                // Ideal gas on the same total density; to_kgm3 undoes the extra
                // 1/t_0 of the original background density.
                p_stat.x[i][j][k] = use_relative_pressure_output
                                  ? rho_bg.x[i][j][k] * to_kgm3 * (1.0 + r.x[i][j][k])
                                    * R_air * t.x[i][j][k] * t_0 * 1.0e-2   // Pa -> hPa
                                  : p_stat_bg.x[i][j][k] + p.x[i][j][k] * MPa_to_hPa;
            }  // end k
        }  // end j
    }  // end i

    cout << "      ASTIM: MachNumber end ......................." << endl;
    return;
}
/*
*
*/
void cImpactModel::thermalForce(int i, int j, int k, double& fr, double& fthe, double& fphi){
    // New force minus the original -t/r_c*grad(r), for r' = r - r_ref, t' = t - t_ref:
    //   (1 - 1/kappa) * t/r_c * grad(r') - (1/kappa) * grad(t')
    const double g   = 1.0 / kappa;
    const double A   = (1.0 - g) * t.x[i][j][k] / (1.0 + r.x[i][j][k]);
    const double rm  = rad.z[i];
    const double rms = rm * std::max(0.4, sin(the.z[j]));
    auto R = [&](int a, int b, int c){ return r.x[a][b][c] - r_ref[a*jm + b]; };
    auto T = [&](int a, int b, int c){ return t.x[a][b][c] - t_ref[a*jm + b]; };
    fr   = (A * (R(i+1,j,k) - R(i-1,j,k)) - g * (T(i+1,j,k) - T(i-1,j,k))) / (2.0 * dr);
    fthe = (A * (R(i,j+1,k) - R(i,j-1,k)) - g * (T(i,j+1,k) - T(i,j-1,k))) / (2.0 * dthe * rm);
    fphi = (A * (R(i,j,k+1) - R(i,j,k-1)) - g * (T(i,j,k+1) - T(i,j,k-1))) / (2.0 * dphi * rms);
}
/*
*
*/
void cImpactModel::addLiftToRate(){
    if(!lift_on()) return;
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 1; i < im-1; i++)
        for(int j = 1; j < jm-1; j++)
            for(int k = 1; k < km-1; k++)
                if(h.x[i][j][k] != 1.0){
                    zu.x[i][j][k] += buoyancy(i, j, k);
                    zt.x[i][j][k] -= riseCooling(i, j, k);
                }
}
/*
*
*/
void cImpactModel::resetDensityRate(){
    // dr/dt = - (1 + r) div(V) - V * grad(r), with the solver's metric and clamp.
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 1; i < im-1; i++){
        for(int j = 1; j < jm-1; j++){
            const double rm       = rad.z[i];
            const double sinthe   = std::max(0.4, sin(the.z[j]));
            const double cotthe   = cos(the.z[j]) / sinthe;
            const double rmsinthe = rm * sinthe;
            for(int k = 1; k < km-1; k++){
                if(h.x[i][j][k] == 1.0) continue;
                const double div =
                      (u.x[i+1][j][k] - u.x[i-1][j][k]) / (2.0 * dr)
                    + (2.0 * u.x[i][j][k] + v.x[i][j][k] * cotthe) / rm
                    + (v.x[i][j+1][k] - v.x[i][j-1][k]) / (2.0 * dthe * rm)
                    + (w.x[i][j][k+1] - w.x[i][j][k-1]) / (2.0 * dphi * rmsinthe);
                const double adv =
                      u.x[i][j][k] * (r.x[i+1][j][k] - r.x[i-1][j][k]) / (2.0 * dr)
                    + v.x[i][j][k] * (r.x[i][j+1][k] - r.x[i][j-1][k]) / (2.0 * dthe * rm)
                    + w.x[i][j][k] * (r.x[i][j][k+1] - r.x[i][j][k-1]) / (2.0 * dphi * rmsinthe);
                zr.x[i][j][k]  = - (1.0 + r.x[i][j][k]) * div - adv;
                zrn.x[i][j][k] = zr.x[i][j][k];
                if(!use_expansion_cooling) continue;
                zt.x[i][j][k]  = - (kappa - 1.0) * t.x[i][j][k] * div
                    - u.x[i][j][k] * (t.x[i+1][j][k] - t.x[i-1][j][k]) / (2.0 * dr)
                    - v.x[i][j][k] * (t.x[i][j+1][k] - t.x[i][j-1][k]) / (2.0 * dthe * rm)
                    - w.x[i][j][k] * (t.x[i][j][k+1] - t.x[i][j][k-1]) / (2.0 * dphi * rmsinthe);
                ztn.x[i][j][k] = zt.x[i][j][k];
            }
        }
    }
}
/*
*
*/
void cImpactModel::resetAdvectionRates(){
    // dt/dt = - V * grad(t), dc/dt = - V * grad(c), with the solver's metric and clamp;
    // with use_expansion_cooling also - (kappa-1) * t * div(V), with use_rising_air_cooling
    // the cooling of rising air.
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 1; i < im-1; i++){
        for(int j = 1; j < jm-1; j++){
            const double rm       = rad.z[i];
            const double sinthe   = std::max(0.4, sin(the.z[j]));
            const double cotthe   = cos(the.z[j]) / sinthe;
            const double rmsinthe = rm * sinthe;
            for(int k = 1; k < km-1; k++){
                if(h.x[i][j][k] == 1.0) continue;
                const double uu = u.x[i][j][k], vv = v.x[i][j][k], ww = w.x[i][j][k];
                auto D_r   = [&](const Array& f){ return (f.x[i+1][j][k] - f.x[i-1][j][k]) / (2.0 * dr); };
                auto D_the = [&](const Array& f){ return (f.x[i][j+1][k] - f.x[i][j-1][k]) / (2.0 * dthe * rm); };
                auto D_phi = [&](const Array& f){ return (f.x[i][j][k+1] - f.x[i][j][k-1]) / (2.0 * dphi * rmsinthe); };
                auto adv   = [&](const Array& f){ return uu * D_r(f) + vv * D_the(f) + ww * D_phi(f); };
                zt.x[i][j][k] = - adv(t);
                if(use_expansion_cooling)
                    zt.x[i][j][k] -= (kappa - 1.0) * t.x[i][j][k]
                        * (D_r(u) + (2.0 * uu + vv * cotthe) / rm + D_the(v) + D_phi(w));
                zt.x[i][j][k] -= riseCooling(i, j, k);
                zc.x[i][j][k]  = - adv(c);
                ztn.x[i][j][k] = zt.x[i][j][k];
                zcn.x[i][j][k] = zc.x[i][j][k];
            }
        }
    }
}
/*
*
*/
void cImpactModel::closeGround(bool advance){
    for(int j = 0; j < jm; j++)
        for(int k = 0; k < km; k++)
            if(h.x[0][j][k] != 1.0) u.x[0][j][k] = un.x[0][j][k] = zu.x[0][j][k] = zun.x[0][j][k] = 0.0;
    if(!advance) return;

    // The equations of the interior with u = 0. du/dr = u(1)/dr takes from the half cell at
    // the wall what the centred differences above it gain, so mass and heat are kept.
    const bool thermal = !r_ref.empty();
    const std::vector<double>& R0 = thermal ? r_ref : r_bal;
    const double g   = 1.0 / kappa;
    const double cor = use_coriolis ? get_coriolis_coeff() : 0.0;
    const double rm  = rad.z[0];
    Array* const X[5]  = { &t,   &r,   &c,   &v,   &w };
    Array* const Z[5]  = { &zt,  &zr,  &zc,  &zv,  &zw };
    Array* const Xn[5] = { &tn,  &rn,  &cn,  &vn,  &wn };
    Array* const Zn[5] = { &ztn, &zrn, &zcn, &zvn, &zwn };
    #pragma omp parallel for schedule(static)
    for(int j = 1; j < jm-1; j++){
        const double sinthe   = std::max(0.4, sin(the.z[j]));
        const double cotthe   = cos(the.z[j]) / sinthe;
        const double cor_v    = cor * cos(the.z[j]);
        const double rmsinthe = rm * sinthe;
        for(int k = 1; k < km-1; k++){
            if(h.x[0][j][k] == 1.0) continue;
            const double vv = v.x[0][j][k], ww = w.x[0][j][k];
            const double a  = t.x[0][j][k] / (1.0 + r.x[0][j][k]);
            auto D_the = [&](const Array& f){ return (f.x[0][j+1][k] - f.x[0][j-1][k]) / (2.0 * dthe * rm); };
            auto D_phi = [&](const Array& f){ return (f.x[0][j][k+1] - f.x[0][j][k-1]) / (2.0 * dphi * rmsinthe); };
            auto adv   = [&](const Array& f){ return vv * D_the(f) + ww * D_phi(f); };
            // Pressure force on the deviation from the start state; rock is a closed wall.
            auto diff  = [&](const Array& f, const std::vector<double>& ref, int dj, int dk){
                auto dev = [&](int s){
                    const int jj = j + s*dj, kk = k + s*dk;
                    if(h.x[0][jj][kk] == 1.0) return f.x[0][j][k] - (ref.empty() ? 0.0 : ref[j]);
                    return f.x[0][jj][kk] - (ref.empty() ? 0.0 : ref[jj]);
                };
                return dev(1) - dev(-1);
            };
            auto force = [&](int dj, int dk){
                const double d_r = a * diff(r, R0, dj, dk);
                return thermal ? - g * (d_r + diff(t, t_ref, dj, dk)) : - d_r;
            };
            const double ref_the = R0.empty() ? 0.0 : (R0[j+1] - R0[j-1]) / (2.0 * dthe * rm);
            const double div = u.x[1][j][k] / dr + vv * cotthe / rm + D_the(v) + D_phi(w);
            zt.x[0][j][k] = - adv(t) - (use_expansion_cooling ? (kappa - 1.0) * t.x[0][j][k] * div : 0.0);
            zr.x[0][j][k] = - adv(r) - (1.0 + r.x[0][j][k]) * div;
            zc.x[0][j][k] = - adv(c);
            zv.x[0][j][k] = - adv(v) + ww*ww*cotthe / rm - a * ref_the + cor_v * ww
                            + force(1, 0) / (2.0 * dthe * rm);
            zw.x[0][j][k] = - adv(w) - vv*ww*cotthe / rm - cor_v * vv
                            + force(0, 1) / (2.0 * dphi * rmsinthe);
        }
    }
    #pragma omp parallel for schedule(static)
    for(int j = 1; j < jm-1; j++)
        for(int k = 1; k < km-1; k++){
            if(h.x[0][j][k] == 1.0) continue;
            for(int q = 0; q < 5; q++){
                X[q]->x[0][j][k] += dt * Z[q]->x[0][j][k];
                Xn[q]->x[0][j][k] = X[q]->x[0][j][k];
                Zn[q]->x[0][j][k] = Z[q]->x[0][j][k];
            }
        }
}
/*
*
*/
void cImpactModel::resetWindRates(){
    // Momentum equation as in InitVariables::initVelocity, with the solver's Coriolis terms.
    // Ground and rock are closed walls for the pressure force: the deviation from the
    // balanced start state has no gradient into them. Their stored values are not used:
    // the ground keeps its start values, rock holds the reflection table's.
    const bool thermal = !r_ref.empty();
    const std::vector<double>& R0 = thermal ? r_ref : r_bal;
    const double g = 1.0 / kappa;
    const double cor = use_coriolis ? get_coriolis_coeff() : 0.0;
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 1; i < im-1; i++){
        for(int j = 1; j < jm-1; j++){
            const double rm       = rad.z[i];
            const double sinthe   = std::max(0.4, sin(the.z[j]));
            const double cotthe   = cos(the.z[j]) / sinthe;
            const double cor_v    = cor * cos(the.z[j]);
            const double rmsinthe = rm * sinthe;
            const double u_hold   = u_bal.empty() ? 0.0 : u_bal[i*jm + j];
            for(int k = 1; k < km-1; k++){
                if(h.x[i][j][k] == 1.0) continue;
                const double uu = u.x[i][j][k], vv = v.x[i][j][k], ww = w.x[i][j][k];
                const double a  = t.x[i][j][k] / (1.0 + r.x[i][j][k]);
                auto D_r   = [&](Array& f){ return (f.x[i+1][j][k] - f.x[i-1][j][k]) / (2.0 * dr); };
                auto D_the = [&](Array& f){ return (f.x[i][j+1][k] - f.x[i][j-1][k]) / (2.0 * dthe * rm); };
                auto D_phi = [&](Array& f){ return (f.x[i][j][k+1] - f.x[i][j][k-1]) / (2.0 * dphi * rmsinthe); };
                auto adv   = [&](Array& f){ return uu * D_r(f) + vv * D_the(f) + ww * D_phi(f); };
                // difference over two cells of the deviation of f from its start state
                auto diff  = [&](Array& f, const std::vector<double>& ref, int di, int dj, int dk){
                    auto dev  = [&](int n){
                        const int ii = i + n*di, jj = j + n*dj;
                        return f.x[ii][jj][k + n*dk] - (ref.empty() ? 0.0 : ref[ii*jm + jj]);
                    };
                    auto rock = [&](int n){ return h.x[i + n*di][j + n*dj][k + n*dk] == 1.0; };
                    const double here = dev(0);
                    const double up   = rock(1) ? here : dev(1);
                    double down;
                    if(di == 1 && i == 1 && !use_closed_ground) down = (4.0 * here - up) / 3.0;   // ground
                    else                  down = rock(-1) ? here : dev(-1);
                    return up - down;
                };
                auto force = [&](int di, int dj, int dk){
                    const double d_r = a * diff(r, R0, di, dj, dk);
                    return thermal ? - g * (d_r + diff(t, t_ref, di, dj, dk)) : - d_r;
                };
                double ref_r = 0.0, ref_the = 0.0;                      // gradient of the balanced density
                if(!R0.empty()){
                    ref_r   = (R0[(i+1)*jm + j] - R0[(i-1)*jm + j]) / (2.0 * dr);
                    ref_the = (R0[i*jm + j+1] - R0[i*jm + j-1]) / (2.0 * dthe * rm);
                }
                zu.x[i][j][k] = - adv(u) + (vv*vv + ww*ww) / rm - a * ref_r + u_hold + buoyancy(i, j, k)
                                + force(1, 0, 0) / (2.0 * dr);
                zv.x[i][j][k] = - adv(v) - (uu*vv - ww*ww*cotthe) / rm - a * ref_the + cor_v * ww
                                + force(0, 1, 0) / (2.0 * dthe * rm);
                zw.x[i][j][k] = - adv(w) - (ww*uu + vv*ww*cotthe) / rm - cor_v * vv
                                + force(0, 0, 1) / (2.0 * dphi * rmsinthe);
                zun.x[i][j][k] = zu.x[i][j][k];
                zvn.x[i][j][k] = zv.x[i][j][k];
                zwn.x[i][j][k] = zw.x[i][j][k];
            }
        }
    }
}
/*
*
*/
void cImpactModel::ValueLimitationImp(){
    cout << endl << "      ValueLimitationImp begin" << endl;
// class element for the limitation of flow properties, to avoid unwanted growth around geometrical singularities

    // r: hard-floored at 0 — perturbation density may not go below background.
    //    This drops the post-shock rarefaction tail (per user request) but
    //    eliminates the negative-r cells that appeared after ~300 stable
    //    iterations from numerical undershoot near the wavefront. The (1 + r)
    //    factor in the momentum equations stays well-conditioned for free.
    // |u|, |v|, |w|: cap at Mach 5 (non-dim, since velocities are scaled by a_0).
    //    This is well above any physical wind in the run but below the values
    //    that explicit Euler hits when the pressure-gradient / advection
    //    feedback loop runs away.
    // NB! Plain `if(x > MAX)` never fires for x = NaN, so the bounds checks
    //     below cannot remove NaN/Inf. We sanitise first by replacing any
    //     non-finite cell with a safe default, then clamp.
//    constexpr double R_MIN  = 0.0;
    constexpr double R_MIN  = -0.5;// Lower strength — pass e.g. 0.5 to damp_wiggles. 
                                   // Per-pass 2-Δx damping drops from 1.0 to 0.5 (still strong) but L≥16 damping drops by an order of magnitude.
    constexpr double R_MAX  = 10.0;
    constexpr double V_CAP  = 5.0;
    constexpr double T_MIN  = 0.1;
    // Time-derivative shadows: separate, tighter cap. These are dq/dt (rates),
    // not velocities, and the zr/zt → ft/fr → zr/zt chain through the RK
    // forcings can blow them up well before the primary fields hit V_CAP.
    const double Z_CAP  = rate_limit;

    auto sanitize = [](double v, double fallback){
        return std::isfinite(v) ? v : fallback;
    };
    auto clamp = [](double v, double lo, double hi){
        if(v < lo) return lo;
        if(v > hi) return hi;
        return v;
    };

    #pragma omp parallel for
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                t.x[i][j][k] = clamp(sanitize(t.x[i][j][k], 1.0),    T_MIN,  10.0);
                r.x[i][j][k] = clamp(sanitize(r.x[i][j][k], 0.0),    R_MIN,  R_MAX);
                c.x[i][j][k] = clamp(sanitize(c.x[i][j][k], 0.0),    0.0,    1.0);
                u.x[i][j][k] = clamp(sanitize(u.x[i][j][k], 0.0),   -V_CAP,  V_CAP);
                v.x[i][j][k] = clamp(sanitize(v.x[i][j][k], 0.0),   -V_CAP,  V_CAP);
                w.x[i][j][k] = clamp(sanitize(w.x[i][j][k], 0.0),   -V_CAP,  V_CAP);

                // The z* time-derivative shadows feed straight back into the
                // next RK substage, so they need scrubbing too — otherwise a
                // single Inf there immediately re-poisons every primary field.
                // Tighter cap (Z_CAP) than the velocity cap because zr / zt
                // were observed to grow extremely under asymmetric advection
                // before hitting the looser V_CAP.
                zt.x[i][j][k] = clamp(sanitize(zt.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
                zr.x[i][j][k] = clamp(sanitize(zr.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
                zu.x[i][j][k] = clamp(sanitize(zu.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
                zv.x[i][j][k] = clamp(sanitize(zv.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
                zw.x[i][j][k] = clamp(sanitize(zw.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
                zc.x[i][j][k] = clamp(sanitize(zc.x[i][j][k], 0.0), -Z_CAP,  Z_CAP);
            }
        }
    }

    cout << "      ValueLimitationImp end" << endl;
    return;
}
