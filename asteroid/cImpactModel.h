#ifndef CIMPACTMODEL_H
#define CIMPACTMODEL_H

#include <chrono>
#include <ctime>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <csignal>
#include <string>
#include <vector>
#include <sys/stat.h>

#include "Array_1D.h"
#include "Array_2D.h"
#include "Array.h"
#include "Config.h"
#include "tinyxml2.h"
#include "PythonStream.h"
#include "Utils.h"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;
using namespace tinyxml2;
using namespace AtomUtils;

class SolutionProcedureImp;
class InitVariables;
class BC_Imp;
class VelocityInitializer;

#ifndef ASTIM_LEVELS
#define ASTIM_LEVELS 61                                                 // levels of 500 m: 61 = top at 30 km, 41 = 20 km, 121 = 60 km
#endif

class cImpactModel{

    friend class SolutionProcedureImp;
    friend class InitVariables;
    friend class BC_Imp;
    friend class ShockSolver;
    friend class VelocityInitializer;

public:

    const char *filename;

    cImpactModel();
    ~cImpactModel();

    cImpactModel(const cImpactModel&) = delete;
    cImpactModel& operator=(const cImpactModel&) = delete;

    static cImpactModel* get_model(){
        if(!m_model){
            m_model = new cImpactModel();
        }
        return m_model;
    }

    void LoadConfig(const char *filename);
    void Run();

    #include "ImpactParams.h.inc"

    static const double pi180, the_degree, phi_degree, dthe, dphi, dr;
    static const double the0, phi0, r0;

    int n, n_print, panorama;
    int iter, iter_max;
    double time, time_step, space_step;

    // Uniform-grid layer height in metres (i = 0 at the surface, i = il at L_atm).
    // Non-dimensional 2*Omega*L/a_0. On the Earth-sized grid (use_earth_radius)
    // L is L_atm, the length scale of the equations; the original small planet
    // used r_earth instead so that rotation acted at all.
    double get_coriolis_coeff() const {
        return 2.0 * omega * (use_earth_radius ? L_atm : r_earth) / a_0 * coriolis_scale;
    }

    double get_layer_height(int i) const {
        if(i < 0 || i > im - 1) return -1.0;
        return (double)i * L_atm / (double)il;
    }

    // Tropopause layer index per latitude row j; populated by init_tropopause_layers().
    int get_tropopause_layer(int j) const {
        return tropopause_layers[j];
    }

private:

    static cImpactModel* m_model;

    PythonStream ps;
    std::streambuf *backup;

    const int c43 = 4.0/3.0, c13 = 1.0/3.0;
    static const int im = ASTIM_LEVELS, jm = 181, km = 361;             // im: make LEVELS=...
    static const int il = 40;                                           // levels per L_atm (dr = 1/il), whatever the top

    std::vector<double> rodis;
    std::vector<std::vector<double> > s;

    bool has_welcome_msg_printed;
    void SetDefaultConfig();
    void resetArrays();
    void init_tropopause_layers();
    void MachNumber();
    void Residuum();
    void steadyQuery();
    void printMinMax();
    void restoreVariables(double coeff);
    void print_Data();
    void print_Intro();
    void fft(Array &);
    void searchMinMax_3D(string &name_maxValue, string &name_minValue, 
        string &name_unitValue, Array &value, Array &h, double coeff);
    void paraview_vts_panorama(string &bathymetry_name, int n);
     void paraview_vtk_radial(string &bathymetry_name, int i_radial, int n);
    void paraview_vtk_longal(string &bathymetry_name, int j_longal, int n);
    void paraview_vtk_zonal(string &bathymetry_name, int k_zonal, int n);
    void ImpactSoundIn(string &bathymetry_name, int n);
    void ImpactSoundOut(string &bathymetry_name, int n);
    // Binary restart format (see IOFiles.cpp); selected by transfer_binary.
    std::vector<Array*> transfer_fields();
    std::vector<Array*> rk_state_fields();
    void ImpactSoundOutBinary(const string &path, int n);
    void ImpactSoundInBinary(const string &path);
    void writeData(std::string &bathymetry_name, string& filepath, int n);
    // Refresh u_atm/v_atm/w_atm as the live zonal mean (over the phi index k) of
    // the evolving total field u/v/w. After init the background is no longer the
    // frozen prescribed jet: it responds to the impact, and the impact response
    // u_pert = u - u_atm is the departure from that responding mean.
    void updateBackgroundCirculation();
    // Capture the zonal mean of the prescribed cells (u_atm/v_atm) into
    // u_cell_ref/v_cell_ref. Runs at every startup, before u/v/w are seeded.
    void captureCellReference();
    // Set zr = dr/dt in the interior air cells to the continuity equation's value.
    void resetDensityRate();
    void resetWindRates();
    // Set zt and zc in the interior air cells to what the wind carries (use_advection_rate).
    void resetAdvectionRates();
    // Ground level as a closed wall (use_closed_ground): no vertical wind, and with advance
    // one time step of the equations along the ground for the other fields.
    void closeGround(bool advance);
    // Relax the zonal mean of u/v toward u_cell_ref/v_cell_ref each step, uniform
    // across longitude, so the impact departure (u_pert) is preserved.
    void relaxCellsToReference();
    void initMsg();
    void print_welcome_msg();
    void ValueLimitationImp();

    Array_1D rad;
    Array_1D the;
    Array_1D phi;

    Array h;                                                                                    // topography

    Array Mach;
    Array velocity;                                                                                    // topography
    Array speed_sound;                                                                                    // topography
                                                        // topography

    Array t;                                                                                // temperature
    Array r;                                                                                // density
    Array p;                                                                                // pressure
    Array p_stat;                                                                           // total static pressure  = p_stat_bg + perturbation
    Array rho;                                                                              // total density          = rho_bg    + perturbation
    Array p_stat_bg;                                                                        // hydrostatic background pressure (frozen at init)
    Array rho_bg;                                                                           // hydrostatic background density  (frozen at init)

    // Background circulation: the prescribed jet at init (seeded into u/v/w),
    // then the live zonal mean of the evolving total field during the run
    // (see updateBackgroundCirculation). u_pert = u - u_atm is the impact response.
    Array u_atm;                                                                                    // u-component velocity component in r-direction
    Array v_atm;                                                                                    // v-component velocity component in theta-direction
    Array w_atm;                                                                                // w-component velocity component in phi-direction

    // Frozen zonal mean of the PRESCRIBED cells, captured once at init. The cell
    // relaxation nudges the live zonal mean of u/v back toward these so the
    // Hadley/Ferrel/polar cells persist (see relaxCellsToReference). Constant in k.
    Array u_cell_ref;
    Array v_cell_ref;

    Array u;                                                                                    // u-component velocity component in r-direction
    Array v;                                                                                    // v-component velocity component in theta-direction
    Array w;                                                                                // w-component velocity component in phi-direction
    Array c;                                                                                    // concentration

    Array tn;                                                                                // new pressure
    Array rn;                                                                                // new pressure
    Array un;                                                                                // new u-component velocity component in r-direction
    Array vn;                                                                                // new v-component velocity component in theta-direction
    Array wn;                                                                                // new w-component velocity component in phi-direction
    Array cn;                                                                                // new concentration

    Array zt;                                                                                // pressure gradient
    Array zr;                                                                                // pressure gradient
    Array zu;                                                                                // gradient u-component velocity component in r-direction
    Array zv;                                                                                // gradient v-component velocity component in theta-direction
    Array zw;                                                                                // gradient w-component velocity component in phi-direction
    Array zc;                                                                                // gradient concentration

    Array ztn;                                                                                // new pressure gradient
    Array zrn;                                                                                // new pressure gradient
    Array zun;                                                                                // new gradient u-component velocity component in r-direction
    Array zvn;                                                                                // new gradient v-component velocity component in theta-direction
    Array zwn;                                                                            // new gradient w-component velocity component in phi-direction
    Array zcn;                                                                                // new gradient concentration

    Array ft;                                                                                // new pressure gradient
    Array fr;                                                                                // new pressure gradient
    Array fu;                                                                                // new gradient u-component velocity component in r-direction
    Array fv;                                                                                // new gradient v-component velocity component in theta-direction
    Array fw;                                                                            // new gradient w-component velocity component in phi-direction
    Array fc;                                                                                // new gradient concentration

    Array K_t;                                                                                // new pressure gradient
    Array K_r;                                                                                // new pressure gradient
    Array K_u;                                                                                // new gradient u-component velocity component in r-direction
    Array K_v;                                                                                // new gradient v-component velocity component in theta-direction
    Array K_w;                                                                            // new gradient w-component velocity component in phi-direction
    Array K_c;                                                                                // new gradient concentration

    Array K_dt;                                                                                // new pressure gradient
    Array K_dr;                                                                                // new pressure gradient
    Array K_du;                                                                                // new gradient u-component velocity component in r-direction
    Array K_dv;                                                                                // new gradient v-component velocity component in theta-direction
    Array K_dw;                                                                            // new gradient w-component velocity component in phi-direction
    Array K_dc;                                                                                // new gradient concentration

    Array residuum;                                                                                // auxiliar field
    Array aux;                                                                                // auxiliar field

    // Tropopause layer index per latitude j; populated by init_tropopause_layers().
    std::vector<int> tropopause_layers;

    // Constant vertical force that holds the balanced start density, and its
    // space derivatives, [i*jm + j]. Filled by InitVariables::initVerticalBalance.
    std::vector<double> u_bal, u_bal_dr, u_bal_dthe;
    // The balanced density itself, [i*jm + j]; empty unless use_balanced_boundary.
    std::vector<double> r_bal;
    // Balanced start state (density change, temperature), [i*jm + j]. Both are filled with
    // use_thermal_pressure or use_shock_solver, t_ref alone with use_buoyancy.
    std::vector<double> r_ref, t_ref;
    // use_buoyancy in the wave solver: g/t_ref (non-dim), [i*jm + j]; empty otherwise.
    // The lift is g*(t/t_ref - 1), zero in the start state.
    std::vector<double> lift;
    // It acts in the steps after buoyancy_start.
    bool lift_on() const { return !lift.empty() && n > buoyancy_start; }
    void addLiftToRate();
    double buoyancy(int i, int j, int k) const {
        return !lift_on() ? 0.0 : lift[i*jm + j] * (t.x[i][j][k] - t_ref[i*jm + j]);
    }
    // use_rising_air_cooling: g/(cp*t_ref) (non-dim), [i*jm + j]; empty otherwise. Rising air
    // cools by cooling*t*u, which conserves the potential temperature. It sets in with the lift.
    std::vector<double> cooling;
    bool cooling_on() const { return !cooling.empty() && lift_on(); }
    double riseCooling(int i, int j, int k) const {
        return !cooling_on() ? 0.0 : cooling[i*jm + j] * t.x[i][j][k] * u.x[i][j][k];
    }
    // Extra force of use_thermal_pressure at an interior cell (start rates only;
    // the solver uses its derivatives).
    void thermalForce(int i, int j, int k, double& fr, double& fthe, double& fphi);
    // Copies of t, r, u, v, w, c for use_frozen_neighbours; allocated at the first use.
    Array nb_state[6];
    void freezeNeighbours(int f, const Array& a);
    // State and rates at the start of the step for use_common_stages; allocated at the first use.
    Array start_state[12];
};

#endif
