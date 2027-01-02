/*
 * Asteroid Impact Model (ASTIM)
 * Standalone initial-condition class for the impact model.
 * Declared as friend of cImpactModel so it may access all private members
 * through the stored reference.
 *
 * This is a header-only file: it contains the InitVariables class and all
 * inline method bodies. Modeled on BC_Imp.h.
 *
 * Builds the t/r/c/u/v/w fields (and their _n shadows plus the z* / z*n
 * time-derivative shadows) before the Runge-Kutta time loop begins.
*/

#pragma once

#include <chrono>
#include <cstdio>
#include <iostream>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

class cImpactModel;

using namespace std;

class InitVariables {
public:

    explicit InitVariables(cImpactModel& model) : m(model) {}

    void initDust();
    void initDisturbance();
    void initTemperatureData();
    void initVelocity();

    // Meridional density structure that balances the prescribed zonal jet.
    void initBalancedState();

    // Constant force that holds the vertical pressure force of that structure.
    // Built from the hydrostatic background and the prescribed jet alone, so a
    // resumed run rebuilds the same force. Call after initHydrostaticBackground.
    void initVerticalBalance();

    // Hydrostatic background (p_stat_bg, rho_bg). It is a function of the grid
    // alone, so a resumed run has to rebuild it — it is not carried in the
    // transfer file. set_temperature = false leaves the loaded t untouched.
    void initHydrostaticBackground(bool set_temperature);

private:
    // Balanced density change along one level for a zonal-mean jet and temperature.
    std::vector<double> balancedDensity(double rm, const std::vector<double>& wbar,
                                        const std::vector<double>& tbar) const;

    cImpactModel& m;
};


// -----------------------------------------------------------------------
// Inline implementation  (header-only, like BC_Imp.h)
// -----------------------------------------------------------------------
#include "cImpactModel.h"


inline void InitVariables::initDust(){
    cout << endl << "      ASTIM: initDust begin ......................." << endl;

    auto begin = std::chrono::high_resolution_clock::now();


    // Dust is lofted in a tight column directly under the impact at (jr, kr)
    // and is exactly zero everywhere else. A Gaussian tail would render as
    // visible dust globally even at 1e-3 amplitude, which the user does not
    // want — only "in connection and below the impact location". So we use a
    // sin²-shaped patch with finite support: smooth at the centre, smooth
    // ramp to zero at the boundary, hard zero past it.
    //
    // The transport equation (dc/dt + v · ∇c = 0) in the RK loop then carries
    // this column outward as the impact wave propagates, so the spread is a
    // genuine consequence of the impact-driven flow rather than baked-in
    // initial dust everywhere.
    //
    // Inside solid land cells (h == 1) c is forced to zero — no dust embedded
    // in rock.
    const double c_max = m.use_impact ? 1.0 : 0.0;                      // peak non-dim dust at (i=0, jr, kr)
    const int    j_rad = 5;                                             // lateral half-width in cells (≈ ±5° lat/lon)
    const int    i_top = 6;                                             // vertical extent in cells (≈ 3 km at L_atm/40)
    const double inv_jrad = 1.0 / (double)j_rad;
    const double inv_itop = 1.0 / (double)i_top;
    const double half_pi  = 0.5 * M_PI;

    #pragma omp parallel for
    for(int i = 0; i < m.im; i++){
        for(int j = 0; j < m.jm; j++){
            const int dj = j - m.jr;
            for(int k = 0; k < m.km; k++){
                const int dk = k - m.kr;
                const double r2     = (double)(dj * dj + dk * dk);
                const double r2_max = (double)(j_rad * j_rad);

                double c_val = 0.0;
                if(i < i_top && r2 < r2_max){
                    const double r_norm = std::sqrt(r2) * inv_jrad;     // 0 .. 1
                    const double i_norm = (double)i     * inv_itop;     // 0 .. 1
                    const double f_h = std::cos(half_pi * r_norm);      // 1 → 0
                    const double f_v = std::cos(half_pi * i_norm);
                    c_val = c_max * f_h * f_h * f_v * f_v;
                }

                if(m.h.x[i][j][k] == 1.0) c_val = 0.0;

                m.c.x[i][j][k]  = c_val;
                m.cn.x[i][j][k] = c_val;
            }
        }
    }


    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for initDust\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: initDust end ......................." << endl;
    return;
}
/*
*
*/
inline void InitVariables::initDisturbance(){
    cout << endl << "      ASTIM: initDisturbance begin ......................." << endl;


    auto begin = std::chrono::high_resolution_clock::now();


// 3D central disturbance described by a sin²-function
// initial disturbance in form of a spherical wave or the Gauß-distribution
// center located at ir, jr, kr

//    int ir = 0;                                                         // center above the surface
    int ir = 4;                                                         // center above the surface

    double eps_disturb = m.use_impact ? m.pulse_strength : 0.0;                   // initial pulse amplitude increases density and velocities at location
//    double eps_disturb = 100.0;                                         // initial pulse amplitude increases density and velocities at location

    double b = 3.0;                                                     //  increases density, decreases velocities, s_0 = 3 * sqrt(0.1)/b (originally))
    double alfa = log(2.0)/(b * b);
    double s_0 = 0.5;                                                   // increasing values decreases initial density disturbance,
                                                                        // center remains at location, velocities increase, s_0 = 3 * sqrt(0.1)/b (originally))

    const double gamma_m1 = m.kappa - 1.0;

    std::vector<double> t_start;                                        // temperature before the pulse
    if(m.pulse_type > 0){
        t_start.resize((size_t)m.im * m.jm * m.km);
        for(int i = 0; i < m.im; i++)
            for(int j = 0; j < m.jm; j++)
                for(int k = 0; k < m.km; k++)
                    t_start[(i*m.jm + j)*m.km + k] = m.t.x[i][j][k];
    }

    // eps_disturb was chosen on a background that is t_0 times too small. With
    // the true density the pulse is scaled by 1/t_0, so that r, t and p of the
    // impact stay the same; the heating below keeps the original ratio.
    const double bg_scale = m.use_true_density ? 1.0 / m.t_0 : 1.0;

    #pragma omp parallel for
    for(int i = 0; i < m.im; i++){
        for(int j = 0; j < m.jm; j++){
            for(int k = 0; k < m.km; k++){

                m.r.x[i][j][k] = m.rho.x[i][j][k] * bg_scale * eps_disturb
                    * exp(- alfa * (double)((i-ir) * (i-ir)
                    + (j-m.jr) * (j-m.jr) + (k-m.kr) * (k-m.kr))/s_0);
                m.rn.x[i][j][k] = m.r.x[i][j][k];

                // Isentropic temperature rise tied to the density bump:
                //   T/T₀ = (ρ_total/ρ_background)^(γ-1) = (1 + r/ρ)^(γ-1)
                // Outside the disturbance r≈0 → factor=1, leaving the standard
                // atmosphere untouched. At the centre the factor heats the gas
                // consistently with the compression.
                const double rho_bg = m.rho.x[i][j][k] * bg_scale;
                if(rho_bg > 0.0){
                    const double rel = m.r.x[i][j][k] / rho_bg;
                    m.t.x[i][j][k] *= pow(1.0 + rel, gamma_m1);
                }
                m.tn.x[i][j][k] = m.t.x[i][j][k];

                // p = ρ R T  (ideal gas), in MPa
                m.p.x[i][j][k] = 1.0e-6
                    * (m.r.x[i][j][k] * m.r_0)
                    * m.R_air
                    * (m.t.x[i][j][k] * m.t_0);
            }
        }
    }

    // Weak warm pulses for tests: same shape, density at its normal value (1) or
    // lowered so that (1 + r)*t is unchanged (2), or air compressed as in a sound wave (3). initBalancedState adds r_bal.
    if(m.pulse_type > 0){
        #pragma omp parallel for collapse(3)
        for(int i = 0; i < m.im; i++)
            for(int j = 0; j < m.jm; j++)
                for(int k = 0; k < m.km; k++){
                    const double e = eps_disturb * exp(- alfa * (double)((i-ir) * (i-ir)
                        + (j-m.jr) * (j-m.jr) + (k-m.kr) * (k-m.kr))/s_0);
                    const double r_b = m.r_bal.empty() ? 0.0 : m.r_bal[i*m.jm + j];
                    m.t.x[i][j][k] = t_start[(i*m.jm + j)*m.km + k] * (1.0 + e);
                    m.r.x[i][j][k] = (m.pulse_type == 2) ? - (1.0 + r_b) * e / (1.0 + e)
                                   : (m.pulse_type == 3) ? (1.0 + r_b) * (pow(1.0 + e, 1.0/gamma_m1) - 1.0)
                                   : 0.0;
                    m.tn.x[i][j][k] = m.t.x[i][j][k];
                    m.rn.x[i][j][k] = m.r.x[i][j][k];
                    m.p.x[i][j][k] = 1.0e-6 * (m.r.x[i][j][k] * m.r_0) * m.R_air
                        * (m.t.x[i][j][k] * m.t_0);
                }
    }

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for initDisturbance\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: initDisturbance end ......................." << endl;
    return;
}
/*
*
*/
inline void InitVariables::initTemperatureData(){
    initHydrostaticBackground(true);
}
/*
*
*/
inline void InitVariables::initHydrostaticBackground(bool set_temperature){
    cout << endl << "      ASTIM: initTemperatureData begin ......................." << endl;

    auto begin = std::chrono::high_resolution_clock::now();

// Standard Atmosphere — pole-to-equator parabolic surface distribution
// followed by a hydrostatic COSMO vertical profile for t, p_stat and rho.

    const double beta      = 42.0;                                      // [K], COSMO
    const double t_pole_K  = 248.0;                                     // [K], polar surface temperature
    const double t_equat_K = 300.0;                                     // [K], equatorial surface temperature

    const double t_pole    = t_pole_K  / m.t_0;                         // non-dim
    const double t_equat   = t_equat_K / m.t_0;                         // non-dim
    const double t_eff     = t_pole - t_equat;

    const double d_j_half  = 0.5 * (m.jm - 1);
    const double inv_R_air = 1.0 / m.R_air;
    const double inv_t0    = 1.0 / m.t_0;

    // Step 1: parabolic latitudinal distribution at the surface. Held in a
    // local row (it depends on j only) so the background can be rebuilt on a
    // restart without overwriting the loaded temperature field.
    std::vector<double> t_surf(m.jm);
    for(int j = 0; j < m.jm; j++){
        double ratio = (double)j / d_j_half;
        t_surf[j] = t_eff * AtomUtils::parabola(ratio) + t_pole;        // non-dim
    }

    if(set_temperature){
        #pragma omp parallel for collapse(2)
        for(int k = 0; k < m.km; k++){
            for(int j = 0; j < m.jm; j++){
                m.t.x[0][j][k] = t_surf[j];
            }
        }
    }

    // With use_isothermal_stratosphere the profile below stops cooling at the
    // tropopause layer that the basic circulation already uses.
    if(m.use_isothermal_stratosphere) m.init_tropopause_layers();

    // Step 2: vertical hydrostatic profile for t, p_stat, rho
    #pragma omp parallel for collapse(2)
    for(int k = 0; k < m.km; k++){
        for(int j = 0; j < m.jm; j++){
            const double t_u     = t_surf[j] * m.t_0;                   // [K]
            const double tu_be   = t_u / beta;
            const double inv_tu2 = (2.0 * beta * m.g) / (m.R_air * t_u * t_u);

            m.p_stat.x[0][j][k]  = m.p_0;                               // surface pressure in hPa
            m.rho.x[0][j][k]     = (m.p_0 * inv_R_air) / t_u * 1e2;     // ρ = p/(R T) in kg/m³

//            for(int i = 1; i < m.im; i++){
            for(int i = 0; i < m.im; i++){
                const double height = (double)i * m.L_atm/m.il;   // [m]
                const double s_i    = sqrt(std::max(0.0, 1.0 - height * inv_tu2));

                double t_curr = t_u * s_i;                              // [K]
                double p_val  = m.p_0 * exp(-tu_be * (1.0 - s_i));      // [hPa]

                // Isothermal above the tropopause: T = T_trop and
                // p = p_trop * exp(-g (z - z_trop)/(R T_trop)).
                if(m.use_isothermal_stratosphere && i > m.get_tropopause_layer(j)){
                    const double z_tr = (double)m.get_tropopause_layer(j)
                                        * m.L_atm/m.il;           // [m]
                    const double s_tr = sqrt(std::max(0.0, 1.0 - z_tr * inv_tu2));
                    t_curr = t_u * s_tr;
                    p_val  = m.p_0 * exp(-tu_be * (1.0 - s_tr))
                             * exp(-m.g * (height - z_tr) / (m.R_air * t_curr));
                }

                if(set_temperature) m.t.x[i][j][k] = t_curr * inv_t0;   // non-dim
                m.p_stat.x[i][j][k] = p_val;                            // [hPa]
                m.rho.x[i][j][k]    = (p_val * inv_R_air) * 1e2
                                      / std::max(1.0, m.use_true_density
                                                      ? t_curr          // [kg/m³]
                                                      : t_curr / inv_t0); // original: t_0 times too small
            }
        }
    }

    // Snapshot the hydrostatic profile so MachNumber can rebuild the live
    // total fields each iteration as background + perturbation. Without this,
    // p_stat and rho would drift away from the background after step 1
    // because we now overwrite them with totals in MachNumber.
    #pragma omp parallel for collapse(2) schedule(static)
    for(int i = 0; i < m.im; i++){
        for(int j = 0; j < m.jm; j++){
            for(int k = 0; k < m.km; k++){
                m.p_stat_bg.x[i][j][k] = m.p_stat.x[i][j][k];           // hPa
                m.rho_bg.x[i][j][k]    = m.rho.x[i][j][k];
            }
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for initTemperatureData\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: initTemperatureData end ......................." << endl;
    return;
}
/*
*
*/
// ----------------------------------------------------------------------------
// initBalancedState
//
// A prescribed jet is not a solution of anything on its own: with a flat density
// field the theta-momentum equation has an unbalanced residual, the jet drives a
// meridional circulation, and it decays. Measured e-folding time before this
// existed: ~113 s, i.e. ~1.9 * L_atm/a_0 — acoustic adjustment of an unbalanced
// initial state, and adding Coriolis alone did not change it (112.6 s -> 111.1 s,
// and 104.7 s at 10x the coefficient) because rotation is necessary for balance
// but does not create it.
//
// Setting u = v = 0 and d/dphi = 0 in the theta-momentum equation as this model
// writes it (see the b-predictor in initVelocity):
//     dv/dt = -[ (u*v - w^2*cot(the))/rm + (dr/dthe)/rm * t/r_c ] + C*cos(the)*w
// and requiring dv/dt = 0 gives the balance this routine integrates:
//     dr/dthe = [ w^2*cot(the) + C*cos(the)*w*rm ] * r_c / t
//
// Sign check: in the north (cot > 0, cos > 0) a westerly jet gives dr/dthe > 0,
// i.e. density rising toward the equator — pressure falling poleward, which is
// what supports a westerly. In the south cos(the) < 0 flips it, correctly.
//
// C is the same coefficient the RHS uses, so the state is balanced against the
// model's own Coriolis rather than an idealised one; with use_coriolis = false
// it reduces to pure cyclostrophic (centrifugal) balance, which is still
// self-consistent because that term comes from the same spherical metric.
//
// The integration constant is fixed by removing the sin(theta)-weighted mean at
// each level, so the balance redistributes mass in latitude without adding any.
// ----------------------------------------------------------------------------
inline std::vector<double> InitVariables::balancedDensity(double rm,
    const std::vector<double>& wbar, const std::vector<double>& tbar) const {
    const int j_eq = (m.jm - 1) / 2;
    const double C = m.use_coriolis ? m.get_coriolis_coeff() : 0.0;
    std::vector<double> rbal(m.jm, 0.0);

    auto integrand = [&](int j, double r_here){
        const double the    = m.the.z[j];
        const double sinthe = std::max(0.4, sin(the));      // same polar clamp as the RHS
        const double cotthe = cos(the) / sinthe;
        const double w      = wbar[j];
        const double tt     = std::max(0.1, tbar[j]);
        return (w * w * cotthe + C * cos(the) * w * rm) * (1.0 + r_here) / tt;
    };

    // Trapezoid out of the equator in both directions; the predictor step is
    // needed because the integrand depends on r through r_c = 1 + r.
    for(int j = j_eq; j < m.jm - 1; j++){
        const double f0 = integrand(j, rbal[j]);
        rbal[j+1] = rbal[j] + 0.5 * m.dthe * (f0 + integrand(j+1, rbal[j] + m.dthe * f0));
    }
    for(int j = j_eq; j > 0; j--){
        const double f0 = integrand(j, rbal[j]);
        rbal[j-1] = rbal[j] - 0.5 * m.dthe * (f0 + integrand(j-1, rbal[j] - m.dthe * f0));
    }

    double wsum = 0.0, num = 0.0;
    for(int j = 0; j < m.jm; j++){
        const double aw = sin(m.the.z[j]);
        wsum += aw;
        num  += aw * rbal[j];
    }
    const double mean = (wsum > 0.0) ? num / wsum : 0.0;
    for(int j = 0; j < m.jm; j++) rbal[j] -= mean;
    return rbal;
}
/*
*
*/
inline void InitVariables::initVerticalBalance(){
    if(!(m.use_vertical_balance && m.use_basic_circulation && m.use_balanced_state)) return;

    const int im = m.im, jm = m.jm;
    std::vector<double> rb(im*jm), tb(im*jm);
    for(int i = 0; i < im; i++){
        std::vector<double> wbar(jm, 0.0), tbar(jm, 0.0);
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < m.km; k++) wbar[j] += m.w_atm.x[i][j][k];
            wbar[j] /= (double)m.km;
            // Start temperature from p = rho R T; the background has no longitude
            // dependence, and unlike t it is the same on a resume.
            tbar[j] = m.p_stat_bg.x[i][j][0] * 1e2 / (m.R_air * m.rho_bg.x[i][j][0])
                      / (m.use_true_density ? m.t_0 : m.t_0 * m.t_0);
            tb[i*jm + j] = tbar[j];
        }
        const std::vector<double> rbal = balancedDensity(m.rad.z[i], wbar, tbar);
        for(int j = 0; j < jm; j++) rb[i*jm + j] = rbal[j];
    }

    auto ddr = [&](const std::vector<double>& f, int i, int j){
        const int a = std::max(0, i-1), b = std::min(im-1, i+1);
        return (f[b*jm + j] - f[a*jm + j]) / ((b - a) * m.dr);
    };
    auto ddthe = [&](const std::vector<double>& f, int i, int j){
        const int a = std::max(0, j-1), b = std::min(jm-1, j+1);
        return (f[i*jm + b] - f[i*jm + a]) / ((b - a) * m.dthe);
    };
    if(m.use_balanced_boundary) m.r_bal = rb;
    if(m.use_thermal_pressure || m.use_shock_solver){ m.r_ref = rb; m.t_ref = tb; }
    if(m.use_buoyancy && !m.use_shock_solver){                          // the finite volumes have their own
        m.t_ref = tb;
        m.lift.resize(im*jm);
        for(int c = 0; c < im*jm; c++) m.lift[c] = m.g * m.L_atm / (m.a_0 * m.a_0) / tb[c];
        if(m.use_rising_air_cooling){
            const double cp = m.kappa * m.R_air / (m.kappa - 1.0);      // J/(kg K)
            m.cooling.resize(im*jm);
            for(int c = 0; c < im*jm; c++) m.cooling[c] = m.g / cp * m.L_atm / m.t_0 / tb[c];
        }
    }
    m.u_bal.assign(im*jm, 0.0);
    m.u_bal_dr = m.u_bal_dthe = m.u_bal;
    double max_f = 0.0;
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++){
            m.u_bal[i*jm + j] = tb[i*jm + j] / (1.0 + rb[i*jm + j]) * ddr(rb, i, j);
            max_f = std::max(max_f, std::fabs(m.u_bal[i*jm + j]));
        }
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++){
            m.u_bal_dr[i*jm + j]   = ddr(m.u_bal, i, j);
            m.u_bal_dthe[i*jm + j] = ddthe(m.u_bal, i, j);
        }
    cout << "      vertical balance: max force = " << max_f << " (non-dim)" << endl;
}
/*
*
*/
inline void InitVariables::initBalancedState(){
    cout << endl << "      ASTIM: initBalancedState begin ......................." << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    double max_add = 0.0;

    #pragma omp parallel for schedule(static) reduction(max: max_add)
    for(int i = 0; i < m.im; i++){
        const double rm = m.rad.z[i];

        // Zonal means: the balance is a zonally symmetric background property,
        // and w_atm varies with k only through the land mask.
        std::vector<double> wbar(m.jm, 0.0), tbar(m.jm, 0.0);
        for(int j = 0; j < m.jm; j++){
            double ws = 0.0, ts = 0.0;
            for(int k = 0; k < m.km; k++){
                ws += m.w_atm.x[i][j][k];
                ts += m.t.x[i][j][k];
            }
            wbar[j] = ws / (double)m.km;
            tbar[j] = ts / (double)m.km;
        }

        const std::vector<double> rbal = balancedDensity(rm, wbar, tbar);

        for(int j = 0; j < m.jm; j++){
            const double add = rbal[j];
            if(std::fabs(add) > max_add) max_add = std::fabs(add);
            for(int k = 0; k < m.km; k++){
                m.r.x[i][j][k]  += add;
                m.rn.x[i][j][k]  = m.r.x[i][j][k];
            }
        }
    }

    cout << "      balancing density perturbation: max |dr| = " << max_add
         << " (non-dim, vs 1.0 background)" << endl;

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for initBalancedState\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: initBalancedState end ......................." << endl;
    return;
}
/*
*
*/
inline void InitVariables::initVelocity(){
    cout << endl << "      ASTIM: initVelocity begin ......................." << endl;
    int iter = 0;
    double dr2 = 2.0 * m.dr;
    double dthe2 = 2.0 * m.dthe;
    double dphi2 = 2.0 * m.dphi;
    double rm = 0.0, sinthe = 0.0, rmsinthe = 0.0, cotthe = 0.0, tathe = 0.0;
    double dtdr = 0.0, dtdthe = 0.0, dtdphi = 0.0,
           drdr = 0.0, drdthe = 0.0, drdphi = 0.0,
           dcdr = 0.0, dcdthe = 0.0, dcdphi = 0.0,
           dudr = 0.0, dudthe = 0.0, dudphi = 0.0,
           dvdr = 0.0, dvdthe = 0.0, dvdphi = 0.0,
           dwdr = 0.0, dwdthe = 0.0, dwdphi = 0.0,
           dtdt = 0.0, drdt   = 0.0, dcdt   = 0.0,
           dudt = 0.0, dvdt   = 0.0, dwdt   = 0.0;
    double r_c = 0.0;
    const bool vertical_balance = !m.u_bal.empty();
    // The passes below give the start wind a push proportional to this step. It is
    // fixed so that the start state does not change with the run's time step dt.
    const double dt_start = 0.001;

    auto begin = std::chrono::high_resolution_clock::now();

    int iter_max = 10;
//    int iter_max = 5;
//    int iter_max = 2;
//    int iter_max = 1;

    // Lay the steady circulation down ONCE as the base state the relaxation
    // below works from. u/v/w are zero out of resetArrays(), so without this
    // the loop would relax the impact kick about a state at rest.
    if(m.use_basic_circulation){
        #pragma omp parallel for collapse(2) schedule(static)
        for(int i = 0; i < m.im; i++){
            for(int j = 0; j < m.jm; j++){
                for(int k = 0; k < m.km; k++){
                    m.u.x[i][j][k] = m.u_atm.x[i][j][k];
                    m.v.x[i][j][k] = m.v_atm.x[i][j][k];
                    m.w.x[i][j][k] = m.w_atm.x[i][j][k];
                }
            }
        }
    }

    while(iter <= iter_max){

    double a = 0.0, b = 0.0, cc = 0.0;

//    double a2 = 1.0;

    // As in SolutionProcedureImp::run: neighbours from a copy, because this loop changes
    // u, v, w in place (ASTIM-THREADS).
    if(m.use_frozen_neighbours){
        m.freezeNeighbours(2, m.u);
        m.freezeNeighbours(3, m.v);
        m.freezeNeighbours(4, m.w);
    }
    double*** const u_nb = m.use_frozen_neighbours ? m.nb_state[2].x : m.u.x;
    double*** const v_nb = m.use_frozen_neighbours ? m.nb_state[3].x : m.v.x;
    double*** const w_nb = m.use_frozen_neighbours ? m.nb_state[4].x : m.w.x;

    #pragma omp parallel for private(rm, r_c, sinthe, rmsinthe, cotthe, a, b, cc)
        for(int k = 1; k < m.km-1; k++){
            for(int j = 1; j < m.jm-1; j++){
                for(int i = 1; i < m.im-1; i++){
                    rm = m.rad.z [i];
                    r_c = 1.0 + m.r.x[i][j][k];
//                    sinthe = sin(m.the.z[j]);
                    // The polar clamp belongs on EVERY 1/sin(theta) metric
                    // term, not just this one: cot(theta) and 1/tan(theta) are
                    // the same singularity. Clamping sinthe alone bounded the
                    // phi-metric at |lat| > 66 deg while cotthe/tathe still ran
                    // to +-57 at the first interior row, so the two disagreed
                    // about theta by a factor ~23 over the polar caps.
                    sinthe = std::max(0.4, sin(m.the.z[j]));
                    rmsinthe = rm * sinthe;
                    cotthe = cos(m.the.z[j]) / sinthe;

                    a = m.u.x[i][j][k] - dt_start * (m.u.x[i][j][k] / dr2
                        * (u_nb[i+1][j][k] - u_nb[i-1][j][k])
                        + m.v.x[i][j][k] / (rm * dthe2)
                        * (u_nb[i][j+1][k] - u_nb[i][j-1][k])
                        + m.w.x[i][j][k] / (rmsinthe * dphi2)
                        * (u_nb[i][j][k+1] - u_nb[i][j][k-1])
                        - (m.v.x[i][j][k] * m.v.x[i][j][k]
                        + m.w.x[i][j][k] * m.w.x[i][j][k]) / rm
                        + (m.r.x[i+1][j][k] - m.r.x[i-1][j][k]) / dr2
                        * m.t.x[i][j][k] / r_c);
//                        * a2/r_c);
                    if(vertical_balance) a += dt_start * m.u_bal[i*m.jm + j];

                    b = m.v.x[i][j][k] - dt_start * (m.u.x[i][j][k] / dr2
                        * (v_nb[i+1][j][k] - v_nb[i-1][j][k])
                        + m.v.x[i][j][k] / (rm * dthe2)
                        * (v_nb[i][j+1][k] - v_nb[i][j-1][k])
                        + m.w.x[i][j][k] / (rmsinthe * dphi2)
                        * (v_nb[i][j][k+1] - v_nb[i][j][k-1])
                        + (m.u.x[i][j][k] * m.v.x[i][j][k]
                        - m.w.x[i][j][k] * m.w.x[i][j][k] * cotthe) / rm
                        + (m.r.x[i][j+1][k] - m.r.x[i][j-1][k]) / (rm * dthe2)
                        * m.t.x[i][j][k] / r_c);
//                        * a2/r_c);

                    cc = m.w.x[i][j][k] - dt_start * (m.u.x[i][j][k] / dr2
                        * (w_nb[i+1][j][k] - w_nb[i-1][j][k])
                        + m.v.x[i][j][k] / (rm * dthe2)
                        * (w_nb[i][j+1][k] - w_nb[i][j-1][k])
                        + m.w.x[i][j][k] / (rmsinthe * dphi2)
                        * (w_nb[i][j][k+1] - w_nb[i][j][k-1])
                        + (m.w.x[i][j][k] * m.u.x[i][j][k]
                        + m.v.x[i][j][k] * m.w.x[i][j][k] * cotthe) / rm
                        + (m.r.x[i][j][k+1] - m.r.x[i][j][k-1]) / (rmsinthe * dphi2)
                        * m.t.x[i][j][k] / r_c);
//                        * a2/r_c);

                    // t, r and c are held fixed across the passes: this loop
                    // derives a velocity field consistent with the disturbance
                    // that initDisturbance/initDust placed, so the forcing has
                    // to stay put. Advancing them here (as the
                    // use_basic_circulation = false path used to) is 11 explicit
                    // Euler steps at an RK4-sized dt with no fixed point, and it
                    // diffused away more than half the disturbance before step
                    // 1: peak r_imp 2.158 -> 0.943, peak overpressure -53%.
                    // With them frozen the pressure-gradient forcing is constant
                    // from pass to pass, so this is a genuine fixed-point
                    // iteration on the velocity alone.

                    // The basic circulation is the base state this loop relaxes
                    // ABOUT — it is seeded into u/v/w once before the loop, not
                    // re-added here. Writing "m.u = a + u_atm" per pass added a
                    // fresh copy every iteration on top of the one a already
                    // carried, so with iter_max = 10 the initial wind came out
                    // at 11x the prescribed profile.
                    if(!m.r_ref.empty()){
                        double f_r = 0.0, f_the = 0.0, f_phi = 0.0;
                        m.thermalForce(i, j, k, f_r, f_the, f_phi);
                        a += dt_start * f_r;  b += dt_start * f_the;  cc += dt_start * f_phi;
                    }

                    m.u.x[i][j][k] = a;
                    m.v.x[i][j][k] = b;
                    m.w.x[i][j][k] = cc;

                    m.un.x[i][j][k] = m.u.x[i][j][k];
                    m.vn.x[i][j][k] = m.v.x[i][j][k];
                    m.wn.x[i][j][k] = m.w.x[i][j][k];
                    m.tn.x[i][j][k] = m.t.x[i][j][k];
                    m.rn.x[i][j][k] = m.r.x[i][j][k];
                    m.cn.x[i][j][k] = m.c.x[i][j][k];
                }
            }
        }


    #pragma omp parallel for private(rm, r_c, sinthe, rmsinthe, tathe, cotthe, \
        dtdr, drdr, dcdr, dtdthe, drdthe, dcdthe, dtdphi, drdphi, dcdphi, \
        dudr, dvdr, dwdr, dudthe, dvdthe, dwdthe, dudphi, dvdphi, dwdphi, \
        dtdt, drdt, dcdt, dudt, dvdt, dwdt)
        for(int j = 1; j < m.jm-1; j++){
//            sinthe = sin(m.the.z[j]);
            // Polar clamp applied to all theta-metric terms alike (see the
            // note in the predictor loop above). tathe appears only as a
            // divisor, X/tathe = X*cot(theta), so it is the reciprocal.
            sinthe = std::max(0.4, sin(m.the.z[j]));
            cotthe = cos(m.the.z[j]) / sinthe;
            tathe = sinthe / cos(m.the.z[j]);

            for(int k = 1; k < m.km-1; k++){
                for(int i = 1; i < m.im-1; i++){
                    m.residuum.x[i][j][k] = 0.0;
                    rm = m.rad.z [i];
                    rmsinthe = rm * sinthe;
                    r_c = 1.0 + m.r.x[i][j][k];

                    dtdr   = (m.t.x[i+1][j][k] - m.t.x[i-1][j][k]) / (2.0 * m.dr);
                    drdr   = (m.r.x[i+1][j][k] - m.r.x[i-1][j][k]) / (2.0 * m.dr);
                    dcdr   = (m.c.x[i+1][j][k] - m.c.x[i-1][j][k]) / (2.0 * m.dr);
                    dtdthe = (m.t.x[i][j+1][k] - m.t.x[i][j-1][k]) / (2.0 * m.dthe);
                    drdthe = (m.r.x[i][j+1][k] - m.r.x[i][j-1][k]) / (2.0 * m.dthe);
                    dcdthe = (m.c.x[i][j+1][k] - m.c.x[i][j-1][k]) / (2.0 * m.dthe);
                    dtdphi = (m.t.x[i][j][k+1] - m.t.x[i][j][k-1]) / (2.0 * m.dphi);
                    drdphi = (m.r.x[i][j][k+1] - m.r.x[i][j][k-1]) / (2.0 * m.dphi);
                    dcdphi = (m.c.x[i][j][k+1] - m.c.x[i][j][k-1]) / (2.0 * m.dphi);
                    dudr   = (m.u.x[i+1][j][k] - m.u.x[i-1][j][k]) / (2.0 * m.dr);
                    dvdr   = (m.v.x[i+1][j][k] - m.v.x[i-1][j][k]) / (2.0 * m.dr);
                    dwdr   = (m.w.x[i+1][j][k] - m.w.x[i-1][j][k]) / (2.0 * m.dr);
                    dudthe = (m.u.x[i][j+1][k] - m.u.x[i][j-1][k]) / (2.0 * m.dthe);
                    dvdthe = (m.v.x[i][j+1][k] - m.v.x[i][j-1][k]) / (2.0 * m.dthe);
                    dwdthe = (m.w.x[i][j+1][k] - m.w.x[i][j-1][k]) / (2.0 * m.dthe);
                    dudphi = (m.u.x[i][j][k+1] - m.u.x[i][j][k-1]) / (2.0 * m.dphi);
                    dvdphi = (m.v.x[i][j][k+1] - m.v.x[i][j][k-1]) / (2.0 * m.dphi);
                    dwdphi = (m.w.x[i][j][k+1] - m.w.x[i][j][k-1]) / (2.0 * m.dphi);


                    dtdt = - m.u.x[i][j][k] * dtdr - m.v.x[i][j][k] * dtdthe / rm
                           - m.w.x[i][j][k] * dtdphi / rmsinthe;
                    if(m.use_expansion_cooling)
                        dtdt -= (m.kappa - 1.0) * m.t.x[i][j][k] / rm
                                * (2.0 * m.u.x[i][j][k] + rm * dudr
                                + m.v.x[i][j][k] / tathe + dvdthe + dwdphi / sinthe);
                    dtdt -= m.riseCooling(i, j, k);
                    // Density is 1 + r, so continuity needs 1 + r in front of
                    // the divergence; the original start value uses r alone.
                    drdt = - (m.use_full_density_rate ? r_c : m.r.x[i][j][k]) / rm
                           * (2.0 * m.u.x[i][j][k] + rm * dudr
                           + m.v.x[i][j][k] / tathe
                           + dvdthe + dwdphi / sinthe)
                           - m.u.x[i][j][k] * drdr
                           - m.v.x[i][j][k] / rm * drdthe
                           - m.w.x[i][j][k] / rmsinthe * drdphi;
                    dcdt = - m.u.x[i][j][k] * dcdr - m.v.x[i][j][k] * dcdthe / rm
                           - m.w.x[i][j][k] * dcdphi/rmsinthe;
                    dudt = - m.u.x[i][j][k] * dudr - m.v.x[i][j][k] * dudthe / rm
                           - m.w.x[i][j][k] * dudphi/rmsinthe
                           + (m.v.x[i][j][k] * m.v.x[i][j][k] + m.w.x[i][j][k]
                           * m.w.x[i][j][k]) / rm
                           - m.t.x[i][j][k] / r_c * drdr;
                    if(vertical_balance) dudt += m.u_bal[i*m.jm + j];
                    dudt += m.buoyancy(i, j, k);
                    dvdt = - m.u.x[i][j][k] * dvdr - m.v.x[i][j][k] * dvdthe / rm
                           - m.w.x[i][j][k] * dvdphi / rmsinthe
                           - (m.u.x[i][j][k] * m.v.x[i][j][k] - m.w.x[i][j][k]
                           * m.w.x[i][j][k] * cotthe) / rm
                           - m.t.x[i][j][k] / r_c * drdthe / rm;
                    dwdt = - m.u.x[i][j][k] * dwdr - m.v.x[i][j][k] * dwdthe / rm
                           - m.w.x[i][j][k] * dwdphi / rmsinthe
                           - (m.w.x[i][j][k] * m.u.x[i][j][k] + m.v.x[i][j][k]
                           * m.w.x[i][j][k] * cotthe)/rm
                           - m.t.x[i][j][k] / r_c * drdphi / rmsinthe;

                    // Coriolis force with the solver's signs (end of RK_RHS); the
                    // original start values leave it out (ASTIM-RGAP).
                    if(m.use_coriolis && m.use_coriolis_start_rates){
                        const double cor = m.get_coriolis_coeff() * cos(m.the.z[j]);
                        dvdt += cor * m.w.x[i][j][k];
                        dwdt -= cor * m.v.x[i][j][k];
                    }

                    if(!m.r_ref.empty()){
                        double f_r = 0.0, f_the = 0.0, f_phi = 0.0;
                        m.thermalForce(i, j, k, f_r, f_the, f_phi);
                        dudt += f_r;  dvdt += f_the;  dwdt += f_phi;
                    }

                    m.zt.x[i][j][k] = dtdt;
                    m.zr.x[i][j][k] = drdt;
                    m.zc.x[i][j][k] = dcdt;
                    m.zu.x[i][j][k] = dudt;
                    m.zv.x[i][j][k] = dvdt;
                    m.zw.x[i][j][k] = dwdt;

                    m.ztn.x[i][j][k] = m.zt.x[i][j][k];
                    m.zrn.x[i][j][k] = m.zr.x[i][j][k];
                    m.zcn.x[i][j][k] = m.zc.x[i][j][k];
                    m.zun.x[i][j][k] = m.zu.x[i][j][k];
                    m.zvn.x[i][j][k] = m.zv.x[i][j][k];
                    m.zwn.x[i][j][k] = m.zw.x[i][j][k];
                }
            }
        }

    #pragma omp parallel for private(rm, sinthe, rmsinthe, tathe, \
        drdr, drdthe, drdphi, dudr, dvdthe, dwdphi)
        for(int j = 1; j < m.jm-1; j++){
//            sinthe = sin(m.the.z[j]);
            // Polar clamp, consistently (see the note in the predictor loop).
            sinthe = std::max(0.4, sin(m.the.z[j]));
            tathe = sinthe / cos(m.the.z[j]);
            for(int k = 1; k < m.km-1; k++){
                for(int i = 1; i < m.im-1; i++){
                    rm = m.rad.z[i];
                    rmsinthe = rm * sinthe;

                    drdr   = (m.r.x[i+1][j][k] - m.r.x[i-1][j][k]) / dr2;
                    drdthe = (m.r.x[i][j+1][k] - m.r.x[i][j-1][k]) / dthe2;
                    drdphi = (m.r.x[i][j][k+1] - m.r.x[i][j][k-1]) / dphi2;
                    dudr   = (m.u.x[i+1][j][k] - m.u.x[i-1][j][k]) / dr2;
                    dvdthe = (m.v.x[i][j+1][k] - m.v.x[i][j-1][k]) / dthe2;
                    dwdphi = (m.w.x[i][j][k+1] - m.w.x[i][j][k-1]) / dphi2;

                    m.residuum.x[i][j][k] = - m.r.x[i][j][k]/rm
                        * (2.0 * m.u.x[i][j][k]
                        + rm * dudr + m.v.x[i][j][k]/tathe
                        + dvdthe + dwdphi/sinthe)
                        - m.u.x[i][j][k] * drdr
                        - m.v.x[i][j][k]/rm * drdthe
                        - m.w.x[i][j][k]/rmsinthe * drdphi;
                }
            }
        }
        iter++;
    }


    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for initVelocity\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: initVelocity end ......................." << endl;
    return;
}
/*
*
*/
