/*
 * Asteroid Impact Model (ASTIM)
 * Standalone Runge-Kutta solver class for the impact model.
 * Declared as friend of cImpactModel so it may access all private members
 * through the stored reference.
 *
 * This is a header-only file: it contains the SolutionProcedureImp class and all
 * inline method bodies. Modeled on BC_Imp.h.
 *
 * The 4-stage Runge-Kutta integrator advances 6 coupled 2nd-order ODEs
 * (t, r, u, v, w, c) plus their first-time-derivatives (zt, zr, zu, zv, zw, zc).
 * Per-cell coefficients K_*, K_d*, and forcing f_* are recomputed at each
 * sub-stage by RK_RHS, which approximates ~150 first-, second-, and mixed
 * spatial derivatives in spherical coordinates.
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
class Array;

using namespace std;

// =============================================================================
// MUSCL slope-limited upwind first derivative (minmod limiter).
//
// For the 1st-order space derivatives that participate in the advection of the
// state (u · ∂q/∂r etc.), centered differences are non-dissipative and let
// 2-Δx oscillations grow at steep fronts when the base flow advects them
// asymmetrically. We replace them with a minmod-limited 2nd-order upwind
// reconstruction:
//
//   slope_i = minmod(q[i] - q[i-1], q[i+1] - q[i])
//   ∂q/∂x ≈ ((q_i + 0.5·slope_i) - (q_{i-1} + 0.5·slope_{i-1})) / dx     (u ≥ 0)
//   ∂q/∂x ≈ ((q_{i+1} - 0.5·slope_{i+1}) - (q_i - 0.5·slope_i)) / dx     (u <  0)
//
// 2nd-order spatial derivatives stay centered — they enter as Laplacian-like
// terms and benefit from the centered accuracy.
//
// Caveat: this code stores its equations in 2nd-order-in-time form, not the
// canonical 1st-order conservation form for which MUSCL was designed. So the
// upwinding here is applied to the 1st-order spatial derivatives only; it is
// *not* a flux-limited finite-volume scheme. The stability gain comes from
// killing the centered-difference odd-even decoupling at steep fronts when
// asymmetric advection (e.g. use_basic_circulation = true) drives the wave.
// =============================================================================
static inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return std::fabs(a) < std::fabs(b) ? a : b;
}

static inline double muscl_dq(double qm2, double qm1, double q0, double qp1, double qp2,
                               double u, double dx) {
    const double slope_m1 = minmod(qm1 - qm2, q0  - qm1);
    const double slope_0  = minmod(q0  - qm1, qp1 - q0);
    const double slope_p1 = minmod(qp1 - q0,  qp2 - qp1);
    if (u >= 0.0) {
        return ((q0  + 0.5 * slope_0)  - (qm1 + 0.5 * slope_m1)) / dx;
    } else {
        return ((qp1 - 0.5 * slope_p1) - (q0  - 0.5 * slope_0))  / dx;
    }
}

class SolutionProcedureImp {
public:

    explicit SolutionProcedureImp(cImpactModel& model) : m(model) {}

    // Drives the full 4-stage RK update for all interior cells, then calls
    // restoreVariables(1.0) to copy the new state back into the working arrays.
    void run();

private:

    // The same step with all cells going through the stages together (use_common_stages).
    void runCommonStages();

    cImpactModel& m;

    // Where RK_RHS reads the neighbours of a cell (t, r, u, v, w, c): the working arrays,
    // which this step is already changing, or with use_frozen_neighbours a copy of them
    // from the start of the step.
    double*** nb[6] = { m.t.x, m.r.x, m.u.x, m.v.x, m.w.x, m.c.x };

    // Computes the per-cell coefficient and forcing arrays
    // (K_t..K_c, K_dt..K_dc, ft..fc) at index (i,j,k). Reads the current
    // state of t/r/u/v/w/c/zt/zr/zu/zv/zw/zc and their neighbours.
    void RK_RHS(int i, int j, int k);
};


// -----------------------------------------------------------------------
// Inline implementation  (header-only, like BC_Imp.h)
// -----------------------------------------------------------------------
#include "cImpactModel.h"


// =============================================================================
// RK_RHS — recompute per-cell coefficient and forcing arrays at (i, j, k).
// Reads the current state of t/r/u/v/w/c/zt/zr/zu/zv/zw/zc and writes
// K_t..K_c, K_dt..K_dc, and ft..fc at [i][j][k] only.
// =============================================================================
inline void SolutionProcedureImp::RK_RHS(int i, int j, int k){
    double dudr, dudthe, dudphi,
        dvdr, dvdthe, dvdphi,
        dwdr, dwdthe, dwdphi,
        drdr, drdthe, drdphi,
        dtdr, dtdthe, dtdphi,
        dcdr, dcdthe, dcdphi;
    double d2udr2, d2udthe2, d2udphi2,
        d2vdr2, d2vdthe2, d2vdphi2,
        d2wdr2, d2wdthe2, d2wdphi2,
        d2rdr2, d2rdthe2, d2rdphi2,
        d2tdr2, d2tdthe2, d2tdphi2,
        d2cdr2, d2cdthe2, d2cdphi2;
    double d2udrdthe, d2udrdphi, d2udthedphi,
        d2vdrdthe, d2vdrdphi, d2vdthedphi,
        d2wdrdthe, d2wdrdphi, d2wdthedphi,
        d2tdrdthe, d2tdrdphi, d2tdthedphi,
        d2rdrdthe, d2rdrdphi, d2rdthedphi,
        d2cdrdthe, d2cdrdphi, d2cdthedphi;
    double d2udrdt, d2udthedt, d2udphidt,
        d2vdrdt, d2vdthedt, d2vdphidt,
        d2wdrdt, d2wdthedt, d2wdphidt,
        d2tdrdt, d2tdthedt, d2tdphidt,
        d2rdrdt, d2rdthedt, d2rdphidt,
        d2cdrdt, d2cdthedt, d2cdphidt;

    double dudt, dvdt, dwdt, drdt, dtdt, dcdt;

    double*** const t_nb = nb[0];
    double*** const r_nb = nb[1];
    double*** const u_nb = nb[2];
    double*** const v_nb = nb[3];
    double*** const w_nb = nb[4];
    double*** const c_nb = nb[5];

    const double dr   = m.dr;
    const double dthe = m.dthe;
    const double dphi = m.dphi;

    double dr2 = dr * dr;
    double dthe2 = dthe * dthe;
    double dphi2 = dphi * dphi;
    double rm = m.rad.z[i];
    double rm2 = rm * rm;
//    double sinthe = sin(m.the.z[j]);
    double sinthe = std::max(0.4, sin(m.the.z[j]));
    double sinthe2 = sinthe * sinthe;
    double costhe = cos(m.the.z[j]);
    // Polar clamp: cot(theta) and 1/tan(theta) carry the same 1/sin(theta)
    // singularity as the phi-metric above, so they take the same clamped sine.
    // tathe appears only as a divisor (X/tathe = X*cot(theta)).
    double cotthe = costhe/sinthe;
    double tathe = sinthe/costhe;
    double rmsinthe = rm * sinthe;
    double rmtathe = rm * tathe;
    // Floor (1 + r) so the ~12 divisions by r_c below cannot explode if a
    // mid-substage state has r ≤ -1. ValueLimitationImp clamps r at the end
    // of each step, but during the RK substages r is updated in-place and may
    // briefly leave its safe range — without this floor a single bad cell
    // contaminates the whole step via Inf.
    double r_c = 1.0 + m.r.x[i][j][k];
//    if(!std::isfinite(r_c) || r_c < 0.1) r_c = 0.1;
//    double a2 = 1.0;
    double a2 = m.t.x[i][j][k];
    // Factor of the pressure part in d2udrdt .. d2wdphidt, the space derivatives
    // of du/dt, dv/dt, dw/dt. They drive the density equation and the advective
    // part (V * grad(dV/dt)) of the wind equations. The original sign is opposite
    // to that of the momentum equations (-t/r_c * grad r); the switch corrects it.
    const double a2_dr = m.use_correct_pressure_sign ? -a2 : a2;



/*
// preparation of 1. order space derivatives — MUSCL slope-limited upwind
// where the 5-point stencil fits, centered fallback at the radial / lateral /
// longitudinal edges (i = 1, im-2 etc.) so we never index out of bounds.
// Upwinding uses the local advecting velocity component for each direction:
// u for r-derivatives, v for θ-derivatives, w for φ-derivatives.
    const bool wide_r   = (i >= 2 && i <= m.im - 3);
    const bool wide_the = (j >= 2 && j <= m.jm - 3);
    const bool wide_phi = (k >= 2 && k <= m.km - 3);

    const double u_loc = m.u.x[i][j][k];
    const double v_loc = m.v.x[i][j][k];
    const double w_loc = m.w.x[i][j][k];

    auto dq_r = [&](Array& q, double vel) -> double {
        if (wide_r) {
            return muscl_dq(q.x[i-2][j][k], q.x[i-1][j][k], q.x[i][j][k],
                            q.x[i+1][j][k], q.x[i+2][j][k], vel, dr);
        }
        return (q.x[i+1][j][k] - q.x[i-1][j][k]) / (2.0 * dr);
    };
    auto dq_the = [&](Array& q, double vel) -> double {
        if (wide_the) {
            return muscl_dq(q.x[i][j-2][k], q.x[i][j-1][k], q.x[i][j][k],
                            q.x[i][j+1][k], q.x[i][j+2][k], vel, dthe);
        }
        return (q.x[i][j+1][k] - q.x[i][j-1][k]) / (2.0 * dthe);
    };
    auto dq_phi = [&](Array& q, double vel) -> double {
        if (wide_phi) {
            return muscl_dq(q.x[i][j][k-2], q.x[i][j][k-1], q.x[i][j][k],
                            q.x[i][j][k+1], q.x[i][j][k+2], vel, dphi);
        }
        return (q.x[i][j][k+1] - q.x[i][j][k-1]) / (2.0 * dphi);
    };

    dtdr = dq_r(m.t, u_loc);
    drdr = dq_r(m.r, u_loc);
    dudr = dq_r(m.u, u_loc);
    dvdr = dq_r(m.v, u_loc);
    dwdr = dq_r(m.w, u_loc);
    dcdr = dq_r(m.c, u_loc);

    dtdthe = dq_the(m.t, v_loc);
    drdthe = dq_the(m.r, v_loc);
    dudthe = dq_the(m.u, v_loc);
    dvdthe = dq_the(m.v, v_loc);
    dwdthe = dq_the(m.w, v_loc);
    dcdthe = dq_the(m.c, v_loc);

    dtdphi = dq_phi(m.t, w_loc);
    drdphi = dq_phi(m.r, w_loc);
    dudphi = dq_phi(m.u, w_loc);
    dvdphi = dq_phi(m.v, w_loc);
    dwdphi = dq_phi(m.w, w_loc);
    dcdphi = dq_phi(m.c, w_loc);
*/


// preparation of 1. order space derivatives
    dtdr = (t_nb[i+1][j][k] - t_nb[i-1][j][k])/(2.0 * dr);
    drdr = (r_nb[i+1][j][k] - r_nb[i-1][j][k])/(2.0 * dr);
    dudr = (u_nb[i+1][j][k] - u_nb[i-1][j][k])/(2.0 * dr);
    dvdr = (v_nb[i+1][j][k] - v_nb[i-1][j][k])/(2.0 * dr);
    dwdr = (w_nb[i+1][j][k] - w_nb[i-1][j][k])/(2.0 * dr);
    dcdr = (c_nb[i+1][j][k] - c_nb[i-1][j][k])/(2.0 * dr);

    dtdthe = (t_nb[i][j+1][k] - t_nb[i][j-1][k])/(2.0 * dthe);
    drdthe = (r_nb[i][j+1][k] - r_nb[i][j-1][k])/(2.0 * dthe);
    dudthe = (u_nb[i][j+1][k] - u_nb[i][j-1][k])/(2.0 * dthe);
    dvdthe = (v_nb[i][j+1][k] - v_nb[i][j-1][k])/(2.0 * dthe);
    dwdthe = (w_nb[i][j+1][k] - w_nb[i][j-1][k])/(2.0 * dthe);
    dcdthe = (c_nb[i][j+1][k] - c_nb[i][j-1][k])/(2.0 * dthe);

    dtdphi = (t_nb[i][j][k+1] - t_nb[i][j][k-1])/(2.0 * dphi);
    drdphi = (r_nb[i][j][k+1] - r_nb[i][j][k-1])/(2.0 * dphi);
    dudphi = (u_nb[i][j][k+1] - u_nb[i][j][k-1])/(2.0 * dphi);
    dvdphi = (v_nb[i][j][k+1] - v_nb[i][j][k-1])/(2.0 * dphi);
    dwdphi = (w_nb[i][j][k+1] - w_nb[i][j][k-1])/(2.0 * dphi);
    dcdphi = (c_nb[i][j][k+1] - c_nb[i][j][k-1])/(2.0 * dphi);


// preparation of 2. order space derivatives
    d2tdr2 = (t_nb[i+1][j][k] - 2.0 * m.t.x[i][j][k] + t_nb[i-1][j][k])/dr2;
    d2rdr2 = (r_nb[i+1][j][k] - 2.0 * m.r.x[i][j][k] + r_nb[i-1][j][k])/dr2;
    d2udr2 = (u_nb[i+1][j][k] - 2.0 * m.u.x[i][j][k] + u_nb[i-1][j][k])/dr2;
    d2vdr2 = (v_nb[i+1][j][k] - 2.0 * m.v.x[i][j][k] + v_nb[i-1][j][k])/dr2;
    d2wdr2 = (w_nb[i+1][j][k] - 2.0 * m.w.x[i][j][k] + w_nb[i-1][j][k])/dr2;
    d2cdr2 = (c_nb[i+1][j][k] - 2.0 * m.c.x[i][j][k] + c_nb[i-1][j][k])/dr2;

    d2tdthe2 = (t_nb[i][j+1][k] - 2.0 * m.t.x[i][j][k] + t_nb[i][j-1][k])/dthe2;
    d2rdthe2 = (r_nb[i][j+1][k] - 2.0 * m.r.x[i][j][k] + r_nb[i][j-1][k])/dthe2;
    d2udthe2 = (u_nb[i][j+1][k] - 2.0 * m.u.x[i][j][k] + u_nb[i][j-1][k])/dthe2;
    d2vdthe2 = (v_nb[i][j+1][k] - 2.0 * m.v.x[i][j][k] + v_nb[i][j-1][k])/dthe2;
    d2wdthe2 = (w_nb[i][j+1][k] - 2.0 * m.w.x[i][j][k] + w_nb[i][j-1][k])/dthe2;
    d2cdthe2 = (c_nb[i][j+1][k] - 2.0 * m.c.x[i][j][k] + c_nb[i][j-1][k])/dthe2;

    d2tdphi2 = (t_nb[i][j][k+1] - 2.0 * m.t.x[i][j][k] + t_nb[i][j][k-1])/dphi2;
    d2rdphi2 = (r_nb[i][j][k+1] - 2.0 * m.r.x[i][j][k] + r_nb[i][j][k-1])/dphi2;
    d2udphi2 = (u_nb[i][j][k+1] - 2.0 * m.u.x[i][j][k] + u_nb[i][j][k-1])/dphi2;
    d2vdphi2 = (v_nb[i][j][k+1] - 2.0 * m.v.x[i][j][k] + v_nb[i][j][k-1])/dphi2;
    d2wdphi2 = (w_nb[i][j][k+1] - 2.0 * m.w.x[i][j][k] + w_nb[i][j][k-1])/dphi2;
    d2cdphi2 = (c_nb[i][j][k+1] - 2.0 * m.c.x[i][j][k] + c_nb[i][j][k-1])/dphi2;

// preparation of 2. order mixed space derivatives
    d2tdrdthe = (t_nb[i+1][j+1][k] + t_nb[i-1][j-1][k]
        - t_nb[i+1][j-1][k] - t_nb[i-1][j+1][k])/(4.0 * dr * dthe);
    d2rdrdthe = (r_nb[i+1][j+1][k] + r_nb[i-1][j-1][k]
        - r_nb[i+1][j-1][k] - r_nb[i-1][j+1][k])/(4.0 * dr * dthe);
    d2udrdthe = (u_nb[i+1][j+1][k] + u_nb[i-1][j-1][k]
        - u_nb[i+1][j-1][k] - u_nb[i-1][j+1][k])/(4.0 * dr * dthe);
    d2vdrdthe = (v_nb[i+1][j+1][k] + v_nb[i-1][j-1][k]
        - v_nb[i+1][j-1][k] - v_nb[i-1][j+1][k])/(4.0 * dr * dthe);
    d2wdrdthe = (w_nb[i+1][j+1][k] + w_nb[i-1][j-1][k]
        - w_nb[i+1][j-1][k] - w_nb[i-1][j+1][k])/(4.0 * dr * dthe);
    d2cdrdthe = (c_nb[i+1][j+1][k] + c_nb[i-1][j-1][k]
        - c_nb[i+1][j-1][k] - c_nb[i-1][j+1][k])/(4.0 * dr * dthe);

    d2tdrdphi = (t_nb[i+1][j][k+1] + t_nb[i-1][j][k-1]
        - t_nb[i+1][j][k-1] - t_nb[i-1][j][k+1])/(4.0 * dr * dphi);
    d2rdrdphi = (r_nb[i+1][j][k+1] + r_nb[i-1][j][k-1]
        - r_nb[i+1][j][k-1] - r_nb[i-1][j][k+1])/(4.0 * dr * dphi);
    d2udrdphi = (u_nb[i+1][j][k+1] + u_nb[i-1][j][k-1]
        - u_nb[i+1][j][k-1] - u_nb[i-1][j][k+1])/(4.0 * dr * dphi);
    d2vdrdphi = (v_nb[i+1][j][k+1] + v_nb[i-1][j][k-1]
        - v_nb[i+1][j][k-1] - v_nb[i-1][j][k+1])/(4.0 * dr * dphi);
    d2wdrdphi = (w_nb[i+1][j][k+1] + w_nb[i-1][j][k-1]
        - w_nb[i+1][j][k-1] - w_nb[i-1][j][k+1])/(4.0 * dr * dphi);
    d2cdrdphi = (c_nb[i+1][j][k+1] + c_nb[i-1][j][k-1]
        - c_nb[i+1][j][k-1] - c_nb[i-1][j][k+1])/(4.0 * dr * dphi);

    d2tdthedphi = (t_nb[i][j+1][k+1] + t_nb[i][j-1][k-1]
        - t_nb[i][j+1][k-1] - t_nb[i][j-1][k+1])/(4.0 * dthe * dphi);
    d2rdthedphi = (r_nb[i][j+1][k+1] + r_nb[i][j-1][k-1]
        - r_nb[i][j+1][k-1] - r_nb[i][j-1][k+1])/(4.0 * dthe * dphi);
    d2udthedphi = (u_nb[i][j+1][k+1] + u_nb[i][j-1][k-1]
        - u_nb[i][j+1][k-1] - u_nb[i][j-1][k+1])/(4.0 * dthe * dphi);
    d2vdthedphi = (v_nb[i][j+1][k+1] + v_nb[i][j-1][k-1]
        - v_nb[i][j+1][k-1] - v_nb[i][j-1][k+1])/(4.0 * dthe * dphi);
    d2wdthedphi = (w_nb[i][j+1][k+1] + w_nb[i][j-1][k-1]
        - w_nb[i][j+1][k-1] - w_nb[i][j-1][k+1])/(4.0 * dthe * dphi);
    d2cdthedphi = (c_nb[i][j+1][k+1] + c_nb[i][j-1][k-1]
        - c_nb[i][j+1][k-1] - c_nb[i][j-1][k+1])/(4.0 * dthe * dphi);

// preparation of 2. order mixed time derivatives
    d2tdrdt = - m.u.x[i][j][k] * d2tdr2 - m.v.x[i][j][k] * d2tdrdthe/rm
            - m.w.x[i][j][k] * d2tdrdphi/rmsinthe
            - dudr * dtdr
            - (- m.v.x[i][j][k]/rm2 + dvdr/rm) * dtdthe
            - (- m.w.x[i][j][k]/(rm2 * sinthe) + dwdr/rmsinthe) * dtdphi;
    d2tdthedt = - m.u.x[i][j][k] * d2tdrdthe - m.v.x[i][j][k] * d2tdthe2/rm
            - m.w.x[i][j][k] * d2tdthedphi/rmsinthe
            - dudthe * dtdr - dvdthe * dtdthe/rm
            - (- m.w.x[i][j][k] * costhe/(rm * sinthe2) + dwdthe/rmsinthe) * dtdphi;
    d2tdphidt = - m.u.x[i][j][k] * d2tdrdphi - m.v.x[i][j][k] * d2tdthedphi/rm
            - m.w.x[i][j][k] * d2tdphi2/rmsinthe
            - dudphi * dtdr - dvdphi/rm * dtdthe
            - dwdphi/rmsinthe * dtdphi;

    // use_expansion_cooling: dt/dt has the extra term -S, S = (kappa-1)*t*div(V).
    // Its space derivatives go in here, dS/dt into ft below.
    const double gm1 = m.kappa - 1.0;
    double div = 0.0;
    if(m.use_expansion_cooling){
        const double uu = m.u.x[i][j][k], vv = m.v.x[i][j][k];
        div = dudr + (2.0*uu + vv*cotthe + dvdthe)/rm + dwdphi/rmsinthe;
        const double div_r = d2udr2 + d2vdrdthe/rm + d2wdrdphi/rmsinthe
            + (2.0*dudr + dvdr*cotthe)/rm
            - (2.0*uu + vv*cotthe + dvdthe + dwdphi/sinthe)/rm2;
        const double div_the = d2udrdthe + d2vdthe2/rm + d2wdthedphi/rmsinthe
            + (2.0*dudthe + dvdthe*cotthe - vv/sinthe2)/rm
            - dwdphi*costhe/(rm*sinthe2);
        const double div_phi = d2udrdphi + d2vdthedphi/rm + d2wdphi2/rmsinthe
            + (2.0*dudphi + dvdphi*cotthe)/rm;
        d2tdrdt   -= gm1*(dtdr  *div + a2*div_r);
        d2tdthedt -= gm1*(dtdthe*div + a2*div_the);
        d2tdphidt -= gm1*(dtdphi*div + a2*div_phi);
    }

    // use_rising_air_cooling: dt/dt has the extra term -Q, Q = C*t*u with C = cooling.
    // Its space derivatives go in here, dQ/dt into ft below.
    const bool rise_cooling = m.cooling_on();
    if(rise_cooling){
        const double* const C = &m.cooling[i*m.jm + j];
        const int jm = m.jm;
        d2tdrdt   -= (C[jm]*t_nb[i+1][j][k]*u_nb[i+1][j][k] - C[-jm]*t_nb[i-1][j][k]*u_nb[i-1][j][k])/(2.0 * dr);
        d2tdthedt -= (C[1]*t_nb[i][j+1][k]*u_nb[i][j+1][k] - C[-1]*t_nb[i][j-1][k]*u_nb[i][j-1][k])/(2.0 * dthe);
        d2tdphidt -= C[0]*(t_nb[i][j][k+1]*u_nb[i][j][k+1] - t_nb[i][j][k-1]*u_nb[i][j][k-1])/(2.0 * dphi);
    }

    d2rdrdt = - m.u.x[i][j][k] * d2rdr2 - m.v.x[i][j][k]/rm * d2rdrdthe
            - m.w.x[i][j][k]/rmsinthe * d2rdrdphi
            - (2.0 * m.u.x[i][j][k]/rm + 2.0 * dudr + m.v.x[i][j][k]/rmtathe
            + dvdthe/rm + dwdphi/rmsinthe) * drdr
            + (m.v.x[i][j][k]/rm2 - dvdr/rm) * drdthe
            + (m.w.x[i][j][k]/(rm2 * sinthe) - dwdr/rmsinthe) * drdphi
            - r_c * (d2udr2 + d2vdrdthe/rm + d2wdrdphi/rmsinthe)
            + r_c/rm2 * (- 2.0 * rm * dudr - rm * dvdr/tathe + 2.0 * m.u.x[i][j][k]
            + m.v.x[i][j][k]/tathe + dvdthe + dwdphi/sinthe);
    d2rdthedt = - m.u.x[i][j][k] * d2rdrdthe - m.v.x[i][j][k]/rm * d2rdthe2
            - m.w.x[i][j][k]/rmsinthe * d2rdthedphi
            - (2.0 * m.u.x[i][j][k]/rm + dudr + m.v.x[i][j][k]/rmtathe
            + dvdthe/rm + dwdphi/rmsinthe) * drdthe - dudthe * drdr
            + (m.w.x[i][j][k] * costhe/(rm * sinthe2) - dwdthe/rmsinthe) * drdphi
            - r_c * (d2udrdthe + d2vdthe2/rm + d2wdthedphi/rmsinthe)
            - r_c/rm * (2.0 * dudthe + dvdthe/tathe - dwdphi * costhe/sinthe2
            + m.v.x[i][j][k]/sinthe2 );
    d2rdphidt = - m.u.x[i][j][k] * d2rdrdphi - m.v.x[i][j][k]/rm * d2rdthedphi
            - m.w.x[i][j][k]/rmsinthe * d2rdphi2
            - (2.0 * m.u.x[i][j][k]/rm + dudr + m.v.x[i][j][k]/rmtathe + dvdthe/rm
            + 2.0 * dwdphi/rmsinthe) * drdphi
            - dudphi * drdr - dvdphi/rm * drdthe
            - r_c * (d2udrdphi + d2vdthedphi/rm + d2wdphi2/rmsinthe)
            - r_c/rm * (2.0 * dudphi + dvdphi/tathe);

    d2udrdt = - m.u.x[i][j][k] * d2udr2 - m.v.x[i][j][k] * d2udrdthe/rm
            - m.w.x[i][j][k] * d2udrdphi/rmsinthe
            - dudr * dudr + (m.v.x[i][j][k]/rm2 - dvdr/rm) * dudthe
            + (m.w.x[i][j][k]/(rm2 * sinthe) - dwdr/rmsinthe) * dudphi
            + 2.0/rm * (m.v.x[i][j][k] * dvdr + m.w.x[i][j][k] * dwdr)
            - 1.0/rm2 * (m.v.x[i][j][k] * m.v.x[i][j][k] + m.w.x[i][j][k] * m.w.x[i][j][k])
            - a2_dr/r_c * (- d2rdr2 + 1.0/r_c * drdr * drdr);
    d2udthedt = - m.u.x[i][j][k] * d2udrdthe - m.v.x[i][j][k] * d2udthe2/rm
            - m.w.x[i][j][k] * d2udthedphi/rmsinthe
            - dudthe * dudr - dvdthe * dudthe/rm - dwdthe * dudphi/rmsinthe
            + 2.0/rm * (m.v.x[i][j][k] * dvdthe + m.w.x[i][j][k] * dwdthe)
            + m.w.x[i][j][k] * costhe * dudphi/(rm * sinthe2)
            - a2_dr/r_c * (- d2rdrdthe + 1.0/r_c * drdr * drdthe);
    d2udphidt = - m.u.x[i][j][k] * d2udrdphi - m.v.x[i][j][k] * d2udthedphi/rm
            - m.w.x[i][j][k] * d2udphi2/rmsinthe
            - dudphi * dudr - dvdphi * dudthe/rm - dwdphi * dudphi/rmsinthe
            + 2.0/rm * (m.v.x[i][j][k] * dvdphi + m.w.x[i][j][k] * dwdphi)
            - a2_dr/r_c * (- d2rdrdphi + 1.0/r_c * drdr * drdphi);

    d2vdrdt = - m.u.x[i][j][k] * d2vdr2 - m.v.x[i][j][k] * d2vdrdthe/rm
            - m.w.x[i][j][k] * d2vdrdphi/rmsinthe
            - (m.u.x[i][j][k]/rm + dudr) * dvdr
            + (m.v.x[i][j][k]/rm - dvdr) * dvdthe/rm
            + (m.w.x[i][j][k]/rm - dwdr) * dvdphi/rmsinthe
            + (m.u.x[i][j][k]/rm - dudr) * m.v.x[i][j][k]/rm
            - (m.w.x[i][j][k]/rm - 2.0 * dwdr) * m.w.x[i][j][k]/rm * cotthe
            - a2_dr/(r_c * rm) * (- d2rdrdthe + 1.0/r_c * drdr * drdthe + drdthe/rm);
    d2vdthedt = - m.u.x[i][j][k] * d2vdrdthe - m.v.x[i][j][k] * d2vdthe2/rm
            - m.w.x[i][j][k] * d2vdthedphi/rmsinthe
            - dudthe * dvdr - (m.u.x[i][j][k] + dvdthe) * dvdthe/rm
            - (- m.w.x[i][j][k]/tathe + dwdthe) * dvdphi/rmsinthe
            - m.v.x[i][j][k]/rm * dudthe
            - m.w.x[i][j][k] * m.w.x[i][j][k]/(rm * sinthe2)
            + 2.0 * cotthe/rm * m.w.x[i][j][k] * dwdthe
            - a2_dr/(r_c * rm) * (- d2rdthe2 + 1.0/r_c * drdthe * drdthe);
    d2vdphidt = - m.u.x[i][j][k] * d2vdrdphi - m.v.x[i][j][k] * d2vdthedphi/rm
            - m.w.x[i][j][k] * d2vdphi2/rmsinthe
            - dudphi * dvdr - dvdphi * dvdthe/rm
            - (m.u.x[i][j][k]/rm + dwdphi/rmsinthe) * dvdphi
            - m.v.x[i][j][k]/rm * dudphi
            + 2.0 * m.w.x[i][j][k]/rm * cotthe * dwdphi
            - a2_dr/(r_c * rm) * (- d2rdthedphi + 1.0/r_c * drdthe * drdphi);

    d2wdrdt = - m.u.x[i][j][k] * d2wdr2 - m.v.x[i][j][k] * d2wdrdthe/rm
            - m.w.x[i][j][k] * d2wdrdphi/rmsinthe
            - (m.v.x[i][j][k] * cotthe/rm + dudr + m.u.x[i][j][k]/rm) * dwdr
            + (m.v.x[i][j][k]/rm2 - dvdr/rm) * dwdthe
            + (m.w.x[i][j][k] - rm * dwdr) * dwdphi/(rm2 * sinthe)
            - (dudr + cotthe * dvdr + m.v.x[i][j][k]/rm * cotthe) * m.w.x[i][j][k]/rm
            - a2_dr/(r_c * rmsinthe) * (- d2rdrdphi + 1.0/r_c * drdr * drdphi + drdphi/rm);
    d2wdthedt = - m.u.x[i][j][k] * d2wdrdthe - m.v.x[i][j][k] * d2wdthe2/rm
            - m.w.x[i][j][k] * d2wdthedphi/rmsinthe
            - dudthe * dwdr - (m.u.x[i][j][k] + dvdthe
            + m.v.x[i][j][k] * cotthe) * dwdthe/rm
            + (m.w.x[i][j][k]/tathe - dwdthe) * dwdphi/rmsinthe
            - m.w.x[i][j][k]/rm * dudthe
            - m.w.x[i][j][k] * cotthe/rm * dvdthe
            + m.v.x[i][j][k] * m.w.x[i][j][k]/(rm * sinthe2)
            - a2_dr/(r_c * rmsinthe) * (- d2rdthedphi
            + 1.0/r_c * drdthe * drdphi + drdphi/tathe);
    d2wdphidt = - m.u.x[i][j][k] * d2wdrdphi - m.v.x[i][j][k] * d2wdthedphi/rm
            - m.w.x[i][j][k] * d2wdphi2/rmsinthe
            - dudphi * dwdr - dvdphi * dwdthe/rm
            - (m.u.x[i][j][k] + dwdphi/sinthe + m.v.x[i][j][k] * cotthe) * dwdphi/rm
            - m.w.x[i][j][k]/rm * (dudphi + cotthe * dvdphi)
            - a2_dr/(r_c * rmsinthe) * (- d2rdphi2 + 1.0/r_c * drdphi * drdphi);

    // Temperature part of the space derivatives of -t/r_c * grad(r); the terms
    // above hold t constant.
    if(m.use_temperature_gradient){
        const double fr_r   = drdr/r_c;
        const double fr_the = drdthe/(r_c * rm);
        const double fr_phi = drdphi/(r_c * rmsinthe);
        d2udrdt   -= dtdr   * fr_r;
        d2udthedt -= dtdthe * fr_r;
        d2udphidt -= dtdphi * fr_r;
        d2vdrdt   -= dtdr   * fr_the;
        d2vdthedt -= dtdthe * fr_the;
        d2vdphidt -= dtdphi * fr_the;
        d2wdrdt   -= dtdr   * fr_phi;
        d2wdthedt -= dtdthe * fr_phi;
        d2wdphidt -= dtdphi * fr_phi;
    }

    // Extra force of use_thermal_pressure, X = A*grad(r') - g*grad(t') with
    // A = (1-g)*t/r_c, g = 1/kappa, r' = r - r_ref, t' = t - t_ref (see
    // cImpactModel::thermalForce): its space derivatives, and xt_* = dX/dt.
    double xt_r = 0.0, xt_the = 0.0, xt_phi = 0.0;
    if(!m.r_ref.empty()){
        const int jm = m.jm;
        const std::vector<double>& Rr = m.r_ref;
        const std::vector<double>& Tr = m.t_ref;
        const int c0 = i*jm + j;
        auto d1r  = [&](const std::vector<double>& f){ return (f[c0+jm] - f[c0-jm])/(2.0*dr); };
        auto d1t  = [&](const std::vector<double>& f){ return (f[c0+1] - f[c0-1])/(2.0*dthe); };
        auto d2r  = [&](const std::vector<double>& f){ return (f[c0+jm] - 2.0*f[c0] + f[c0-jm])/dr2; };
        auto d2t  = [&](const std::vector<double>& f){ return (f[c0+1] - 2.0*f[c0] + f[c0-1])/dthe2; };
        auto d2rt = [&](const std::vector<double>& f){
            return (f[c0+jm+1] + f[c0-jm-1] - f[c0+jm-1] - f[c0-jm+1])/(4.0*dr*dthe); };
        const double g = 1.0/m.kappa, A = (1.0 - g)*a2/r_c;
        // grad(A) and dA/dt
        const double A_r   = (1.0 - g)*(dtdr   - a2*drdr/r_c)/r_c;
        const double A_the = (1.0 - g)*(dtdthe - a2*drdthe/r_c)/r_c;
        const double A_phi = (1.0 - g)*(dtdphi - a2*drdphi/r_c)/r_c;
        const double A_t   = (1.0 - g)*(m.zt.x[i][j][k] - a2*m.zr.x[i][j][k]/r_c)/r_c;
        // first and second derivatives of r' and t'
        const double r1 = drdr - d1r(Rr), r2 = drdthe - d1t(Rr), r3 = drdphi;
        const double t2 = dtdthe - d1t(Tr), t3 = dtdphi;
        const double r11 = d2rdr2 - d2r(Rr), r12 = d2rdrdthe - d2rt(Rr), r22 = d2rdthe2 - d2t(Rr);
        const double t11 = d2tdr2 - d2r(Tr), t12 = d2tdrdthe - d2rt(Tr), t22 = d2tdthe2 - d2t(Tr);
        const double X_the = (A*r2 - g*t2)/rm, X_phi = (A*r3 - g*t3)/rmsinthe;
        d2udrdt   += A_r  *r1 + A*r11 - g*t11;
        d2udthedt += A_the*r1 + A*r12 - g*t12;
        d2udphidt += A_phi*r1 + A*d2rdrdphi - g*d2tdrdphi;
        d2vdrdt   += (A_r  *r2 + A*r12 - g*t12)/rm - X_the/rm;
        d2vdthedt += (A_the*r2 + A*r22 - g*t22)/rm;
        d2vdphidt += (A_phi*r2 + A*d2rdthedphi - g*d2tdthedphi)/rm;
        d2wdrdt   += (A_r  *r3 + A*d2rdrdphi - g*d2tdrdphi)/rmsinthe - X_phi/rm;
        d2wdthedt += (A_the*r3 + A*d2rdthedphi - g*d2tdthedphi)/rmsinthe - X_phi*cotthe;
        d2wdphidt += (A_phi*r3 + A*d2rdphi2 - g*d2tdphi2)/rmsinthe;
        xt_r   =  A_t*r1 + A*d2rdrdt   - g*d2tdrdt;
        xt_the = (A_t*r2 + A*d2rdthedt - g*d2tdthedt)/rm;
        xt_phi = (A_t*r3 + A*d2rdphidt - g*d2tdphidt)/rmsinthe;
    }

    // Space derivatives of the constant force that holds the balanced start
    // density. It has no time derivative, so fu itself is not changed.
    if(!m.u_bal.empty()){
        d2udrdt   += m.u_bal_dr[i*m.jm + j];
        d2udthedt += m.u_bal_dthe[i*m.jm + j];
    }

    // Buoyancy g*(t/t_ref - 1) in du/dt (use_buoyancy): its space derivatives. Its time
    // derivative goes into fu below. Taken as differences of t/t_ref, so that they
    // vanish exactly in the start state.
    if(m.lift_on()){
        const double* const B = &m.lift[i*m.jm + j];
        const int jm = m.jm;
        d2udrdt   += (B[jm]*t_nb[i+1][j][k] - B[-jm]*t_nb[i-1][j][k])/(2.0 * dr);
        d2udthedt += (B[1]*t_nb[i][j+1][k] - B[-1]*t_nb[i][j-1][k])/(2.0 * dthe);
        d2udphidt += B[0]*dtdphi;
    }

    // Space derivatives of the Coriolis part of dv/dt = + C cos(the) w and
    // dw/dt = - C cos(the) v (see the end of this function). cos(the) is not
    // polar-clamped there, so its derivative is the true - sin(the).
    if(m.use_coriolis && m.use_coriolis_derivatives){
        const double cor =
            m.get_coriolis_coeff();
        const double sin_true = sin(m.the.z[j]);
        d2vdrdt   += cor * costhe * dwdr;
        d2vdthedt += cor * (costhe * dwdthe - sin_true * m.w.x[i][j][k]);
        d2vdphidt += cor * costhe * dwdphi;
        d2wdrdt   -= cor * costhe * dvdr;
        d2wdthedt -= cor * (costhe * dvdthe - sin_true * m.v.x[i][j][k]);
        d2wdphidt -= cor * costhe * dvdphi;
    }


    d2cdrdt = - m.u.x[i][j][k] * d2cdr2 - m.v.x[i][j][k] * d2cdrdthe/rm
            - m.w.x[i][j][k] * d2cdrdphi/rmsinthe
            - dudr * dcdr
            - (- m.v.x[i][j][k]/rm2 + dvdr/rm) * dcdthe
            - (- m.w.x[i][j][k]/(rm2 * sinthe) + dwdr/rmsinthe) * dcdphi;
    d2cdthedt = - m.u.x[i][j][k] * d2cdrdthe - m.v.x[i][j][k] * d2cdthe2/rm
            - m.w.x[i][j][k] * d2cdthedphi/rmsinthe
            - dudthe * dcdr - dvdthe * dcdthe/rm
            - (- m.w.x[i][j][k] * costhe/(rm * sinthe2) + dwdthe/rmsinthe) * dcdphi;
    d2cdphidt = - m.u.x[i][j][k] * d2cdrdphi - m.v.x[i][j][k] * d2cdthedphi/rm
            - m.w.x[i][j][k] * d2cdphi2/rmsinthe
            - dudphi * dcdr - dvdphi/rm * dcdthe
            - dwdphi/rmsinthe * dcdphi;

// preparation for the 4-step Runge-Kutta solution scheme applied to a set of 2. order differential equations in time
// set of equations:
//          d²u/dt² + K_u * u + K_du * du/dt + fu = 0
// zu = du/dt
// dzu/dt = d²u/dt² =  - K_u * u - K_du * du/dt - fu

    dtdt = m.zt.x[i][j][k];
    drdt = m.zr.x[i][j][k];
    dudt = m.zu.x[i][j][k];
    dvdt = m.zv.x[i][j][k];
    dwdt = m.zw.x[i][j][k];
    dcdt = m.zc.x[i][j][k];

// coefficients of the variables
    m.K_t.x[i][j][k] = 0.0;
    m.K_r.x[i][j][k] = d2udrdt + d2vdthedt/rm + d2wdphidt/rmsinthe;
    m.K_u.x[i][j][k] = d2udrdt;
    m.K_v.x[i][j][k] = d2vdthedt/rm;
    m.K_w.x[i][j][k] = d2wdphidt/rmsinthe;
    m.K_c.x[i][j][k] = 0.0;

// coefficient of 1.order time derivative of the variables
    m.K_dt.x[i][j][k] = 0.0;
    m.K_dr.x[i][j][k] = 2.0 * m.u.x[i][j][k]/rm + dudr
                        + m.v.x[i][j][k]/rmtathe
                        + dvdthe/rm + dwdphi/rmsinthe;
    m.K_du.x[i][j][k] = dudr;
    m.K_dv.x[i][j][k] = dvdthe/rm + m.u.x[i][j][k]/rm;
    m.K_dw.x[i][j][k] = dwdphi/rmsinthe + m.u.x[i][j][k]/rm + m.v.x[i][j][k] * cotthe/rm;
    m.K_dc.x[i][j][k] = 0.0;

    m.ft.x[i][j][k] =
        dtdr * dudt
        + dtdthe/rm * dvdt
        + dtdphi/rmsinthe * dwdt
        + m.u.x[i][j][k] * d2tdrdt
        + m.v.x[i][j][k]/rm * d2tdthedt
        + m.w.x[i][j][k]/rmsinthe * d2tdphidt;
    if(m.use_expansion_cooling)
        m.ft.x[i][j][k] += gm1 * (dtdt * div
            + a2 * (d2udrdt + d2vdthedt/rm + d2wdphidt/rmsinthe
                    + (2.0 * dudt + cotthe * dvdt)/rm));
    if(rise_cooling)
        m.ft.x[i][j][k] += m.cooling[i*m.jm + j] * (a2 * dudt + m.u.x[i][j][k] * dtdt);

    m.fr.x[i][j][k] =
        d2udrdt + d2vdthedt/rm + d2wdphidt/rmsinthe
        + m.u.x[i][j][k] * d2rdrdt
        + m.v.x[i][j][k]/rm * d2rdthedt
        + m.w.x[i][j][k]/rmsinthe * d2rdphidt
        + (2.0 * r_c/rm + drdr) * dudt
        + (r_c/rmtathe + drdthe/rm) * dvdt
        + drdphi/rmsinthe * dwdt;
/*
    // ------------------------------------------------------------------
    // Artificial Laplacian viscosity (final formulation).
    //
    // Two channels:
    //
    //   STATE SPREADING — for r and t.
    //     We add  ν·∇²·q  directly to the forcing (not to ∇²·zq). In this
    //     2nd-order-in-time scheme this is dimensionally a wave equation
    //     for q at sound speed √ν, not Fickian diffusion — but that's
    //     exactly what spreads the steep central gradients each step and
    //     prevents the pressure-gradient transient from feeding back into u.
    //     The "proper" diffusion-of-zq form acts only on the rate of q,
    //     too slow for the central feedback; it let zt explode at n=1.
    //
    //   KINEMATIC VISCOSITY — for u, v, w.
    //     We subtract ν·∇²·zq from fq (proper diffusion of dq/dt). This
    //     dissipates kinetic energy at steep velocity gradients without
    //     adding extra dispersion to u itself.
    //
    // POLAR WEIGHTING:
    //   The Laplacian's φ-component has a 1/sin²(θ) factor that blows up
    //   to ~3300 at 89°. Tiny inconsistencies in q between j=179 and the
    //   pole row j=180 (set by bcTheta to the longitudinal mean) become
    //   huge spurious diffusion contributions at the polar boundary. We
    //   multiply every diffusion term by sin(θ) so it vanishes at the
    //   poles and is full strength at the equator. Without this weighting,
    //   zt explodes at the antipode (89°S) at n=1.
    //
    // Diffusion CFL: ν · dt / dx² < 0.5. With dx_min ≈ dthe ≈ 0.0175 and
    // dt = 1e-4 the cap is ≈ 1.5. nu_vel = 0.05 and nu_state = 0.01 stay
    // well within margin. Tune nu_state DOWN if r over-diffuses, nu_vel
    // UP if u still grows at the centre.
    // ------------------------------------------------------------------
    constexpr double nu_vel   = 0.05;                                   // wave-eq dispersion on (u, v, w) z-form (kin. visc.)
    constexpr double nu_state = 0.01;                                   // wave-eq dispersion on (r, t)
    const double pole_w = sinthe;                                       // sin(θ): 1 at equator, 0 at poles

    const double inv_rm2sin2 = 1.0 / (rm2 * sinthe2);

    auto laplacian = [&](Array& q) -> double {
        const double d2dr   = (q.x[i+1][j][k] - 2.0*q.x[i][j][k] + q.x[i-1][j][k]) / dr2;
        const double d2dthe = (q.x[i][j+1][k] - 2.0*q.x[i][j][k] + q.x[i][j-1][k]) / dthe2;
        const double d2dphi = (q.x[i][j][k+1] - 2.0*q.x[i][j][k] + q.x[i][j][k-1]) / dphi2;
        return d2dr + d2dthe / rm2 + d2dphi * inv_rm2sin2;
    };

    // State spreading on r, t — Laplacian of the state itself (wave-eq form).
    m.fr.x[i][j][k] -= pole_w * nu_state * laplacian(m.r);
    m.ft.x[i][j][k] -= pole_w * nu_state * laplacian(m.t);
*/


    m.fu.x[i][j][k] =
        (dudthe/rm - 2.0 * m.v.x[i][j][k]/rm) * dvdt
        + (dudphi/rmsinthe - 2.0/rm * m.w.x[i][j][k]) * dwdt
        + m.v.x[i][j][k]/rm * d2udthedt
        + m.w.x[i][j][k]/rmsinthe * d2udphidt
        + a2/r_c * d2rdrdt
        - a2/(r_c * r_c) * drdr * drdt;

    m.fv.x[i][j][k] =
        (dvdr + m.v.x[i][j][k]/rm) * dudt
        + (dvdphi/rmsinthe - 2.0 * m.w.x[i][j][k] * cotthe/rm) * dwdt
        + m.u.x[i][j][k] * d2vdrdt
        + m.w.x[i][j][k]/rmsinthe * d2vdphidt
        + a2/(r_c * rm) * d2rdthedt
        - a2/(r_c * r_c * rm) * drdthe * drdt;

    m.fw.x[i][j][k] =
        (dwdr + m.w.x[i][j][k]/rm) * dudt
        + (dwdthe/rm + m.w.x[i][j][k] * cotthe/rm) * dvdt
        + m.u.x[i][j][k] * d2wdrdt + m.v.x[i][j][k]/rm * d2wdthedt
        + a2/(r_c * rmsinthe) * d2rdphidt
        - a2/(r_c * r_c * rmsinthe) * drdphi * drdt;

    // The same for the time derivative of the pressure force. It enters f with
    // the opposite sign, like the density part above.
    if(m.use_temperature_gradient){
        m.fu.x[i][j][k] += dtdt * drdr/r_c;
        m.fv.x[i][j][k] += dtdt * drdthe/(r_c * rm);
        m.fw.x[i][j][k] += dtdt * drdphi/(r_c * rmsinthe);
    }

    if(!m.r_ref.empty()){
        m.fu.x[i][j][k] -= xt_r;
        m.fv.x[i][j][k] -= xt_the;
        m.fw.x[i][j][k] -= xt_phi;
    }

    if(m.lift_on()) m.fu.x[i][j][k] -= m.lift[i*m.jm + j] * dtdt;

    m.fc.x[i][j][k] =
        dcdr * dudt
        + dcdthe/rm * dvdt
        + dcdphi/rmsinthe * dwdt
        + m.u.x[i][j][k] * d2cdrdt
        + m.v.x[i][j][k]/rm * d2cdthedt
        + m.w.x[i][j][k]/rmsinthe * d2cdphidt;

    // ------------------------------------------------------------------
    // Coriolis, traditional approximation (keep only Omega_r = Omega cos(the);
    // the non-traditional Omega_the terms are dropped, as in ATOM). With the
    // colatitude convention the0 = 0 at the north pole, v south-positive and
    // w east-positive, the MOMENTUM equations gain
    //     dv/dt += + C cos(the) * w
    //     dw/dt += - C cos(the) * v
    // But this solver integrates the TIME-DIFFERENTIATED momentum equations
    //     d2v/dt2 = - K_v v - K_dv zv - fv,
    // so what enters here is d/dt of the above, and a term appearing in dv/dt
    // as +X contributes -dX/dt to fv (compare the pressure-gradient term
    // a2/(r_c*rm) * d2rdthedt against its -(dr/dthe)/rm form in the momentum
    // equation). cos(the) is time-independent, so:
    //     fv -= C cos(the) * zw
    //     fw += C cos(the) * zv
    // No dt factor: RK4 applies its own. ATOM carried an extra *dt here for a
    // while, which made Coriolis enter as dt^2 and left it ~1/dt too weak
    // against advection — the trades never regenerated.
    if(m.use_coriolis){
        const double coriolis_coeff =
            m.get_coriolis_coeff();
        m.fv.x[i][j][k] -= coriolis_coeff * costhe * dwdt;
        m.fw.x[i][j][k] += coriolis_coeff * costhe * dvdt;
    }
/*
    // Velocity (u, v, w) diffusion — kinematic viscosity (proper diffusion-of-z
    // form). Applied after fu / fv / fw are set so the assignments above don't
    // clobber it. Pole-weighted to avoid the 1/sin²(θ) blow-up.
    m.fu.x[i][j][k] -= pole_w * nu_vel * laplacian(m.zu);
    m.fv.x[i][j][k] -= pole_w * nu_vel * laplacian(m.zv);
    m.fw.x[i][j][k] -= pole_w * nu_vel * laplacian(m.zw);
*/
}


// =============================================================================
// run() — drives the 4-stage Runge-Kutta integration over all interior cells.
// Outer i-loop is parallelised; per-cell scratch (kt1..kc4, lt1..lc4, a*, az*)
// is private per thread. Inside the loop body, RK_RHS is invoked between RK
// substages to refresh the per-cell coefficient arrays K_*/K_d*/f_*.
// =============================================================================
inline void SolutionProcedureImp::runCommonStages(){
    const int im = m.im, jm = m.jm, km = m.km;
    const double dt = m.dt;
    Array* const X[6]  = { &m.t,   &m.r,   &m.u,   &m.v,   &m.w,   &m.c };
    Array* const Z[6]  = { &m.zt,  &m.zr,  &m.zu,  &m.zv,  &m.zw,  &m.zc };
    Array* const Xn[6] = { &m.tn,  &m.rn,  &m.un,  &m.vn,  &m.wn,  &m.cn };
    Array* const Zn[6] = { &m.ztn, &m.zrn, &m.zun, &m.zvn, &m.zwn, &m.zcn };
    Array* const K[6]  = { &m.K_t,  &m.K_r,  &m.K_u,  &m.K_v,  &m.K_w,  &m.K_c };
    Array* const Kd[6] = { &m.K_dt, &m.K_dr, &m.K_du, &m.K_dv, &m.K_dw, &m.K_dc };
    Array* const f[6]  = { &m.ft,   &m.fr,   &m.fu,   &m.fv,   &m.fw,   &m.fc };
    Array* const X0 = m.start_state;
    Array* const Z0 = m.start_state + 6;
    for(int q = 0; q < 12; q++)
        if(!m.start_state[q].x) m.start_state[q].initArray(im, jm, km, 0.0);

    const double weight[4] = { dt/6.0, dt/3.0, dt/3.0, dt/6.0 };
    const double ahead[3]  = { 0.5*dt, 0.5*dt, dt };                    // from the start to the next stage

    for(int s = 0; s < 4; s++){
        for(int q = 0; q < 6; q++){
            m.freezeNeighbours(q, *X[q]);
            nb[q] = m.nb_state[q].x;
        }
        #pragma omp parallel for schedule(static)
        for(int i = 1; i < im-1; i++)
            for(int j = 1; j < jm-1; j++)
                for(int k = 1; k < km-1; k++){
                    RK_RHS(i, j, k);                                    // at the state of this stage
                    for(int q = 0; q < 6; q++){
                        double& x = X[q]->x[i][j][k];
                        double& z = Z[q]->x[i][j][k];
                        const double dx = z;
                        const double dz = - K[q]->x[i][j][k] * x - Kd[q]->x[i][j][k] * z - f[q]->x[i][j][k];
                        if(s == 0){
                            X0[q].x[i][j][k] = Xn[q]->x[i][j][k] = x;
                            Z0[q].x[i][j][k] = Zn[q]->x[i][j][k] = z;
                        }
                        Xn[q]->x[i][j][k] += weight[s] * dx;
                        Zn[q]->x[i][j][k] += weight[s] * dz;
                        if(s < 3){
                            x = X0[q].x[i][j][k] + ahead[s] * dx;
                            z = Z0[q].x[i][j][k] + ahead[s] * dz;
                        }
                    }
                }
    }
}


inline void SolutionProcedureImp::run(){
    cout << endl << "      ASTIM: solveRungeKutta begin ......................." << endl;

    if(m.use_common_stages){
        runCommonStages();
        m.restoreVariables(1.0);
        cout << "      ASTIM: solveRungeKutta end ......................." << endl;
        return;
    }

    const int im = m.im, jm = 181, km = 361;
    const double dt = m.dt;

    auto begin = std::chrono::high_resolution_clock::now();

    // The loop below stores the intermediate stages in the working arrays. Without the
    // copy a cell sees some neighbours already advanced and others not, depending on the
    // direction and on the number of threads (ASTIM-THREADS).
    if(m.use_frozen_neighbours){
        const Array* const state[6] = { &m.t, &m.r, &m.u, &m.v, &m.w, &m.c };
        for(int f = 0; f < 6; f++){
            m.freezeNeighbours(f, *state[f]);
            nb[f] = m.nb_state[f].x;
        }
    }

    #pragma omp parallel for schedule(static)
    for(int i = 1; i < im-1; i++){

        // 4-step Runge-Kutta method for 2. order ODEs (per-thread scratch)
        double kt1, kt2, kt3, kt4, lt1, lt2, lt3, lt4,
            kr1, kr2, kr3, kr4, lr1, lr2, lr3, lr4,
            ku1, ku2, ku3, ku4, lu1, lu2, lu3, lu4,
            kv1, kv2, kv3, kv4, lv1, lv2, lv3, lv4,
            kw1, kw2, kw3, kw4, lw1, lw2, lw3, lw4,
            kc1, kc2, kc3, kc4, lc1, lc2, lc3, lc4;

        double at, ar, au, av, aw, ac, azt, azr, azu, azv, azw, azc;

        for(int j = 1; j < jm-1; j++){
            for(int k = 1; k < km-1; k++){

// keeping constant the variables of the last time step
                at = m.t.x[i][j][k];
                ar = m.r.x[i][j][k];
                au = m.u.x[i][j][k];
                av = m.v.x[i][j][k];
                aw = m.w.x[i][j][k];
                ac = m.c.x[i][j][k];

                azt = m.zt.x[i][j][k];
                azr = m.zr.x[i][j][k];
                azu = m.zu.x[i][j][k];
                azv = m.zv.x[i][j][k];
                azw = m.zw.x[i][j][k];
                azc = m.zc.x[i][j][k];

                // Evaluate the coefficient/forcing arrays at the state this
                // step STARTS from, before substage 1 consumes them. RK_RHS
                // used to be called only BETWEEN substages, so l*1 was built
                // from the K_*/K_d*/f_* left behind by the previous time step —
                // evaluated at that step's substage-3 intermediate state. That
                // is a first-order inconsistency in an otherwise 4th-order
                // scheme, and it made the coefficients carry-over state, so a
                // restart could not reproduce an uninterrupted run without
                // saving all 18 of them alongside the prognostic fields.
                // Substages 2-4 are unaffected: the call that used to sit after
                // the block below evaluated at this same state, since that block
                // only writes the saved values back.
                RK_RHS(i, j, k);

// 1. Runge-Kutta step
                kt1 = azt;
                kr1 = azr;
                ku1 = azu;
                kv1 = azv;
                kw1 = azw;
                kc1 = azc;

                lt1 = - m.K_t.x[i][j][k] * at
                    - m.K_dt.x[i][j][k] * azt - m.ft.x[i][j][k];
                lr1 = - m.K_r.x[i][j][k] * ar
                    - m.K_dr.x[i][j][k] * azr - m.fr.x[i][j][k];
                lu1 = - m.K_u.x[i][j][k] * au
                    - m.K_du.x[i][j][k] * azu - m.fu.x[i][j][k];
                lv1 = - m.K_v.x[i][j][k] * av
                    - m.K_dv.x[i][j][k] * azv - m.fv.x[i][j][k];
                lw1 = - m.K_w.x[i][j][k] * aw
                    - m.K_dw.x[i][j][k] * azw - m.fw.x[i][j][k];
                lc1 = - m.K_c.x[i][j][k] * ac
                    - m.K_dc.x[i][j][k] * azc - m.fc.x[i][j][k];

// preparation of new right hand sides for the 2. time step
                m.t.x[i][j][k] = at;
                m.r.x[i][j][k] = ar;
                m.u.x[i][j][k] = au;
                m.v.x[i][j][k] = av;
                m.w.x[i][j][k] = aw;
                m.c.x[i][j][k] = ac;

                m.zt.x[i][j][k] = azt;
                m.zr.x[i][j][k] = azr;
                m.zu.x[i][j][k] = azu;
                m.zv.x[i][j][k] = azv;
                m.zw.x[i][j][k] = azw;
                m.zc.x[i][j][k] = azc;


// 2. Runge-Kutta step
                kt2 = azt + 0.5 * dt * lt1;
                kr2 = azr + 0.5 * dt * lr1;
                ku2 = azu + 0.5 * dt * lu1;
                kv2 = azv + 0.5 * dt * lv1;
                kw2 = azw + 0.5 * dt * lw1;
                kc2 = azc + 0.5 * dt * lc1;

                lt2 = - m.K_t.x[i][j][k] * (at + 0.5 * dt * kt1)
                    - m.K_dt.x[i][j][k] * (azt + 0.5 * dt * lt1)
                    - m.ft.x[i][j][k];
                lr2 = - m.K_r.x[i][j][k] * (ar + 0.5 * dt * kr1)
                    - m.K_dr.x[i][j][k] * (azr + 0.5 * dt * lr1)
                    - m.fr.x[i][j][k];
                lu2 = - m.K_u.x[i][j][k] * (au + 0.5 * dt * ku1)
                    - m.K_du.x[i][j][k] * (azu + 0.5 * dt * lu1)
                    - m.fu.x[i][j][k];
                lv2 = - m.K_v.x[i][j][k] * (av + 0.5 * dt * kv1)
                    - m.K_dv.x[i][j][k] * (azv + 0.5 * dt * lv1)
                    - m.fv.x[i][j][k];
                lw2 = - m.K_w.x[i][j][k] * (aw + 0.5 * dt * kw1)
                    - m.K_dw.x[i][j][k] * (azw + 0.5 * dt * lw1)
                    - m.fw.x[i][j][k];
                lc2 = - m.K_c.x[i][j][k] * (ac + 0.5 * dt * kc1)
                    - m.K_dc.x[i][j][k] * (azc + 0.5 * dt * lc1)
                    - m.fc.x[i][j][k];

// preparation of new right hand sides for the 3. time step
                m.t.x[i][j][k] = at + 0.5 * dt * kt1;
                m.r.x[i][j][k] = ar + 0.5 * dt * kr1;
                m.u.x[i][j][k] = au + 0.5 * dt * ku1;
                m.v.x[i][j][k] = av + 0.5 * dt * kv1;
                m.w.x[i][j][k] = aw + 0.5 * dt * kw1;
                m.c.x[i][j][k] = ac + 0.5 * dt * kc1;

                m.zt.x[i][j][k] = azt + 0.5 * dt * lt1;
                m.zr.x[i][j][k] = azr + 0.5 * dt * lr1;
                m.zu.x[i][j][k] = azu + 0.5 * dt * lu1;
                m.zv.x[i][j][k] = azv + 0.5 * dt * lv1;
                m.zw.x[i][j][k] = azw + 0.5 * dt * lw1;
                m.zc.x[i][j][k] = azc + 0.5 * dt * lc1;

                RK_RHS(i, j, k);


// 3. Runge-Kutta step
                kt3 = azt + 0.5 * dt * lt2;
                kr3 = azr + 0.5 * dt * lr2;
                ku3 = azu + 0.5 * dt * lu2;
                kv3 = azv + 0.5 * dt * lv2;
                kw3 = azw + 0.5 * dt * lw2;
                kc3 = azc + 0.5 * dt * lc2;

                lt3 = - m.K_t.x[i][j][k] * (at + 0.5 * dt * kt2)
                    - m.K_dt.x[i][j][k] * (azt + 0.5 * dt * lt2)
                    - m.ft.x[i][j][k];
                lr3 = - m.K_r.x[i][j][k] * (ar + 0.5 * dt * kr2)
                    - m.K_dr.x[i][j][k] * (azr + 0.5 * dt * lr2)
                    - m.fr.x[i][j][k];
                lu3 = - m.K_u.x[i][j][k] * (au + 0.5 * dt * ku2)
                    - m.K_du.x[i][j][k] * (azu + 0.5 * dt * lu2)
                    - m.fu.x[i][j][k];
                lv3 = - m.K_v.x[i][j][k] * (av + 0.5 * dt * kv2)
                    - m.K_dv.x[i][j][k] * (azv + 0.5 * dt * lv2)
                    - m.fv.x[i][j][k];
                lw3 = - m.K_w.x[i][j][k] * (aw + 0.5 * dt * kw2)
                    - m.K_dw.x[i][j][k] * (azw + 0.5 * dt * lw2)
                    - m.fw.x[i][j][k];
                lc3 = - m.K_c.x[i][j][k] * (ac + 0.5 * dt * kc2)
                    - m.K_dc.x[i][j][k] * (azc + 0.5 * dt * lc2)
                    - m.fc.x[i][j][k];

// preparation of new right hand sides for the 4. time step
                m.t.x[i][j][k] = at + 0.5 * dt * kt2;
                m.r.x[i][j][k] = ar + 0.5 * dt * kr2;
                m.u.x[i][j][k] = au + 0.5 * dt * ku2;
                m.v.x[i][j][k] = av + 0.5 * dt * kv2;
                m.w.x[i][j][k] = aw + 0.5 * dt * kw2;
                m.c.x[i][j][k] = ac + 0.5 * dt * kc2;

                m.zt.x[i][j][k] = azt + 0.5 * dt * lt2;
                m.zr.x[i][j][k] = azr + 0.5 * dt * lr2;
                m.zu.x[i][j][k] = azu + 0.5 * dt * lu2;
                m.zv.x[i][j][k] = azv + 0.5 * dt * lv2;
                m.zw.x[i][j][k] = azw + 0.5 * dt * lw2;
                m.zc.x[i][j][k] = azc + 0.5 * dt * lc2;

                RK_RHS(i, j, k);


// 4. Runge-Kutta step, final results of the 4-step Runge-Kutta Method
                kt4 = azt + dt * lt3;
                kr4 = azr + dt * lr3;
                ku4 = azu + dt * lu3;
                kv4 = azv + dt * lv3;
                kw4 = azw + dt * lw3;
                kc4 = azc + dt * lc3;

                lt4 = - m.K_t.x[i][j][k] * (at + dt * kt3)
                    - m.K_dt.x[i][j][k] * (azt + dt * lt3)
                    - m.ft.x[i][j][k];
                lr4 = - m.K_r.x[i][j][k] * (ar + dt * kr3)
                    - m.K_dr.x[i][j][k] * (azr + dt * lr3)
                    - m.fr.x[i][j][k];
                lu4 = - m.K_u.x[i][j][k] * (au + dt * ku3)
                    - m.K_du.x[i][j][k] * (azu + dt * lu3)
                    - m.fu.x[i][j][k];
                lv4 = - m.K_v.x[i][j][k] * (av + dt * kv3)
                    - m.K_dv.x[i][j][k] * (azv + dt * lv3)
                    - m.fv.x[i][j][k];
                lw4 = - m.K_w.x[i][j][k] * (aw + dt * kw3)
                    - m.K_dw.x[i][j][k] * (azw + dt * lw3)
                    - m.fw.x[i][j][k];
                lc4 = - m.K_c.x[i][j][k] * (ac + dt * kc3)
                    - m.K_dc.x[i][j][k] * (azc + dt * lc3)
                    - m.fc.x[i][j][k];

                m.tn.x[i][j][k] = at + dt/6.0 * (kt1 + 2.0 * kt2 + 2.0 * kt3 + kt4);
                m.rn.x[i][j][k] = ar + dt/6.0 * (kr1 + 2.0 * kr2 + 2.0 * kr3 + kr4);
                m.un.x[i][j][k] = au + dt/6.0 * (ku1 + 2.0 * ku2 + 2.0 * ku3 + ku4);
                m.vn.x[i][j][k] = av + dt/6.0 * (kv1 + 2.0 * kv2 + 2.0 * kv3 + kv4);
                m.wn.x[i][j][k] = aw + dt/6.0 * (kw1 + 2.0 * kw2 + 2.0 * kw3 + kw4);
                m.cn.x[i][j][k] = ac + dt/6.0 * (kc1 + 2.0 * kc2 + 2.0 * kc3 + kc4);

                m.ztn.x[i][j][k] = azt + dt/6.0 * (lt1 + 2.0 * lt2 + 2.0 * lt3 + lt4);
                m.zrn.x[i][j][k] = azr + dt/6.0 * (lr1 + 2.0 * lr2 + 2.0 * lr3 + lr4);
                m.zun.x[i][j][k] = azu + dt/6.0 * (lu1 + 2.0 * lu2 + 2.0 * lu3 + lu4);
                m.zvn.x[i][j][k] = azv + dt/6.0 * (lv1 + 2.0 * lv2 + 2.0 * lv3 + lv4);
                m.zwn.x[i][j][k] = azw + dt/6.0 * (lw1 + 2.0 * lw2 + 2.0 * lw3 + lw4);
                m.zcn.x[i][j][k] = azc + dt/6.0 * (lc1 + 2.0 * lc2 + 2.0 * lc3 + lc4);

            }
        }
    }

    m.restoreVariables(1.0);

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for solveRungeKutta\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: solveRungeKutta end ......................." << endl;
}
