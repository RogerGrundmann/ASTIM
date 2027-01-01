/*
 * Asteroid Impact Model (ASTIM)
 * Standalone boundary-condition class for the impact model.
 * Declared as friend of cImpactModel so it may access all private members
 * through the stored reference.
 *
 * This is a header-only file: it contains the BC_Imp class and all inline
 * method bodies. Modeled on ATJUP's BC_Jup.h.
*/

#pragma once

#include <chrono>
#include <cstdio>
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>

#include "ReflectionTable.h"

class cImpactModel;
class Array;

using namespace std;

class BC_Imp {
public:

    explicit BC_Imp(cImpactModel& model) : m(model) {}

    void bcRadius();
    void bcTheta();
    void bcPhi();
    void bcMountInterior();
    void bcMountReflection();
    void bcMountCorners();
    void bcMountainSurface(string &bathymetry_filepath);

private:
    cImpactModel& m;
};


// -----------------------------------------------------------------------
// Inline implementation  (header-only, like ATJUP's BC_Jup.h)
// -----------------------------------------------------------------------
#include "cImpactModel.h"


inline void BC_Imp::bcRadius()
{
    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13;

    // Primary state and time-derivatives: extrapolate to the outer boundary i = im-1.
    Array* outer[] = {
        &m.t, &m.r, &m.u, &m.v, &m.w, &m.c,
        &m.zt, &m.zr, &m.zu, &m.zv, &m.zw, &m.zc
    };
    const int no = (int)(sizeof(outer) / sizeof(outer[0]));

    // Diagnostic fields: extrapolate to the inner boundary i = 0.
    Array* inner[] = {
        &m.Mach, &m.velocity, &m.speed_sound
    };
    const int ni = (int)(sizeof(inner) / sizeof(inner[0]));

    // 2-point Neumann extrapolation: f[s] = (4/3)f[a] - (1/3)f[b].
    // Preferred over the 3-point cubic (3f[a]-3f[b]+f[c]), which amplifies
    // alternating errors by up to 7x per call (see BC_Jup.h).
    #pragma omp parallel for schedule(static)
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            for(int f = 0; f < no; f++){
                Array& F = *outer[f];
                F.x[im-1][j][k] = c43 * F.x[im-2][j][k] - c13 * F.x[im-3][j][k];
            }
            if(!m.t_ref.empty())
                m.t.x[im-1][j][k] += m.t_ref[(im-1)*jm + j]
                    - (c43 * m.t_ref[(im-2)*jm + j] - c13 * m.t_ref[(im-3)*jm + j]);
            // Zero gradient of the deviation from the balanced density.
            if(!m.r_bal.empty())
                m.r.x[im-1][j][k] += m.r_bal[(im-1)*jm + j]
                    - (c43 * m.r_bal[(im-2)*jm + j] - c13 * m.r_bal[(im-3)*jm + j]);
            // The ground level follows the air above (zero gradient of the deviation from
            // the balanced start state); originally it keeps its start values.
            if(m.use_momentum_rate && !m.use_closed_ground && m.h.x[0][j][k] == 0.0){
                auto ground = [&](Array& F, const std::vector<double>& ref){
                    auto dev = [&](int i){ return F.x[i][j][k] - (ref.empty() ? 0.0 : ref[i*jm + j]); };
                    F.x[0][j][k] = (ref.empty() ? 0.0 : ref[j]) + c43 * dev(1) - c13 * dev(2);
                };
                ground(m.r, m.r_ref.empty() ? m.r_bal : m.r_ref);
                ground(m.t, m.t_ref);
            }
            for(int f = 0; f < ni; f++){
                Array& F = *inner[f];
                F.x[0][j][k] = c43 * F.x[1][j][k] - c13 * F.x[2][j][k];
            }
        }
    }
}


inline void BC_Imp::bcTheta()
{
    const int im = m.im, jm = m.jm, km = m.km;
    (void)m.c43; (void)m.c13;

    // Both poles (j = 0 and j = jm-1) are a single physical point: every k
    // index there maps to the same location on the sphere. The previous
    // per-k Neumann extrapolation produced km different values around the
    // pole, which the interior stencil then read as a sharp φ-gradient and
    // amplified each step. Collapse the pole row to the longitudinal mean of
    // the adjacent ring instead, so the pole is single-valued.
    //
    // The meridional v and azimuthal w have no well-defined direction at the
    // singular point, so we explicitly zero them — keeps the (1/sinθ) and
    // cot(θ) terms in the j=1, jm-2 stencils from being driven by an
    // artefactual pole velocity.
    Array* scalars[] = {
        &m.t, &m.r, &m.u, &m.c,
        &m.zt, &m.zr, &m.zu, &m.zc,
        &m.Mach, &m.velocity, &m.speed_sound
    };
    const int ns = (int)(sizeof(scalars)/sizeof(scalars[0]));

    Array* polar_zeros[] = { &m.v, &m.w, &m.zv, &m.zw };
    const int nz = (int)(sizeof(polar_zeros)/sizeof(polar_zeros[0]));

    const double inv_km = 1.0 / (double)km;

    #pragma omp parallel for schedule(static)
    for(int i = 0; i < im; i++){
        for(int f = 0; f < ns; f++){
            Array& F = *scalars[f];
            double sum_n = 0.0, sum_s = 0.0;
            for(int k = 0; k < km; k++){
                sum_n += F.x[i][1][k];
                sum_s += F.x[i][jm-2][k];
            }
            const double mean_n = sum_n * inv_km;
            const double mean_s = sum_s * inv_km;
            for(int k = 0; k < km; k++){
                F.x[i][0][k]    = mean_n;
                F.x[i][jm-1][k] = mean_s;
            }
        }
        for(int f = 0; f < nz; f++){
            Array& F = *polar_zeros[f];
            for(int k = 0; k < km; k++){
                F.x[i][0][k]    = 0.0;
                F.x[i][jm-1][k] = 0.0;
            }
        }
    }
}


inline void BC_Imp::bcPhi()
{
    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13;

    Array* fields[] = {
        &m.t, &m.r, &m.u, &m.v, &m.w, &m.c,
        &m.zt, &m.zr, &m.zu, &m.zv, &m.zw, &m.zc,
        &m.Mach, &m.velocity, &m.speed_sound, &m.p
    };
    const int nf = (int)(sizeof(fields) / sizeof(fields[0]));

    // 2-point Neumann extrapolation at both phi ends; periodic average closes the wrap.
    #pragma omp parallel for schedule(static)
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            for(int f = 0; f < nf; f++){
                Array& F = *fields[f];
                double lo = c43 * F.x[i][j][1]    - c13 * F.x[i][j][2];
                double hi = c43 * F.x[i][j][km-2] - c13 * F.x[i][j][km-3];
                F.x[i][j][0] = F.x[i][j][km-1] = 0.5*(lo + hi);
            }
        }
    }
}
/*
*
*/
inline void BC_Imp::bcMountInterior(){
    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13; (void)c43; (void)c13;

    cout << endl << "      ASTIM: BC_mount_interior begin ......................." << endl;

    // The cell behind a rock face; with use_free_mountain_air only if it is rock itself.
    auto inside = [&](int i, int j, int k){ return !m.use_free_mountain_air || m.h.x[i][j][k] == 1.0; };

    #pragma omp parallel for
    for(int i = 1; i < im-2; i++){
        for(int j = 3; j < jm-2; j++){
            for(int k = 3; k < km-2; k++){

                if(m.h.x[i][j][k] == 1.0 && inside(i-1, j, k)){

                    m.r.x[i-1][j][k] = 0.0;
                    m.u.x[i-1][j][k] = 0.0;
                    m.v.x[i-1][j][k] = 0.0;
                    m.w.x[i-1][j][k] = 0.0;
                    // c, p left to block 2 below: zeroing them here can hit thin-feature
                    // air cells (i-1 is air for an overhanging or 1-cell-thick segment).

                    m.zt.x[i-1][j][k] = 0.0;
                    m.zr.x[i-1][j][k] = 0.0;
                    m.zu.x[i-1][j][k] = 0.0;
                    m.zv.x[i-1][j][k] = 0.0;
                    m.zw.x[i-1][j][k] = 0.0;
                    m.zc.x[i-1][j][k] = 0.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i][j+1][k] == 0.0))
                    &&((m.h.x[i][j+2][k] == 0.0)&&(m.h.x[i][j+3][k] == 0.0))
                    && inside(i, j-1, k)){  // land north/air

                    m.r.x[i][j-1][k] = 0.0;
                    m.u.x[i][j-1][k] = 0.0;
                    m.v.x[i][j-1][k] = 0.0;
                    m.w.x[i][j-1][k] = 0.0;

                    m.zt.x[i][j-1][k] = 0.0;
                    m.zr.x[i][j-1][k] = 0.0;
                    m.zu.x[i][j-1][k] = 0.0;
                    m.zv.x[i][j-1][k] = 0.0;
                    m.zw.x[i][j-1][k] = 0.0;
                    m.zc.x[i][j-1][k] = 0.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i][j-1][k] == 0.0))
                    &&((m.h.x[i][j-2][k] == 0.0)&&(m.h.x[i][j-3][k] == 0.0))
                    && inside(i, j+1, k)){  // land north/air

                    m.r.x[i][j+1][k] = 0.0;
                    m.u.x[i][j+1][k] = 0.0;
                    m.v.x[i][j+1][k] = 0.0;
                    m.w.x[i][j+1][k] = 0.0;

                    m.zt.x[i][j+1][k] = 0.0;
                    m.zr.x[i][j+1][k] = 0.0;
                    m.zu.x[i][j+1][k] = 0.0;
                    m.zv.x[i][j+1][k] = 0.0;
                    m.zw.x[i][j+1][k] = 0.0;
                    m.zc.x[i][j+1][k] = 0.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i][j][k+1] == 0.0))
                    &&((m.h.x[i][j][k+2] == 0.0)&&(m.h.x[i][j][k+3] == 0.0))
                    && inside(i, j, k-1)){  // land east/air

                    m.r.x[i][j][k-1] = 0.0;
                    m.u.x[i][j][k-1] = 0.0;
                    m.v.x[i][j][k-1] = 0.0;
                    m.w.x[i][j][k-1] = 0.0;

                    m.zt.x[i][j][k-1] = 0.0;
                    m.zr.x[i][j][k-1] = 0.0;
                    m.zu.x[i][j][k-1] = 0.0;
                    m.zv.x[i][j][k-1] = 0.0;
                    m.zw.x[i][j][k-1] = 0.0;
                    m.zc.x[i][j][k-1] = 0.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i][j][k-1] == 0.0))
                    &&((m.h.x[i][j][k-2] == 0.0)&&(m.h.x[i][j][k-3] == 0.0))
                    && inside(i, j, k+1)){  // land east/air

                    m.r.x[i][j][k+1] = 0.0;
                    m.u.x[i][j][k+1] = 0.0;
                    m.v.x[i][j][k+1] = 0.0;
                    m.w.x[i][j][k+1] = 0.0;

                    m.zt.x[i][j][k+1] = 0.0;
                    m.zr.x[i][j][k+1] = 0.0;
                    m.zu.x[i][j][k+1] = 0.0;
                    m.zv.x[i][j][k+1] = 0.0;
                    m.zw.x[i][j][k+1] = 0.0;
                    m.zc.x[i][j][k+1] = 0.0;
                }
            }
        }
    }

    #pragma omp parallel for
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < km; k++){

                if(m.h.x[i][j][k] == 1.0){

                    if(m.t_ref.empty())
                        m.t.x[i][j][k] = m.t.x[0][j][k];
                    else {
                        // Rock next to air keeps the value the reflection gave it;
                        // deeper rock has the background temperature of its height.
                        const bool air =
                               (i < im-1 && m.h.x[i+1][j][k] == 0.0) || (i > 0 && m.h.x[i-1][j][k] == 0.0)
                            || (j < jm-1 && m.h.x[i][j+1][k] == 0.0) || (j > 0 && m.h.x[i][j-1][k] == 0.0)
                            || (k < km-1 && m.h.x[i][j][k+1] == 0.0) || (k > 0 && m.h.x[i][j][k-1] == 0.0);
                        if(!air) m.t.x[i][j][k] = m.t_ref[i*jm + j];
                    }
                    m.c.x[i][j][k] = 0.0;                               // no dust inside rock; matches initDust, prevents stencil leak in RK_RHS
                    m.p.x[i][j][k] = 1.0;

                    m.Mach.x[i][j][k] = 0.0;
                    m.velocity.x[i][j][k] = 0.0;
                    m.speed_sound.x[i][j][k] = 0.0;
                    m.residuum.x[i][j][k] = 0.0;
                }
            }
        }
    }

    cout << "      ASTIM: BC_mount_interior end ......................." << endl;
    return;
}
/*
*
*/
inline void BC_Imp::bcMountReflection()
{
    cout << endl << "      ASTIM: BC_mount_reflection begin ......................." << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13;

    // Outward face-neighbor offsets (radial first, then j, then k).
    const int dirs[6][3] = {
        {+1, 0, 0}, {-1, 0, 0},
        { 0,+1, 0}, { 0,-1, 0},
        { 0, 0,+1}, { 0, 0,-1}
    };

    auto in_bounds = [&](int ii, int jj, int kk){
        return ii>=0 && ii<im && jj>=0 && jj<jm && kk>=0 && kk<km;
    };
    auto is_fluid = [&](int ii, int jj, int kk){
        return in_bounds(ii,jj,kk) && m.h.x[ii][jj][kk] == 0.0;
    };
    auto is_land = [&](int ii, int jj, int kk){
        return in_bounds(ii,jj,kk) && m.h.x[ii][jj][kk] == 1.0;
    };

    // Scalars that get 2-point Neumann extrapolation from the fluid side.
    Array* scalars[] = {&m.t, &m.c, &m.zt, &m.zr, &m.zc, &m.zu, &m.zv, &m.zw};
    const int ns = (int)(sizeof(scalars)/sizeof(scalars[0]));

    // Force the static reflection table to construct serially before any thread
    // hits it. (Avoids racing on first-touch initialization.)
    (void)ReflectionTable::pressure_ratio(2.0, 30.0);

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < im; i++) {
        for (int j = 0; j < jm; j++) {
            for (int k = 0; k < km; k++) {
                if (!is_land(i, j, k)) continue;

                // First fluid face-neighbor sets the outward normal n̂ = (dx,dy,dz).
                int dx = 0, dy = 0, dz = 0;
                bool surface = false;
                for (int d = 0; d < 6 && !surface; d++) {
                    if (is_fluid(i + dirs[d][0], j + dirs[d][1], k + dirs[d][2])) {
                        dx = dirs[d][0];
                        dy = dirs[d][1];
                        dz = dirs[d][2];
                        surface = true;
                    }
                }
                if (!surface) continue;  // deep interior solid: not a reflection cell

                const int fi = i + dx, fj = j + dy, fk = k + dz;

                // Wedge-deflection angle θ_w from the angle between incoming flow and n̂.
                //   α = angle(-v, n̂);  θ_w = π/2 - α  (head-on flow → θ_w = 90°).
                const double uF = m.u.x[fi][fj][fk];
                const double vF = m.v.x[fi][fj][fk];
                const double wF = m.w.x[fi][fj][fk];
                const double speed = std::sqrt(uF*uF + vF*vF + wF*wF);
                const double Mfluid = m.Mach.x[fi][fj][fk];

                // Bad fluid state (NaN/Inf in u/v/w/Mach) → leave the cell alone.
                if (!std::isfinite(uF) || !std::isfinite(vF) || !std::isfinite(wF) ||
                    !std::isfinite(Mfluid) || !std::isfinite(speed)) continue;

                double theta_w_deg = 0.0;
                if (speed > 1e-12) {
                    const double cos_alpha = -(uF*dx + vF*dy + wF*dz) / speed;
                    const double clamped = std::max(-1.0, std::min(1.0, cos_alpha));
                    const double alpha = std::acos(clamped);
                    theta_w_deg = (M_PI/2.0 - alpha) * 180.0 / M_PI;
                    if (theta_w_deg < 0.0) theta_w_deg = 0.0;
                }

                // Cap the regime-aware reflection factor: physical RR/MR ratios can
                // reach ~29 at M=5 (normal-shock limit), but feeding that into r at
                // the wall makes the explicit RK4 loop unstable near the CFL ceiling.
                // 6.0 keeps the qualitative shock-amplification while protecting stability.
                constexpr double F_CAP = 6.0;
                double f = ReflectionTable::pressure_ratio(Mfluid, theta_w_deg);
                if (f > F_CAP) f = F_CAP;

                // Density: amplified by the (capped) reflection factor.
                // With use_balanced_boundary only the deviation is reflected.
                if(m.r_bal.empty())
                    m.r.x[i][j][k] = f * m.r.x[fi][fj][fk];
                else
                    m.r.x[i][j][k] = m.r_bal[i*jm + j]
                        + f * (m.r.x[fi][fj][fk] - m.r_bal[fi*jm + fj]);

                // Remaining scalars: 2-point Neumann from the fluid side, with a
                // 1-point fallback when the second fluid cell is out of bounds / solid.
                const int gi = fi + dx, gj = fj + dy, gk = fk + dz;
                if (is_fluid(gi, gj, gk)) {
                    for (int s = 0; s < ns; s++) {
                        double*** x = scalars[s]->x;
                        x[i][j][k] = c43 * x[fi][fj][fk] - c13 * x[gi][gj][gk];
                    }
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j]
                            - (c43 * m.t_ref[fi*jm + fj] - c13 * m.t_ref[gi*jm + gj]);
                } else {
                    for (int s = 0; s < ns; s++) {
                        scalars[s]->x[i][j][k] = scalars[s]->x[fi][fj][fk];
                    }
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j] - m.t_ref[fi*jm + fj];
                }

                // Velocity: mirror across the surface plane (reverse the n̂ component).
                const double v_dot_n = uF * dx + vF * dy + wF * dz;
                m.u.x[i][j][k] = uF - 2.0 * v_dot_n * dx;
                m.v.x[i][j][k] = vF - 2.0 * v_dot_n * dy;
                m.w.x[i][j][k] = wF - 2.0 * v_dot_n * dz;
            }
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for BC_mount_reflection\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: BC_mount_reflection end ......................." << endl;
}
/*
*
*/
inline void BC_Imp::bcMountCorners(){
    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13; (void)c43; (void)c13;

    cout << endl << "      ASTIM: BC_mount_corners begin ......................." << endl;

    auto begin = std::chrono::high_resolution_clock::now();

// average of corner points

    #pragma omp parallel for
    for(int i = 0; i < im-4; i++){
        for(int j = 1; j < jm-1; j++){
            for(int k = 1; k < km-1; k++){
// j-diretion
                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i+1][j][k] == 0.0)) // land/air
                    &&(m.h.x[i][j+1][k] == 0.0)){                       // sea surface/air

                    m.t.x[i][j][k] = (m.t.x[i+1][j][k] + m.t.x[i][j+1][k])/2.0;
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j]
                            - 0.5 * (m.t_ref[(i+1)*jm + j] + m.t_ref[i*jm + j+1]);
                    m.r.x[i][j][k] = (m.r.x[i+1][j][k] + m.r.x[i][j+1][k])/2.0;
                    if(!m.r_bal.empty())
                        m.r.x[i][j][k] += m.r_bal[i*jm + j]
                            - 0.5 * (m.r_bal[(i+1)*jm + j] + m.r_bal[i*jm + j+1]);
                    m.c.x[i][j][k] = (m.c.x[i+1][j][k] + m.c.x[i][j+1][k])/2.0;
                    m.p.x[i][j][k] = (m.p.x[i+1][j][k] + m.p.x[i][j+1][k])/2.0;

                    m.zt.x[i][j][k] = (m.zt.x[i+1][j][k] + m.zt.x[i][j+1][k])/2.0;
                    m.zr.x[i][j][k] = (m.zr.x[i+1][j][k] + m.zr.x[i][j+1][k])/2.0;
                    m.zc.x[i][j][k] = (m.zc.x[i+1][j][k] + m.zc.x[i][j+1][k])/2.0;

                    m.u.x[i][j][k] = (m.u.x[i+1][j][k] + m.u.x[i][j+1][k])/2.0;
                    m.v.x[i][j][k] = (m.v.x[i+1][j][k] + m.v.x[i][j+1][k])/2.0;
                    m.w.x[i][j][k] = (m.w.x[i+1][j][k] + m.w.x[i][j+1][k])/2.0;

                    m.zu.x[i][j][k] = (m.zu.x[i+1][j][k] + m.zu.x[i][j+1][k])/2.0;
                    m.zv.x[i][j][k] = (m.zv.x[i+1][j][k] + m.zv.x[i][j+1][k])/2.0;
                    m.zw.x[i][j][k] = (m.zw.x[i+1][j][k] + m.zw.x[i][j+1][k])/2.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i+1][j][k] == 0.0)) // land/air
                    &&(m.h.x[i][j-1][k] == 0.0)){                       // sea surface/air

                    m.t.x[i][j][k] = (m.t.x[i+1][j][k] + m.t.x[i][j-1][k])/2.0;
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j]
                            - 0.5 * (m.t_ref[(i+1)*jm + j] + m.t_ref[i*jm + j-1]);
                    m.r.x[i][j][k] = (m.r.x[i+1][j][k] + m.r.x[i][j-1][k])/2.0;
                    if(!m.r_bal.empty())
                        m.r.x[i][j][k] += m.r_bal[i*jm + j]
                            - 0.5 * (m.r_bal[(i+1)*jm + j] + m.r_bal[i*jm + j-1]);
                    m.c.x[i][j][k] = (m.c.x[i+1][j][k] + m.c.x[i][j-1][k])/2.0;
                    m.p.x[i][j][k] = (m.p.x[i+1][j][k] + m.p.x[i][j-1][k])/2.0;

                    m.zt.x[i][j][k] = (m.zt.x[i+1][j][k] + m.zt.x[i][j-1][k])/2.0;
                    m.zr.x[i][j][k] = (m.zr.x[i+1][j][k] + m.zr.x[i][j-1][k])/2.0;
                    m.zc.x[i][j][k] = (m.zc.x[i+1][j][k] + m.zc.x[i][j-1][k])/2.0;

                    m.u.x[i][j][k] = (m.u.x[i+1][j][k] + m.u.x[i][j-1][k])/2.0;
                    m.v.x[i][j][k] = (m.v.x[i+1][j][k] + m.v.x[i][j-1][k])/2.0;
                    m.w.x[i][j][k] = (m.w.x[i+1][j][k] + m.w.x[i][j-1][k])/2.0;

                    m.zu.x[i][j][k] = (m.zu.x[i+1][j][k] + m.zu.x[i][j-1][k])/2.0;
                    m.zv.x[i][j][k] = (m.zv.x[i+1][j][k] + m.zv.x[i][j-1][k])/2.0;
                    m.zw.x[i][j][k] = (m.zw.x[i+1][j][k] + m.zw.x[i][j-1][k])/2.0;
                }
// k-direction
                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i+1][j][k] == 0.0)) // land/air
                    &&(m.h.x[i][j][k+1] == 0.0)){                       // sea surface/air

                    m.t.x[i][j][k] = (m.t.x[i+1][j][k] + m.t.x[i][j][k+1])/2.0;
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j]
                            - 0.5 * (m.t_ref[(i+1)*jm + j] + m.t_ref[i*jm + j]);
                    m.r.x[i][j][k] = (m.r.x[i+1][j][k] + m.r.x[i][j][k+1])/2.0;
                    if(!m.r_bal.empty())
                        m.r.x[i][j][k] += m.r_bal[i*jm + j]
                            - 0.5 * (m.r_bal[(i+1)*jm + j] + m.r_bal[i*jm + j]);
                    m.c.x[i][j][k] = (m.c.x[i+1][j][k] + m.c.x[i][j][k+1])/2.0;
                    m.p.x[i][j][k] = (m.p.x[i+1][j][k] + m.p.x[i][j][k+1])/2.0;

                    m.zt.x[i][j][k] = (m.zt.x[i+1][j][k] + m.zt.x[i][j][k+1])/2.0;
                    m.zr.x[i][j][k] = (m.zr.x[i+1][j][k] + m.zr.x[i][j][k+1])/2.0;
                    m.zc.x[i][j][k] = (m.zc.x[i+1][j][k] + m.zc.x[i][j][k+1])/2.0;

                    m.u.x[i][j][k] = (m.u.x[i+1][j][k] + m.u.x[i][j][k+1])/2.0;
                    m.v.x[i][j][k] = (m.v.x[i+1][j][k] + m.v.x[i][j][k+1])/2.0;
                    m.w.x[i][j][k] = (m.w.x[i+1][j][k] + m.w.x[i][j][k+1])/2.0;

                    m.zu.x[i][j][k] = (m.zu.x[i+1][j][k] + m.zu.x[i][j][k+1])/2.0;
                    m.zv.x[i][j][k] = (m.zv.x[i+1][j][k] + m.zv.x[i][j][k+1])/2.0;
                    m.zw.x[i][j][k] = (m.zw.x[i+1][j][k] + m.zw.x[i][j][k+1])/2.0;
                }

                if(((m.h.x[i][j][k] == 1.0)&&(m.h.x[i+1][j][k] == 0.0)) // land/air
                    &&(m.h.x[i][j][k-1] == 0.0)){                       // sea surface/air

                    m.t.x[i][j][k] = (m.t.x[i+1][j][k] + m.t.x[i][j][k-1])/2.0;
                    if(!m.t_ref.empty())
                        m.t.x[i][j][k] += m.t_ref[i*jm + j]
                            - 0.5 * (m.t_ref[(i+1)*jm + j] + m.t_ref[i*jm + j]);
                    m.r.x[i][j][k] = (m.r.x[i+1][j][k] + m.r.x[i][j][k-1])/2.0;
                    if(!m.r_bal.empty())
                        m.r.x[i][j][k] += m.r_bal[i*jm + j]
                            - 0.5 * (m.r_bal[(i+1)*jm + j] + m.r_bal[i*jm + j]);
                    m.c.x[i][j][k] = (m.c.x[i+1][j][k] + m.c.x[i][j][k-1])/2.0;
                    m.p.x[i][j][k] = (m.p.x[i+1][j][k] + m.p.x[i][j][k-1])/2.0;

                    m.zt.x[i][j][k] = (m.zt.x[i+1][j][k] + m.zt.x[i][j][k-1])/2.0;
                    m.zr.x[i][j][k] = (m.zr.x[i+1][j][k] + m.zr.x[i][j][k-1])/2.0;
                    m.zc.x[i][j][k] = (m.zc.x[i+1][j][k] + m.zc.x[i][j][k-1])/2.0;

                    m.u.x[i][j][k] = (m.u.x[i+1][j][k] + m.u.x[i][j][k-1])/2.0;
                    m.v.x[i][j][k] = (m.v.x[i+1][j][k] + m.v.x[i][j][k-1])/2.0;
                    m.w.x[i][j][k] = (m.w.x[i+1][j][k] + m.w.x[i][j][k-1])/2.0;

                    m.zu.x[i][j][k] = (m.zu.x[i+1][j][k] + m.zu.x[i][j][k-1])/2.0;
                    m.zv.x[i][j][k] = (m.zv.x[i+1][j][k] + m.zv.x[i][j][k-1])/2.0;
                    m.zw.x[i][j][k] = (m.zw.x[i+1][j][k] + m.zw.x[i][j][k-1])/2.0;
                }

            }
        }
    }


    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for BC_mount_corners\n", elapsed.count() * 1e-9);

    cout << "      ASTIM:: BC_mount_corners end ......................." << endl;
    return;
}
/*
*
*/
inline void BC_Imp::bcMountainSurface(string &bathymetry_filepath){
    const int im = m.im, jm = m.jm, km = m.km;
    const double c43 = m.c43, c13 = m.c13; (void)c43; (void)c13;

    cout << endl << "      ASTIM: BC_MountainSurface begin ......................." << endl;
    cout.precision(8);
    cout.setf(ios::fixed);
    double dummy_1 = 0.0;
    double dummy_2 = 0.0;
    double dummy_3 = 0.0;
    int j = 0;
    int k = 0;
    int i_SL = 0;

// default adjustment

    #pragma omp parallel for
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                m.h.x[i][j][k] = 0.0;
            }
        }
    }

// reading data from file Name_Bathymetry_File_Read
    ifstream Name_Bathymetry_File_Read;
    Name_Bathymetry_File_Read.open(bathymetry_filepath);
    if(!Name_Bathymetry_File_Read.is_open()){
        cerr << "ERROR: could not open bathymetry file at " << bathymetry_filepath << "\n";
        abort();
    }
    j = 0;
    k = 0;

    while((j < jm)&&(!Name_Bathymetry_File_Read.eof())){
        while(k < km){

            Name_Bathymetry_File_Read >> dummy_1;
            Name_Bathymetry_File_Read >> dummy_2;
            Name_Bathymetry_File_Read >> dummy_3;

            if(dummy_3 <= 0.0){
                m.h.x[0][j][k] = 0.0;
            }

            if(dummy_3 >= 0.0){
                i_SL = m.il * (dummy_3/m.L_atm);
                for(int i = 0; i <= i_SL; i++){
                    m.h.x[i][j][k] = 1.0;
                }
            }
            k++;
        }
    k = 0;
    j++;
    }

// rewriting bathymetrical data from -180° _ 0° _ +180° coordinate system to 0°- 360°
    int l = 0;

//    #pragma omp parallel for
    for(int k = 180; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                m.aux.x[i][j][l] = m.h.x[i][j][k];
            }
        }
        l++;
    }

//    #pragma omp parallel for
    for(int k = 0; k < 180; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                m.aux.x[i][j][l] = m.h.x[i][j][k];
            }
        }
        l++;
    }

//    #pragma omp parallel for
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                m.h.x[i][j][k] = m.aux.x[i][j][k];
            }
        }
    }

    cout << "      ASTIM: BC_MountainSurface end ......................." << endl;
    return;
}


