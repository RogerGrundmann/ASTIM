/*
 * Asteroid Impact Model (ASTIM)
 * Steady atmospheric circulation initializer.
 *
 * Ported from ATOM_Precipitation/atmosphere/VelocityInitializer.h. Lays down
 * a Hadley/Ferrel/polar cell pattern in (u, v, w) before the impact
 * disturbance, so the density bump is advected by the basic flow.
 *
 * Coefficient set synced with ATOM_Precipitation d7e015f (via 24ff23a, 090421f):
 * explicit 15deg trade nodes with the w diagonals split so they survive the
 * interpolation, surface zonal-wind bands at observed magnitudes, and the
 * stronger northern Hadley surface branch. The NH/SH asymmetry of the v_atm
 * surface value at j=75/105 (4.0 vs 3.0) is inherited from ATOM as-is.
 *
 * Differences from the ATOM version:
 *  - Uses a_0 (speed of sound) as the velocity scale instead of u_0,
 *    matching ASTIM's non-dimensionalisation (m.u, m.v, m.w are V/a_0).
 *  - Drops the use_NASA_velocity branch (no NASA reanalysis ingest in ASTIM).
 *  - AtomUtils::Agnesi argument order differs in this repo (x, equator).
*/
#pragma once

#include "cImpactModel.h"
#include "Utils.h"

#include <iostream>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace AtomUtils;

class VelocityInitializer {
public:
    explicit VelocityInitializer(cImpactModel& model)
        : m(model)
    {}

    void compute()
    {
        using namespace std;
        cout << endl << "      ASTIM: VelocityInitializer begin ......................." << endl;

        // u_atm-component up to tropopause and back on half distance
        init_u(m.u_atm,  0);
        init_u(m.u_atm, 30);
        init_u(m.u_atm, 60);
        init_u(m.u_atm, 90);
        init_u(m.u_atm,120);
        init_u(m.u_atm,150);
        init_u(m.u_atm,180);

        // initialise v_atm: tropopause and surface values per latitude
        init_v_or_w(m.v_atm,  90,  0.0,  0.0);                              // lat:   0   equator
        init_v_or_w(m.v_atm,   0,  0.5,  0.0);                              // lat:  90   northern polar cell
        init_v_or_w(m.v_atm,  15,  0.5,  0.6);                              // lat:  75
        init_v_or_w(m.v_atm, 180,  0.5,  0.0);                              // lat: -90   southern polar cell
        init_v_or_w(m.v_atm, 165,  0.5,  0.6);                              // lat: -75
        init_v_or_w(m.v_atm,  30, -0.2,  0.0);                              // lat:  60   northern Ferrel cell
        init_v_or_w(m.v_atm,  45,  4.0, -1.5);                              // lat:  45
        init_v_or_w(m.v_atm, 150, -0.2,  0.0);                              // lat: -60   southern Ferrel cell
        init_v_or_w(m.v_atm, 135,  4.0, -1.5);                              // lat: -45
        init_v_or_w(m.v_atm,  60,  0.0,  0.5);                              // lat:  30   northern Hadley cell
        init_v_or_w(m.v_atm,  75, -3.0,  4.0);                              // lat:  15
        init_v_or_w(m.v_atm, 120,  0.0,  0.5);                              // lat: -30   southern Hadley cell
        init_v_or_w(m.v_atm, 105, -3.0,  3.0);                              // lat: -15

        // initialise w_atm: tropopause and surface values per latitude.
        // w is the ZONAL jet (East+). The SURFACE value (2nd coeff) reproduces the
        // observed surface wind BANDS: trade EASTERLIES (w<0) through the
        // tropics/subtropics (0-30deg, peak ~15deg), mid-latitude WESTERLIES (w>0)
        // peaking ~45deg, then weakening poleward. The tropopause value (1st coeff)
        // keeps the upper-level westerly jets (subtropical jet strongest at 30deg).
        init_v_or_w(m.w_atm,  90, -3.0, -5.0);                              // lat:   0   easterly (equatorial)
        init_v_or_w(m.w_atm,   0,  0.0,  0.0);                              // lat:  90   northern polar cell
        init_v_or_w(m.w_atm, 180,  0.0,  0.0);                              // lat: -90   southern polar cell
        init_v_or_w(m.w_atm,  30, 10.0,  6.0);                              // lat:  60   northern Ferrel, westerly
        init_v_or_w(m.w_atm, 150, 10.0,  6.0);                              // lat: -60   southern Ferrel, westerly
        init_v_or_w(m.w_atm,  60, 30.0, -1.0);                              // lat:  30   horse latitudes, weak easterly
        init_v_or_w(m.w_atm, 120, 30.0, -1.0);                              // lat: -30   horse latitudes, weak easterly
        init_v_or_w(m.w_atm,  45, 15.0, 10.0);                              // lat:  45   northern westerly max
        init_v_or_w(m.w_atm, 135, 15.0, 10.0);                              // lat: -45   southern westerly max
        init_v_or_w(m.w_atm,  75,  5.0, -7.0);                              // lat:  15   northern trade-easterly max
        init_v_or_w(m.w_atm, 105,  5.0, -7.0);                              // lat: -15   southern trade-easterly max

        // forming diagonals — northern hemisphere
        form_diagonals(m.u_atm,  0,  30);
        form_diagonals(m.w_atm,  0,  30);
        form_diagonals(m.w_atm, 30,  45);
        form_diagonals(m.v_atm,  0,  15);
        form_diagonals(m.v_atm, 15,  30);

        form_diagonals(m.u_atm, 30,  60);
        form_diagonals(m.w_atm, 45,  60);
        form_diagonals(m.v_atm, 30,  45);
        form_diagonals(m.v_atm, 45,  60);

        form_diagonals(m.u_atm, 60,  90);
        form_diagonals(m.w_atm, 60,  75);                                   // 30N->15N (trade node at j=75)
        form_diagonals(m.w_atm, 75,  90);                                   // 15N->0
        form_diagonals(m.v_atm, 60,  75);
        form_diagonals(m.v_atm, 75,  90);

        // forming diagonals — southern hemisphere
        form_diagonals(m.u_atm,  90, 120);
        form_diagonals(m.w_atm,  90, 105);                                  // 0->15S (trade node at j=105)
        form_diagonals(m.w_atm, 105, 120);                                  // 15S->30S
        form_diagonals(m.w_atm, 120, 135);
        form_diagonals(m.v_atm,  90, 105);
        form_diagonals(m.v_atm, 105, 120);

        form_diagonals(m.u_atm, 120, 150);
        form_diagonals(m.w_atm, 135, 150);
        form_diagonals(m.v_atm, 120, 135);
        form_diagonals(m.v_atm, 135, 150);

        form_diagonals(m.u_atm, 150, 180);
        form_diagonals(m.w_atm, 150, 180);
        form_diagonals(m.v_atm, 150, 165);
        form_diagonals(m.v_atm, 165, 180);

        // Zero land cells; non-dimensionalise air cells in a single pass.
        // ASTIM stores velocities normalised by a_0 (speed of sound), so the
        // dimensional coefficients above (m/s) are divided by a_0 here.

        const double inv_u_scale = 1.0 / m.a_0;

        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < m.im; i++) {
            for (int k = 0; k < m.km; k++) {
                for (int j = 0; j < m.jm; j++) {
                    if (is_land(m.h, i, j, k)) {
                        m.u_atm.x[i][j][k] = 0.0;
                        m.v_atm.x[i][j][k] = 0.0;
                        m.w_atm.x[i][j][k] = 0.0;
                    } else {
                        m.u_atm.x[i][j][k] *= inv_u_scale;
                        m.w_atm.x[i][j][k] *= inv_u_scale;
                        // v_atm sign flip on the southern hemisphere keeps the
                        // meridional wind pointing into the cell convergence
                        // zones with our north-positive theta convention.
                        if (j > 90) {
                            m.v_atm.x[i][j][k] = -m.v_atm.x[i][j][k] * inv_u_scale;
                        } else {
                            m.v_atm.x[i][j][k] *= inv_u_scale;
                        }
                    }
                }
            }
        }

        cout << "      ASTIM: VelocityInitializer end ......................." << endl;
    }

private:
    cImpactModel& m;

    void init_u(Array& u_atm, int j)
    {
        const double ua_00  = 0.02894;
        const double ua_30  = 0.02315;
        const double ua_60  = 0.01736;
        const double ua_90  = 0.011574;

        double coeff;
        switch (j) {
            case  90: coeff =  ua_00; break;
            case  60: coeff = -ua_30; break;
            case 120: coeff = -ua_30; break;
            case  30: coeff =  ua_60; break;
            case 150: coeff =  ua_60; break;
            case   0: coeff = -ua_90; break;
            case 180: coeff = -ua_90; break;
            default:  return;
        }

        const int    tl           = m.get_tropopause_layer(j);
        if (tl <= 0) return;
        const double tropo_h      = m.get_layer_height(tl);
        const double half_tropo_h = tropo_h / 3.0;
        const double inv_ascent   = 3.0 / half_tropo_h;
        const double inv_descent  = 1.0 / half_tropo_h;

        #pragma omp parallel for schedule(static)
        for (int k = 0; k < m.km; k++) {
            for (int i = 0; i < tl; i++) {
                const double h     = m.get_layer_height(i);
                const double ratio = (h < half_tropo_h)
                    ? h * inv_ascent
                    : (tropo_h - h) * inv_descent;
                u_atm.x[i][j][k] = coeff * ratio;
            }
        }
    }

    void init_v_or_w(Array& v_or_w, int j, double coeff_trop, double coeff_sl)
    {
        const int    tl          = m.get_tropopause_layer(j);
        if (tl <= 0) return;
        const double inv_tropo_h = 1.0 / m.get_layer_height(tl);

        #pragma omp parallel for schedule(static)
        for (int k = 0; k < m.km; k++) {
            const double sl    = coeff_sl;
            const double slope = (coeff_trop - sl) * inv_tropo_h;

            for (int i = 0; i < tl; i++) {
                v_or_w.x[i][j][k] = slope * m.get_layer_height(i) + sl;
            }
        }

        init_v_or_w_above_tropopause(v_or_w, j, coeff_trop);
    }

    void init_v_or_w_above_tropopause(Array& v_or_w, int j, double coeff)
    {
        const int tl = m.get_tropopause_layer(j);
        if (tl >= m.im - 1) return;

        const double h_top     = m.get_layer_height(m.il);              // 20 km; no wind above, whatever the top
        const double inv_range = 1.0 / (h_top - m.get_layer_height(tl));

        #pragma omp parallel for schedule(static)
        for (int k = 0; k < m.km; k++) {
            for (int i = tl; i < m.im; i++) {
                v_or_w.x[i][j][k] = coeff * std::max(0.0, h_top - m.get_layer_height(i)) * inv_range;
            }
        }
    }

    void form_diagonals(Array& a, int start, int end)
    {
        const double inv_range = 1.0 / (double)(end - start);

        #pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < m.km; k++) {
            for (int i = 0; i < m.im; i++) {
                const double a_start = a.x[i][start][k];
                const double slope   = (a.x[i][end][k] - a_start) * inv_range;
                for (int j = start; j < end; j++) {
                    a.x[i][j][k] = slope * (double)(j - start) + a_start;
                }
            }
        }
    }
};
