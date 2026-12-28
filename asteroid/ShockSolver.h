#ifndef SHOCK_SOLVER_H
#define SHOCK_SOLVER_H
/*
 * Second solver for strong waves (use_shock_solver, ASTIM-HEAT).
 *
 * Finite volumes on the model grid: mass, momentum and energy change only by what
 * flows through the cell faces (HLLC fluxes, limited linear reconstruction, two-step
 * Runge-Kutta), so a shock has the right strength and speed.
 *
 * Density is 1 + r, relative to the background as in the wave solver, pressure is
 * (1 + r)*t/kappa in units of rho*a_0^2. With use_buoyancy both carry the background
 * density of their height (weight), so the mass is the true one.
 *
 * Dust (c, mass per volume) travels with the air mass that crosses each face, so its
 * total is conserved. It has no weight, does not settle and does not slow the air.
 *
 * The balanced start state without pulse (r_ref, t_ref and the start wind) is held
 * exactly: the change the scheme would give it is computed once and subtracted. With
 * the true density this holding force is gravity: it acts on the air present, the
 * pressure of the surroundings on its volume, and the difference is the buoyancy.
 *
 * Ground, rock and poles are closed, the lid is open: above it lies
 * calm air in its start state, without dust. The ground level i = 0 is the
 * mirror plane: a full cell whose lower half mirrors the upper one.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "cImpactModel.h"

class ShockSolver {
    typedef std::array<double, 5> V5;                                   // rho, u, v, w, p  or their conserved forms
    cImpactModel& m;
    const int im, jm, nk;                                               // nk = km-1: the last longitude repeats the first
    const double gam, g1;
    std::vector<V5> P, U, U1, R, ref, hold;
    std::vector<double> D, D1, RD;                                      // dust and its rate
    std::vector<char> rock;
    std::vector<double> sin_f, sin_c, cot_c, cor;                       // sin at the faces j-1/2, cell means
    std::vector<double> weight;                                         // background density [i*jm + j], 1 at the first ground cell
    long repaired = 0;

    size_t id(int i, int j, int k) const { return ((size_t)i*jm + j)*nk + k; }

    V5 cons(const V5& q) const {
        return {q[0], q[0]*q[1], q[0]*q[2], q[0]*q[3],
                q[4]/g1 + 0.5*q[0]*(q[1]*q[1] + q[2]*q[2] + q[3]*q[3])};
    }
    V5 prim(const V5& c) const {
        const double u = c[1]/c[0], v = c[2]/c[0], w = c[3]/c[0];
        return {c[0], u, v, w, g1*(c[4] - 0.5*c[0]*(u*u + v*v + w*w))};
    }
    static double limited(double a, double b){                          // monotonized central slope
        if(a*b <= 0.0) return 0.0;
        const double s = std::min(0.5*std::fabs(a + b), 2.0*std::min(std::fabs(a), std::fabs(b)));
        return a > 0.0 ? s : -s;
    }
    // HLLC flux through a face; n = index of the wind component normal to it
    V5 flux(const V5& l, const V5& r, int n) const {
        const double cl = std::sqrt(gam*l[4]/l[0]), cr = std::sqrt(gam*r[4]/r[0]);
        const double sl = std::min(l[n] - cl, r[n] - cr), sr = std::max(l[n] + cl, r[n] + cr);
        const double ml = l[0]*(sl - l[n]), mr = r[0]*(sr - r[n]);
        const double sm = (r[4] - l[4] + ml*l[n] - mr*r[n])/(ml - mr);
        const bool left = sm >= 0.0;
        const V5& q = left ? l : r;
        const double s = left ? sl : sr;
        V5 c = cons(q), f;
        for(int a = 0; a < 5; a++) f[a] = q[n]*c[a];
        f[n] += q[4];  f[4] += q[4]*q[n];
        if(left ? sl >= 0.0 : sr <= 0.0) return f;
        const double d = q[0]*(s - q[n])/(s - sm);
        V5 cs = {d, d*q[1], d*q[2], d*q[3],
                 d*(c[4]/q[0] + (sm - q[n])*(sm + q[4]/(q[0]*(s - q[n]))))};
        cs[n] = d*sm;
        for(int a = 0; a < 5; a++) f[a] += s*(cs[a] - c[a]);
        return f;
    }

    // Fluxes along one line of n cells with two ghost cells at each end (index 0..n+3).
    // F[c] = flux through the face between c and c+1; pw[c] = pressure of the cell.
    void line(int n, int comp, const std::vector<V5>& q, const std::vector<V5>& q0,
              const std::vector<char>& solid, std::vector<V5>& lo, std::vector<V5>& hi, std::vector<V5>& F) const {
        for(int c = 1; c < n + 3; c++){                                 // face values of each cell
            if(solid[c]) continue;
            for(int a = 0; a < 5; a++){
                const bool dev = (a == 0 || a == 4);                    // density and pressure: deviation from the start state
                auto val = [&](int b){
                    if(solid[b]) return (a == comp) ? -q[c][a] : q[c][a] - (dev ? q0[c][a] : 0.0);
                    return q[b][a] - (dev ? q0[b][a] : 0.0);
                };
                const double x = val(c), s = 0.5*limited(x - val(c-1), val(c+1) - x);
                lo[c][a] = x - s;  hi[c][a] = x + s;
                if(dev){
                    const double b0 = q0[c][a];
                    lo[c][a] += solid[c-1] ? b0 : 0.5*(b0 + q0[c-1][a]);
                    hi[c][a] += solid[c+1] ? b0 : 0.5*(b0 + q0[c+1][a]);
                }
            }
            if(lo[c][0] <= 0.0 || hi[c][0] <= 0.0 || lo[c][4] <= 0.0 || hi[c][4] <= 0.0) lo[c] = hi[c] = q[c];
        }
        for(int c = 1; c < n + 2; c++){
            if(solid[c] && solid[c+1]) continue;
            V5 l = solid[c] ? lo[c+1] : hi[c], r = solid[c+1] ? hi[c] : lo[c+1];
            if(solid[c]) l[comp] = -l[comp];
            if(solid[c+1]) r[comp] = -r[comp];
            F[c] = flux(l, r, comp);
        }
    }

    // Dust fluxes along the same line: the air flux F times the dust per air mass s of
    // the cell it comes from.
    void dustLine(int n, const std::vector<double>& s, const std::vector<char>& solid,
                  const std::vector<V5>& F, std::vector<double>& G) const {
        auto slope = [&](int c){
            return 0.5*limited(solid[c-1] ? 0.0 : s[c] - s[c-1], solid[c+1] ? 0.0 : s[c+1] - s[c]);
        };
        for(int c = 1; c < n + 2; c++)
            G[c] = (solid[c] || solid[c+1]) ? 0.0
                 : F[c][0] >= 0.0 ? F[c][0]*(s[c] + slope(c)) : F[c][0]*(s[c+1] - slope(c+1));
    }

    void rates(const std::vector<V5>& C, const std::vector<double>& Q){ // R = dC/dt, RD = dQ/dt
        const double dr = m.dr, dphi = m.dphi;
        #pragma omp parallel
        {
            const int nmax = std::max(im, std::max(jm, nk)) + 4;
            std::vector<V5> q(nmax), q0(nmax), lo(nmax), hi(nmax), F(nmax);
            std::vector<char> so(nmax);
            std::vector<double> s(nmax), G(nmax);
            #pragma omp for schedule(static)
            for(size_t a = 0; a < C.size(); a++) P[a] = prim(C[a]);

            #pragma omp for collapse(2) schedule(static)                // along phi, with all local terms
            for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++){
                const double rm = m.rad.z[i], h = 1.0/(rm*sin_c[j]*dphi);
                for(int c = 0; c < nk + 4; c++){
                    const size_t a = id(i, j, (c - 2 + nk) % nk);  q[c] = P[a]; q0[c] = ref[a]; so[c] = rock[a];  s[c] = Q[a]/C[a][0];
                }
                line(nk, 3, q, q0, so, lo, hi, F);
                dustLine(nk, s, so, F, G);
                for(int k = 0; k < nk; k++){
                    const size_t a = id(i, j, k);
                    RD[a] = 0.0;
                    if(rock[a]){ R[a] = V5{0, 0, 0, 0, 0}; continue; }
                    RD[a] = - h*(G[k+2] - G[k+1]);
                    const V5& x = P[a];  const double d = x[0];
                    for(int b = 0; b < 5; b++) R[a][b] = - h*(F[k+2][b] - F[k+1][b]);
                    R[a][1] += d*(x[2]*x[2] + x[3]*x[3])/rm;
                    R[a][2] += d*(x[3]*x[3]*cot_c[j] - x[1]*x[2])/rm + cor[j]*d*x[3];
                    R[a][3] -= d*x[3]*(x[1] + x[2]*cot_c[j])/rm + cor[j]*d*x[2];
                }
            }
            #pragma omp for collapse(2) schedule(static)                // along theta
            for(int i = 0; i < im; i++) for(int k = 0; k < nk; k++){
                for(int c = 0; c < jm + 4; c++){
                    const size_t a = id(i, std::min(jm - 1, std::max(0, c - 2)), k);  q[c] = P[a]; q0[c] = ref[a]; so[c] = rock[a];  s[c] = Q[a]/C[a][0];
                }
                line(jm, 2, q, q0, so, lo, hi, F);
                dustLine(jm, s, so, F, G);
                for(int j = 0; j < jm; j++){
                    const size_t a = id(i, j, k);
                    if(rock[a]) continue;
                    add(R[a], F[j+1], F[j+2], sin_f[j], sin_f[j+1], 1.0/(m.rad.z[i]*sin_c[j]*m.dthe), 2, P[a][4]);
                    RD[a] -= (sin_f[j+1]*G[j+2] - sin_f[j]*G[j+1])/(m.rad.z[i]*sin_c[j]*m.dthe);
                }
            }
            #pragma omp for collapse(2) schedule(static)                // along r
            for(int j = 0; j < jm; j++) for(int k = 0; k < nk; k++){
                for(int c = 0; c < im + 4; c++){
                    int i = c - 2;  const bool mirror = i < 0;
                    i = mirror ? -i : std::min(im - 1, i);
                    const size_t a = id(i, j, k);  q[c] = P[a]; q0[c] = ref[a]; so[c] = rock[a];  s[c] = Q[a]/C[a][0];
                    if(mirror) q[c][1] = -q[c][1];
                    if(c - 2 > im - 1){ q[c] = ref[a]; s[c] = 0.0; }    // above the lid: the start state
                }
                line(im, 1, q, q0, so, lo, hi, F);
                dustLine(im, s, so, F, G);
                for(int i = 0; i < im; i++){
                    const size_t a = id(i, j, k);
                    if(rock[a]) continue;
                    const double rm = m.rad.z[i], x = i == 0 ? 0.0 : 0.5*dr/rm;     // the mirrored ground cell has equal faces
                    add(R[a], F[i+1], F[i+2], (1.0 - x)*(1.0 - x), (1.0 + x)*(1.0 + x), 1.0/(dr*(1.0 + x*x/3.0)), 1, P[a][4]);
                    RD[a] -= ((1.0 + x)*(1.0 + x)*G[i+2] - (1.0 - x)*(1.0 - x)*G[i+1])/(dr*(1.0 + x*x/3.0));
                    if(i == 0) R[a][1] = 0.0;
                }
            }
        }
    }
    // Flux difference with face areas; the cell pressure is taken out, which is its metric term.
    static void add(V5& R, const V5& Fm, const V5& Fp, double Am, double Ap, double h, int n, double p){
        for(int b = 0; b < 5; b++){
            const double p0 = (b == n) ? p : 0.0;
            R[b] -= h*(Ap*(Fp[b] - p0) - Am*(Fm[b] - p0));
        }
    }

    // Take out what the scheme does to the start state, in proportion to the air present.
    void holdStart(){
        #pragma omp parallel for schedule(static)
        for(size_t a = 0; a < R.size(); a++){
            if(rock[a]) continue;
            const V5& x = P[a];  const V5& c = hold[a];
            const double M = c[0]*x[0], q2 = x[1]*x[1] + x[2]*x[2] + x[3]*x[3];
            R[a][0] -= M;
            for(int b = 1; b < 4; b++) R[a][b] -= x[b]*M + x[0]*c[b];
            R[a][4] -= c[4]*x[4]/g1 + 0.5*q2*M + x[0]*(x[1]*c[1] + x[2]*c[2] + x[3]*c[3]);
        }
    }

    void repair(std::vector<V5>& C){
        long bad = 0, lost = 0;
        #pragma omp parallel for schedule(static) reduction(+:bad,lost)
        for(size_t a = 0; a < C.size(); a++){
            double s = 0.0;  for(double x : C[a]) s += x;
            if(!std::isfinite(s)){ lost++; continue; }
            V5 x = C[a];
            const double d0 = 1e-4*ref[a][0], p0 = 1e-5*ref[a][4];      // shares of the normal state of this height
            if(x[0] >= d0){ x = prim(x); if(x[4] >= p0) continue; }
            else x = {d0, 0.0, 0.0, 0.0, p0};
            x[4] = std::max(x[4], p0);  C[a] = cons(x);  bad++;
        }
        repaired += bad;
        if(bad) std::cout << "      ShockSolver: " << bad << " cells repaired (density or pressure not positive)" << std::endl;
        if(lost){
            std::cerr << "ERROR: ShockSolver: " << lost << " cells are not finite, stopping" << std::endl;
            std::abort();
        }
    }

    // Pole rows: one air mass, no wind across it.
    void poles(std::vector<V5>& C){
        for(int i = 0; i < im; i++) for(int j : {0, jm - 1}){
            double d = 0.0, p = 0.0, q = 0.0;  int n = 0;
            for(int k = 0; k < nk; k++){
                const size_t a = id(i, j, k);
                if(rock[a]) continue;
                const V5 x = prim(C[a]);  d += x[0] - ref[a][0];  p += x[4] - ref[a][4];  q += D[a];  n++;
            }
            for(int k = 0; k < nk; k++){
                const size_t a = id(i, j, k);
                if(rock[a]) continue;
                V5 x = ref[a];  x[0] += d/n;  x[4] += p/n;  C[a] = cons(x);  D[a] = q/n;
            }
        }
    }

public:
    // Call once the start state (r, t) is complete; sets the wind to the background wind.
    explicit ShockSolver(cImpactModel& model) : m(model), im(model.im), jm(model.jm), nk(model.km - 1),
        gam(model.kappa), g1(model.kappa - 1.0) {
        const size_t n = (size_t)im*jm*nk;
        P.resize(n); U.resize(n); U1.resize(n); R.resize(n); ref.resize(n); hold.assign(n, V5{0, 0, 0, 0, 0}); rock.resize(n);
        D.assign(n, 0.0); D1.assign(n, 0.0); RD.assign(n, 0.0);
        sin_f.resize(jm + 1); sin_c.resize(jm); cot_c.resize(jm); cor.resize(jm);
        for(int j = 0; j <= jm; j++) sin_f[j] = (j == 0 || j == jm) ? 0.0 : std::sin(m.the.z[j] - 0.5*m.dthe);
        for(int j = 0; j < jm; j++){
            const double a = std::max(0.0, m.the.z[j] - 0.5*m.dthe), b = std::min(M_PI, m.the.z[j] + 0.5*m.dthe);
            sin_c[j] = (std::cos(a) - std::cos(b))/m.dthe;
            cot_c[j] = (sin_f[j+1] - sin_f[j])/(m.dthe*sin_c[j]);
            cor[j]   = m.use_coriolis ? m.get_coriolis_coeff()*std::cos(m.the.z[j]) : 0.0;
        }
        weight.assign(im*jm, 1.0);
        if(m.use_buoyancy)
            for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++)
                weight[i*jm + j] = m.rho_bg.x[i][j][0]/m.rho_bg.x[0][0][0];
        for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++) for(int k = 0; k < nk; k++){
            const size_t a = id(i, j, k);
            rock[a] = m.h.x[i][j][k] == 1.0;
            const double b = weight[i*jm + j], d = b*(1.0 + m.r_ref[i*jm + j]);
            ref[a] = {d, i == 0 ? 0.0 : m.u_atm.x[i][j][k], m.v_atm.x[i][j][k], m.w_atm.x[i][j][k], d*m.t_ref[i*jm + j]/gam};
            V5 x = ref[a];
            if(!rock[a]){ x[0] = b*(1.0 + m.r.x[i][j][k]);  x[4] = x[0]*m.t.x[i][j][k]/gam; }
            U[a] = cons(x);  U1[a] = cons(ref[a]);
            if(!rock[a]) D[a] = m.c.x[i][j][k];
        }
        rates(U1, D1);
        for(size_t a = 0; a < n; a++){
            if(rock[a]) continue;
            const V5& x = ref[a];  V5& c = hold[a];
            const double M = R[a][0], q2 = x[1]*x[1] + x[2]*x[2] + x[3]*x[3];
            c[0] = M/x[0];
            for(int b = 1; b < 4; b++) c[b] = (R[a][b] - x[b]*M)/x[0];
            c[4] = g1*(R[a][4] - 0.5*q2*M - x[0]*(x[1]*c[1] + x[2]*c[2] + x[3]*c[3]))/x[4];
        }
        write(0.0);
    }

    void step(){
        double left = m.dt;
        int parts = 0;
        while(left > 1e-12){
            double rate = 0.0;                                          // cells crossed per unit time
            #pragma omp parallel for collapse(2) schedule(static) reduction(max:rate)
            for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++) for(int k = 0; k < nk; k++){
                const V5 x = prim(U[id(i, j, k)]);  const double c = std::sqrt(gam*x[4]/x[0]), rm = m.rad.z[i];
                rate = std::max(rate, (std::fabs(x[1]) + c)/m.dr + (std::fabs(x[2]) + c)/(rm*m.dthe)
                                      + (std::fabs(x[3]) + c)/(rm*sin_c[j]*m.dphi));
            }
            const double h = std::min(left, 0.4/rate);
            rates(U, D);  holdStart();
            #pragma omp parallel for schedule(static)
            for(size_t a = 0; a < U.size(); a++){
                for(int b = 0; b < 5; b++) U1[a][b] = U[a][b] + h*R[a][b];
                D1[a] = D[a] + h*RD[a];
            }
            repair(U1);
            rates(U1, D1);  holdStart();
            #pragma omp parallel for schedule(static)
            for(size_t a = 0; a < U.size(); a++){
                for(int b = 0; b < 5; b++) U[a][b] = 0.5*(U[a][b] + U1[a][b] + h*R[a][b]);
                D[a] = 0.5*(D[a] + D1[a] + h*RD[a]);
            }
            repair(U);
            poles(U);
            left -= h;  parts++;
        }
        std::cout << "      ShockSolver: " << parts << " part steps, " << repaired << " cells repaired so far" << std::endl;
        write(m.dt);
    }

private:
    // Back to the model's fields; the rates are the mean change over the step.
    void write(double dt){
        #pragma omp parallel for collapse(2) schedule(static)
        for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++) for(int k = 0; k <= nk; k++){
            const size_t a = id(i, j, k % nk);
            if(rock[a]) continue;
            const V5 x = prim(U[a]);
            const double now[5] = {x[0]/weight[i*jm + j] - 1.0, x[1], x[2], x[3], gam*x[4]/x[0]};
            Array* f[5]  = {&m.r, &m.u, &m.v, &m.w, &m.t};
            Array* fn[5] = {&m.rn, &m.un, &m.vn, &m.wn, &m.tn};
            Array* z[5]  = {&m.zr, &m.zu, &m.zv, &m.zw, &m.zt};
            m.zc.x[i][j][k] = dt > 0.0 ? (D[a] - m.c.x[i][j][k])/dt : 0.0;
            m.c.x[i][j][k]  = m.cn.x[i][j][k] = D[a];
            for(int b = 0; b < 5; b++){
                z[b]->x[i][j][k]  = dt > 0.0 ? (now[b] - f[b]->x[i][j][k])/dt : 0.0;
                f[b]->x[i][j][k]  = now[b];
                fn[b]->x[i][j][k] = now[b];
            }
        }
    }
};
#endif
