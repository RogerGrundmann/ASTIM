/*
 * Shock-wave reflection pressure-amplification model for ASTIM.
 *
 * Tabulated lookup of p_reflected/p_incident as a function of incident
 * Mach number M and wedge angle θ_w (the deflection angle the local
 * surface imposes on the incoming flow):
 *
 *   θ_w = 0°   → grazing flow, no reflection (factor = 1)
 *   θ_w = 90°  → head-on, normal shock (factor = 1 + 2γ/(γ+1)·(M²-1))
 *
 * Physics:
 *   - Two-shock (von Neumann) theory for regular reflection (RR).
 *   - For Mach reflection (MR), a normal-shock approximation behind the
 *     Mach stem; this is the conservative upper bound on stem pressure.
 *   - Detachment criterion: when the incident-shock or reflected-shock
 *     deflection exceeds the post-shock-flow maximum-deflection angle,
 *     the regime switches from RR to MR.
 *
 * The table is built once (static-local in `table()`) and read via
 * bilinear interpolation in `pressure_ratio(M, θ_w_deg)`.
*/

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

namespace ReflectionTable {

constexpr double GAMMA   = 1.4;
constexpr int    NM      = 81;     // M  ∈ [1.0, 5.0], step 0.05
constexpr int    NCHI    = 91;     // θw ∈ [0°, 90°],  step 1°
constexpr double M_MIN   = 1.0;
constexpr double M_MAX   = 5.0;
constexpr double CHI_MIN = 0.0;
constexpr double CHI_MAX = 90.0;
constexpr double dM      = (M_MAX   - M_MIN  ) / (NM   - 1);
constexpr double dCHI    = (CHI_MAX - CHI_MIN) / (NCHI - 1);


// p_2 / p_1 across a single oblique shock with wave angle β (rad).
inline double oblique_p_ratio(double M, double beta_rad) {
    const double s = std::sin(beta_rad);
    return 1.0 + 2.0*GAMMA/(GAMMA+1.0) * (M*M*s*s - 1.0);
}

// Flow deflection across an oblique shock of wave angle β (θ-β-M relation).
inline double oblique_deflection(double M, double beta_rad) {
    const double s = std::sin(beta_rad);
    const double M2s2 = M*M*s*s;
    if (M2s2 <= 1.0) return 0.0;
    const double num = 2.0/std::tan(beta_rad) * (M2s2 - 1.0);
    const double den = M*M*(GAMMA + std::cos(2.0*beta_rad)) + 2.0;
    return std::atan(num/den);
}

// Post-shock Mach number (downstream of an oblique shock with wave angle β,
// flow deflected by θ).
inline double oblique_M2(double M, double beta_rad, double theta_rad) {
    const double s = std::sin(beta_rad);
    const double M2s2 = M*M*s*s;
    const double num = 1.0 + 0.5*(GAMMA-1.0)*M2s2;
    const double den = GAMMA*M2s2 - 0.5*(GAMMA-1.0);
    if (den <= 0.0) return 0.0;
    const double sin_diff = std::sin(beta_rad - theta_rad);
    if (sin_diff <= 0.0) return 0.0;
    return std::sqrt(num/den) / sin_diff;
}

// Maximum flow deflection achievable by an oblique shock at given M
// (upper limit of the weak-shock branch; β at this point is the detachment angle).
inline double max_deflection(double M) {
    if (M <= 1.0) return 0.0;
    double tmax = 0.0;
    for (int i = 1; i < 90; ++i) {
        const double beta = i * M_PI / 180.0;
        const double t = oblique_deflection(M, beta);
        if (t > tmax) tmax = t;
    }
    return tmax;
}

// Solve the θ-β-M relation for the weak-branch β given M and required deflection θ.
inline double shock_angle_from_deflection(double M, double theta_rad) {
    const double mach_angle = std::asin(1.0/M);
    // Find β that maximises deflection (boundary between weak and strong branches).
    double beta_at_max = mach_angle;
    double tmax = 0.0;
    for (int i = 1; i < 180; ++i) {
        const double beta = mach_angle + (M_PI/2.0 - mach_angle) * i / 180.0;
        const double t = oblique_deflection(M, beta);
        if (t > tmax) { tmax = t; beta_at_max = beta; }
    }
    if (theta_rad >= tmax) return beta_at_max;  // saturated
    // Bisect on the weak branch [mach_angle, beta_at_max].
    double lo = mach_angle + 1e-5;
    double hi = beta_at_max;
    for (int it = 0; it < 50; ++it) {
        const double mid = 0.5*(lo+hi);
        const double t = oblique_deflection(M, mid);
        if (t < theta_rad) lo = mid; else hi = mid;
    }
    return 0.5*(lo+hi);
}

// Mach reflection: normal-shock approximation behind the Mach stem.
inline double mach_reflection_ratio(double M) {
    if (M <= 1.0) return 1.0;
    return 1.0 + 2.0*GAMMA/(GAMMA+1.0) * (M*M - 1.0);
}

// Regular reflection: incident + reflected oblique shock turning the flow back.
inline double regular_reflection_ratio(double M, double theta_rad) {
    const double beta1  = shock_angle_from_deflection(M, theta_rad);
    const double p1_p0  = oblique_p_ratio(M, beta1);
    const double M1     = oblique_M2(M, beta1, theta_rad);
    if (M1 <= 1.0) return p1_p0;
    const double tmax1  = max_deflection(M1);
    if (theta_rad >= tmax1) {
        // Reflected shock would need to detach — switch to MR.
        return mach_reflection_ratio(M);
    }
    const double beta2  = shock_angle_from_deflection(M1, theta_rad);
    const double p2_p1  = oblique_p_ratio(M1, beta2);
    return p1_p0 * p2_p1;
}

// Master pressure-ratio function (regime-aware).
inline double pressure_ratio_compute(double M, double theta_w_deg) {
    if (M <= 1.0) return 1.0;
    if (theta_w_deg <= 0.0) return 1.0;
    if (theta_w_deg >= 90.0) return mach_reflection_ratio(M);
    const double theta = theta_w_deg * M_PI / 180.0;
    if (theta >= max_deflection(M)) {
        return mach_reflection_ratio(M);
    }
    return regular_reflection_ratio(M, theta);
}

// Build the (M, θ_w) lookup table once.
inline std::array<std::array<double, NCHI>, NM> build_table() {
    std::array<std::array<double, NCHI>, NM> tbl{};
    for (int i = 0; i < NM; ++i) {
        const double M = M_MIN + i * dM;
        for (int j = 0; j < NCHI; ++j) {
            const double chi_deg = CHI_MIN + j * dCHI;
            tbl[i][j] = pressure_ratio_compute(M, chi_deg);
        }
    }
    return tbl;
}

inline const std::array<std::array<double, NCHI>, NM>& table() {
    static const auto tbl = build_table();
    return tbl;
}

// Bilinear lookup. M clamped to [M_MIN, M_MAX]; θ_w clamped to [0, 90].
// NaN / Inf inputs return 1.0 (no amplification) — protects the (int) cast below
// from reading the static table out of bounds when a bad value escapes upstream.
inline double pressure_ratio(double M, double theta_w_deg) {
    if (!std::isfinite(M) || !std::isfinite(theta_w_deg)) return 1.0;
    if (M < M_MIN) return 1.0;
    if (M > M_MAX) M = M_MAX;
    if (theta_w_deg < CHI_MIN) theta_w_deg = CHI_MIN;
    if (theta_w_deg > CHI_MAX) theta_w_deg = CHI_MAX;

    const double fi = (M - M_MIN) / dM;
    const double fj = (theta_w_deg - CHI_MIN) / dCHI;
    const int i0 = (int)fi;
    const int j0 = (int)fj;
    const int i1 = std::min(i0 + 1, NM - 1);
    const int j1 = std::min(j0 + 1, NCHI - 1);
    const double ti = fi - i0;
    const double tj = fj - j0;

    const auto& t = table();
    return (1.0 - ti) * (1.0 - tj) * t[i0][j0]
         +        ti  * (1.0 - tj) * t[i1][j0]
         + (1.0 - ti) *        tj  * t[i0][j1]
         +        ti  *        tj  * t[i1][j1];
}

}  // namespace ReflectionTable
