#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's density inversion ρ(P, T) by a step-limited Newton iteration (port of
/// `EOS::density(P, T, rho_guess)` with GSL's Newton `fdfsolver`). Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later AND MIT
// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/EOS.cpp (EOS::density, P_EOS),
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.
// The Newton iteration (step, zero-slope case, stopping test) is a port of GSL 2.7.1 roots/newton.c and
// roots/convergence.c (gsl_root_fdfsolver_newton, gsl_root_test_delta; Copyright (C) 1996-2000, 2007
// Reid Priedhorsky, Brian Gough),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/magrathea_params.hpp"

#include <cmath>   // NAN

/// @brief Density ρ in g/cm³ of phase @p phase at pressure @p P and temperature @p T: the root of
/// @f$f(\rho) = P_{\rm EOS}(\rho, T) - P@f$ by MAGRATHEA's Newton iteration.
///
/// NaN if @p P or @p T is not finite or @p P ∉ [0, 10¹⁶] µbar. The start is @p rho_guess unless it is
/// below 0.5, not finite, or the local slope ∂f/∂ρ (`eos_dP`) is negative; then it is
/// @f$m_{\rm mol}/V_0 + P/10^3@f$ (P in GPa). Each Newton step @f$\rho - f/f'@f$ uses the analytic
/// slope of `eos_dP` (MAGRATHEA passes GSL a central-difference slope, so the iterates differ from
/// MAGRATHEA's at the level of that difference error; the root does not) and is limited to @f$[0.95, 1.05]@f$ times the previous iterate (the limited point is
/// re-evaluated, as MAGRATHEA re-sets GSL's solver there); a zero slope leaves the iterate unchanged
/// (GSL's zero-division error). Below the phase's minimum pressure @f$P_0@f$ the residual is the
/// constant @f$P_0 - P@f$ (MAGRATHEA's `P_EOS` clamp). The iteration stops when
/// @f$|\rho_k - \rho_{k-1}| < 10^{-16} + 10^{-11}|\rho_k|@f$ (GSL's `gsl_root_test_delta`, MAGRATHEA's default
/// `rho_eps_rel`) or ρ is not finite, after at most 100 iterations (bounded loop, DESIGN.md R5: the count
/// is decided at run time); no convergence within 100 iterations gives NaN. The converged ρ depends
/// on @p rho_guess only at the level of the stopping tolerance; the guess is an ordinary argument, so
/// that dependence is differentiated too. For Ice VI and VII (ids 9, 10; MAGRATHEA's thermal-expansion
/// representation, thermal type 9) `eos_press` is the pressure at the reference temperature
/// @f$T_0 = 300@f$ K, so the root is the density at @f$T_0@f$; above @f$T_0@f$ it is then multiplied by
/// @f$\exp(-10^{-6}(1 + K_0'P/K_0)^{-\xi}(\alpha_0(T - T_0) + \tfrac12\alpha_1(T^2 - T_0^2)))@f$ (P in GPa;
/// @f$\xi = \alpha_1 = 0@f$ for both phases), as `EOS::density` does. The density is therefore
/// continuous in @p T at @f$T_0@f$ with a kink in its slope.
/// Device use: one thread per point, all arguments private, constants uniform. The adjoint is
/// `eos_density_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param P pressure in microbar (cgs), 0 ≤ P ≤ 10¹⁶ (differentiated)
/// @param T temperature in K, T > 0 (differentiated)
/// @param rho_guess starting density in g/cm³; any value below 0.5 (MAGRATHEA passes −1) requests the
///        default start (differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @return density in g/cm³, or NaN
// AAD-FORWARD-BEGIN eos_density
template <class S>
AAD_HD S eos_density(S P, S T, S rho_guess, int phase) {
    constexpr double rho_eps_rel = 1E-11;   // MAGRATHEA's default relative tolerance
    constexpr double eps_abs = 1E-16;
    constexpr int max_iter = 100;
    constexpr double mFe = 55.845;          // molar masses, g/mol
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    double mmol = NAN, V0 = NAN, P0 = 0.0;  // EOSlist.cpp: g/mol, cm^3/mol, GPa
    bool expansion = false;                 // thermal type 9 (thermal expansion representation)
    double K0 = NAN, K0p = NAN, T0 = 300.0, alpha0 = NAN, alpha1 = 0.0, xi = 0.0;   // type 9: GPa, K, 1e-6/K, 1e-6/K^2
    switch (phase) {
    case 0: mmol = mFe; V0 = mFe / 8.43; break;                           // Fe hcp (Smith)
    case 1: mmol = mFe; V0 = 7.957; P0 = 1E-4; break;                     // Fe liquid (Dorogokupets)
    case 2: mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; break;             // Fo
    case 3: mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; break;             // Wds
    case 4: mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; break;              // Rwd
    case 5: mmol = mMg + mSi + 3 * mO; V0 = 25.206; P0 = -11.2; break;    // Brg (Oganov)
    case 6: mmol = mMg + mSi + 3 * mO; V0 = 24.73; break;                 // Si PPv (Sakai)
    case 7: mmol = 18.01528; V0 = 19.56; break;                           // Ice Ih
    case 8: mmol = 18.01528; V0 = 14.17; break;                           // Ice Dummy
    case 9:                                                               // Ice VI (Bezacier)
        mmol = 18.01528; V0 = 14.17; K0 = 14.05; K0p = 4; alpha0 = 146.; expansion = true;
        break;
    case 10:                                                              // Ice VII (Bezacier)
        mmol = 18.01528; V0 = 12.49; K0 = 20.15; K0p = 4; alpha0 = 115.8; expansion = true;
        break;
    case 11: mmol = 18.01528; V0 = 10.18; break;                          // Ice X (Grande)
    default: break;
    }
    if (!magrathea_finite(P) || !magrathea_finite(T)) {
        return S(NAN);
    }
    if (P < S(0) || P > S(1E16)) {
        return S(NAN);
    }
    const S Pg = P / S(1E10);                // GPa
    const bool below_P0 = Pg < S(P0);        // P_EOS returns the constant P0 - P, slope 0
    // start point
    bool reset = false;
    if (rho_guess < S(0.5) || !magrathea_finite(rho_guess)) {
        reset = true;
    } else {
        S d_guess = S(0);
        if (!below_P0) {
            d_guess = eos_dP(rho_guess, T, phase, 0);
        }
        reset = d_guess < S(0);
    }
    S rho = rho_guess;
    if (reset) {
        rho = S(mmol / V0) + Pg / S(1E3);
    }
    // gsl_root_fdfsolver_set: residual and slope at the start
    S f;
    S df;
    if (below_P0) {
        f = S(P0) - Pg;
        df = S(0);
    } else {
        f = eos_press(rho, T, phase) - Pg;
        df = eos_dP(rho, T, phase, 0);
    }
    int iter = 0;
    bool converged = false;
    do {
        iter++;
        const S rho0 = rho;
        // gsl_root_fdfsolver_iterate (Newton)
        if (!(df == S(0))) {
            rho = rho0 - f / df;
            if (below_P0) {
                f = S(P0) - Pg;
                df = S(0);
            } else {
                f = eos_press(rho, T, phase) - Pg;
                df = eos_dP(rho, T, phase, 0);
            }
        }
        // step limited to [0.95, 1.05] of the previous iterate; the solver is re-set there
        if (rho < S(0.95) * rho0) {
            rho = S(0.95) * rho0;
            if (below_P0) {
                f = S(P0) - Pg;
                df = S(0);
            } else {
                f = eos_press(rho, T, phase) - Pg;
                df = eos_dP(rho, T, phase, 0);
            }
        } else if (rho > S(1.05) * rho0) {
            rho = S(1.05) * rho0;
            if (below_P0) {
                f = S(P0) - Pg;
                df = S(0);
            } else {
                f = eos_press(rho, T, phase) - Pg;
                df = eos_dP(rho, T, phase, 0);
            }
        }
        // gsl_root_test_delta(rho, rho0, 1e-16, rho_eps_rel)
        converged = aad::abs(rho - rho0) < S(eps_abs) + S(rho_eps_rel) * aad::abs(rho) || rho == rho0;
    } while (!converged && magrathea_finite(rho) && iter < max_iter);
    if (!magrathea_finite(rho) || !converged) {
        return S(NAN);
    }
    if (expansion && T > S(T0)) {
        // thermal expansion from the density at T0 (EOS::density, thermal type 9)
        return rho * aad::exp(S(-1E-6) * aad::pow(S(1) + S(K0p) * Pg / S(K0), S(-xi))
                              * (S(alpha0) * (T - S(T0)) + S(0.5 * alpha1) * (T * T - S(T0 * T0))));
    }
    return rho;
}
// AAD-FORWARD-END eos_density
