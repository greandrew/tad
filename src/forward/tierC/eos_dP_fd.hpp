#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's numerical EOS partial derivatives ∂P/∂ρ|_T and ∂P/∂T|_ρ (port of GSL's
/// `gsl_deriv_central` as `dP_EOS`, `EOS::pPprho_T` and `EOS::pPpT_rho` call it). Registry hashes the
/// marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later AND MIT
// The difference scheme is a port of GSL 2.7.1 deriv/deriv.c (central_deriv, gsl_deriv_central;
// Copyright (C) 2004, 2007 Brian Gough),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.
// Its use (functions, steps, subtracted pressure) is MAGRATHEA's (https://github.com/Huang-CL/Magrathea,
// src/EOS.cpp),
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"

/// @brief Central-difference derivative of @f$f(z) = P_{\rm EOS} - P@f$ with respect to ρ (@p wrt = 0,
/// step 10⁻⁴ g/cm³) or T (@p wrt = 1, step 10⁻² K), by GSL 2.7.1's `gsl_deriv_central`.
///
/// GSL's scheme: with @f$f_{\pm1} = f(z \pm h)@f$ and @f$f_{\pm1/2} = f(z \pm h/2)@f$,
/// @f$r_3 = (f_{+1} - f_{-1})/2@f$, @f$r_5 = \tfrac43(f_{+1/2} - f_{-1/2}) - \tfrac13 r_3@f$, result
/// @f$r_5/h@f$, truncation error @f$|(r_5 - r_3)/h|@f$ and a rounding-error estimate from
/// @f$|f|\cdot\varepsilon@f$. If the rounding error is the smaller (and both are positive) it evaluates
/// the rule again at @f$h_{\rm opt} = h\,({\rm round}/(2\,{\rm trunc}))^{1/3}@f$ and keeps that result
/// when its error is smaller and it lies within four error estimates of the first: 4 or 8 evaluations of
/// `eos_press`, the choice decided on values. @p P is subtracted from each evaluation, as in MAGRATHEA's
/// Newton residual `P_EOS` (target pressure) and not in `P_T`/`P_rho` (pass @p P = 0); the subtraction
/// changes the rounding of the differences, not their exact value. The clamp of `P_EOS` below the
/// phase's minimum pressure is applied by the caller (`eos_density`).
/// Device use: one thread per point, all arguments private, constants uniform. The adjoint is
/// `eos_dP_fd_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param rho density in g/cm³, ρ > 0 (differentiated)
/// @param T temperature in K, T > 0 (differentiated)
/// @param P pressure in GPa subtracted from every evaluation (differentiated; 0 for the plain partials)
/// @param phase phase id 0–6 (not differentiated)
/// @param wrt 0: derivative with respect to @p rho; 1: with respect to @p T (not differentiated)
/// @return ∂P/∂ρ in GPa·cm³/g (@p wrt = 0) or ∂P/∂T in GPa/K (@p wrt = 1)
// AAD-FORWARD-BEGIN eos_dP_fd
template <class S>
AAD_HD S eos_dP_fd(S rho, S T, S P, int phase, int wrt) {
    constexpr double eps = 2.2204460492503131e-16;   // GSL_DBL_EPSILON
    constexpr double h_rho = 1E-4;                    // MAGRATHEA's steps: dP_EOS, pPprho_T
    constexpr double h_T = 1E-2;                      // pPpT_rho
    const S x = (wrt == 0) ? rho : T;
    const S h = (wrt == 0) ? S(h_rho) : S(h_T);
    // central_deriv(f, x, h)
    S fm1;
    S fp1;
    S fmh;
    S fph;
    if (wrt == 0) {
        fm1 = eos_press(x - h, T, phase) - P;
        fp1 = eos_press(x + h, T, phase) - P;
        fmh = eos_press(x - h / S(2), T, phase) - P;
        fph = eos_press(x + h / S(2), T, phase) - P;
    } else {
        fm1 = eos_press(rho, x - h, phase) - P;
        fp1 = eos_press(rho, x + h, phase) - P;
        fmh = eos_press(rho, x - h / S(2), phase) - P;
        fph = eos_press(rho, x + h / S(2), phase) - P;
    }
    const S r3 = S(0.5) * (fp1 - fm1);
    const S r5 = S(4.0 / 3.0) * (fph - fmh) - S(1.0 / 3.0) * r3;
    const S e3 = (aad::abs(fp1) + aad::abs(fm1)) * S(eps);
    const S e5 = S(2.0) * (aad::abs(fph) + aad::abs(fmh)) * S(eps) + e3;
    const S dy = aad::max(aad::abs(r5 / h), aad::abs(r3 / h)) * (aad::abs(x) / h) * S(eps);
    const S r_0 = r5 / h;
    const S trunc = aad::abs((r5 - r3) / h);
    const S round = aad::abs(e5 / h) + dy;
    const S error = round + trunc;
    S result = r_0;
    if (round < trunc && (round > S(0) && trunc > S(0))) {
        // second pass at the optimised step
        const S h_opt = h * aad::pow(round / (S(2.0) * trunc), S(1.0 / 3.0));
        S gm1;
        S gp1;
        S gmh;
        S gph;
        if (wrt == 0) {
            gm1 = eos_press(x - h_opt, T, phase) - P;
            gp1 = eos_press(x + h_opt, T, phase) - P;
            gmh = eos_press(x - h_opt / S(2), T, phase) - P;
            gph = eos_press(x + h_opt / S(2), T, phase) - P;
        } else {
            gm1 = eos_press(rho, x - h_opt, phase) - P;
            gp1 = eos_press(rho, x + h_opt, phase) - P;
            gmh = eos_press(rho, x - h_opt / S(2), phase) - P;
            gph = eos_press(rho, x + h_opt / S(2), phase) - P;
        }
        const S q3 = S(0.5) * (gp1 - gm1);
        const S q5 = S(4.0 / 3.0) * (gph - gmh) - S(1.0 / 3.0) * q3;
        const S f3 = (aad::abs(gp1) + aad::abs(gm1)) * S(eps);
        const S f5 = S(2.0) * (aad::abs(gph) + aad::abs(gmh)) * S(eps) + f3;
        const S dy_opt = aad::max(aad::abs(q5 / h_opt), aad::abs(q3 / h_opt)) * (aad::abs(x) / h_opt) * S(eps);
        const S r_opt = q5 / h_opt;
        const S trunc_opt = aad::abs((q5 - q3) / h_opt);
        const S round_opt = aad::abs(f5 / h_opt) + dy_opt;
        const S error_opt = round_opt + trunc_opt;
        if (error_opt < error && aad::abs(r_opt - r_0) < S(4.0) * error) {
            result = r_opt;
        }
    }
    return result;
}
// AAD-FORWARD-END eos_dP_fd
