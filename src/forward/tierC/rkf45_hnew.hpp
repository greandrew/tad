#pragma once
/// @file
/// @brief Tier C: the step-size control of MAGRATHEA's ODE integration (port of GSL's standard control
/// `std_control_hadjust` as `gsl_odeiv2_control_y_new(1e-15, eps_rel)` configures it, for RKF45).
/// Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later
// Port of GSL 2.7.1 ode-initval2/cstd.c (std_control_hadjust; Copyright (C) 1996-2000 Gerard Jungman),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.
// Configured as MAGRATHEA configures it (https://github.com/Huang-CL/Magrathea, src/hydro.cpp),
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>

/// @brief New step size after an RKF45 step of size @p h that produced state @p y and error @p err.
///
/// @f$D_i = \varepsilon_{\rm rel}|y_i| + \varepsilon_{\rm abs}@f$ (@f$a_y = 1@f$, @f$a_{dy/dt} = 0@f$,
/// @f$\varepsilon_{\rm abs} = 10^{-15}@f$), @f$r = \max(\text{DBL\_MIN}, \max_i |{\rm err}_i|/D_i)@f$. If
/// @f$r > 1.1@f$ the step is rejected and shrunk: @f$h\max(0.2,\ 0.9\,r^{-1/5})@f$; if @f$r < 0.5@f$ it grows:
/// @f$h\min(5, \max(1, 0.9\,r^{-1/6}))@f$; otherwise @p h is returned unchanged. The two thresholds are
/// source-level branches decided on values; the limits are library selects. The caller recognises a
/// rejection by a returned value below @p h (GSL's `GSL_ODEIV_HADJ_DEC`). GSL skips a component whose
/// ratio is NaN; the callers never pass a non-finite error.
/// Device use: one thread per point, all arguments private. The adjoint is `rkf45_hnew_adj`
/// (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param h step just taken, h > 0 (differentiated)
/// @param y state at the end of the step (differentiated)
/// @param err error estimate of the step (differentiated)
/// @param eps_rel relative tolerance (MAGRATHEA's `ode_eps_rel1`), not differentiated (R7)
/// @return the suggested step size
// AAD-FORWARD-BEGIN rkf45_hnew
template <class S>
AAD_HD S rkf45_hnew(S h, const S (&y)[3], const S (&err)[3], S eps_rel) {
    constexpr double eps_abs = 1e-15;                    // MAGRATHEA's absolute tolerance
    constexpr double safety = 0.9;                       // GSL's S
    constexpr double dbl_min = 2.2250738585072014e-308;  // DBL_MIN, the start of the maximum
    constexpr int ord = 5;                               // order of the RKF45 pair
    const S D0 = eps_rel * aad::abs(y[0]) + S(eps_abs);
    const S D1 = eps_rel * aad::abs(y[1]) + S(eps_abs);
    const S D2 = eps_rel * aad::abs(y[2]) + S(eps_abs);
    const S r0 = aad::abs(err[0]) / aad::abs(D0);
    const S r1 = aad::abs(err[1]) / aad::abs(D1);
    const S r2 = aad::abs(err[2]) / aad::abs(D2);
    const S rmax = aad::max(aad::max(aad::max(S(dbl_min), r0), r1), r2);
    if (rmax > S(1.1)) {
        // decrease, no more than a factor of 5
        const S r = S(safety) / aad::pow(rmax, S(1.0 / ord));
        return aad::max(r, S(0.2)) * h;
    }
    if (rmax < S(0.5)) {
        // increase, no more than a factor of 5, never a decrease
        const S r = S(safety) / aad::pow(rmax, S(1.0 / (ord + 1.0)));
        return aad::max(aad::min(r, S(5.0)), S(1.0)) * h;
    }
    return h;
}
// AAD-FORWARD-END rkf45_hnew
