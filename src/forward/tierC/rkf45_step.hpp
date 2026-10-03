#pragma once
/// @file
/// @brief Tier C: one Runge–Kutta–Fehlberg 4(5) step of MAGRATHEA's structure equations (port of GSL's
/// `rkf45_apply` with MAGRATHEA's right-hand side). Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later
// Port of GSL 2.7.1 ode-initval2/rkf45.c (rkf45_apply; Copyright (C) 2001, 2004, 2007 Brian Gough),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.
// The right-hand side is MAGRATHEA's (https://github.com/Huang-CL/Magrathea, src/hydro.cpp),
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"

/// @brief One RKF45 step of size @p h from (@p t, @p y), as GSL's `gsl_odeiv2_step_rkf45` applies it:
/// the fifth-order solution, the embedded error estimate, and the derivative at the end point.
///
/// Stages @f$k_1@f$ = @p k1 (the derivative at the start, which GSL's evolve layer passes in),
/// @f$k_j = f(t + a_j h,\ y + h\sum_{l<j} b_{jl}k_l)@f$, j = 2…6, with Fehlberg's coefficients
/// @f$a = (1/4, 3/8, 12/13, 1, 1/2)@f$; @f$y_1 = y + h(c_1k_1 + c_3k_3 + c_4k_4 + c_5k_5 + c_6k_6)@f$ with
/// @f$c = (16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55)@f$ (GSL writes them over 7618050);
/// error @f$h(k_1/360 - 128k_3/4275 - 2197k_4/75240 + k_5/50 + 2k_6/55)@f$; @p dydt_out = @f$f(t + h, y_1)@f$.
/// f is `hydro_rhs`. Its density guess is threaded through the seven calls as MAGRATHEA's
/// right-hand side keeps it: each call starts from the last finite density found before it, starting at
/// @p rho_guess; the last one is returned for the next call. A failed evaluation leaves NaN in the
/// outputs (GSL would stop the step there with `GSL_EBADFUNC`); the caller tests them.
/// Device use: one thread per point, all arguments private, constants uniform. The adjoint is
/// `rkf45_step_adj` (DESIGN.md §4: @p y1 and @p dydt_out are arrays of output slots; @p err is a
/// non-differentiated output, R7: at the tolerances used it is dominated by rounding, and it only feeds
/// the step-size control, so it is assigned from `aad::value` and the adjoint takes `T (&err)[3]`).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param t mass coordinate at the start, g (differentiated)
/// @param h step in g, h > 0 (differentiated)
/// @param y state (r in cm, P in microbar, T in K) at @p t (differentiated)
/// @param k1 derivative of the state at @p t (differentiated)
/// @param Mtot total planet mass in g (differentiated)
/// @param rho_guess density guess of the first stage call, g/cm³ (differentiated)
/// @param dir +1 inside-out, −1 outside-in (not differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @param[out] y1 state at @p t + @p h
/// @param[out] err local error estimate (not differentiated)
/// @param[out] dydt_out derivative at @p t + @p h
/// @return the last finite density found by the stage calls, g/cm³ (the next guess)
// AAD-FORWARD-BEGIN rkf45_step
template <class S>
AAD_HD S rkf45_step(S t, S h, const S (&y)[3], const S (&k1)[3], S Mtot, S rho_guess, int dir, int phase,
                    S (&y1)[3], aad::scalar_t<S> (&err)[3], S (&dydt_out)[3]) {
    // GSL 2.7.1 rkf45.c tableau
    constexpr double ah0 = 1.0 / 4.0, ah1 = 3.0 / 8.0, ah2 = 12.0 / 13.0, ah3 = 1.0, ah4 = 1.0 / 2.0;
    constexpr double b3_0 = 3.0 / 32.0, b3_1 = 9.0 / 32.0;
    constexpr double b4_0 = 1932.0 / 2197.0, b4_1 = -7200.0 / 2197.0, b4_2 = 7296.0 / 2197.0;
    constexpr double b5_0 = 8341.0 / 4104.0, b5_1 = -32832.0 / 4104.0, b5_2 = 29440.0 / 4104.0;
    constexpr double b5_3 = -845.0 / 4104.0;
    constexpr double b6_0 = -6080.0 / 20520.0, b6_1 = 41040.0 / 20520.0, b6_2 = -28352.0 / 20520.0;
    constexpr double b6_3 = 9295.0 / 20520.0, b6_4 = -5643.0 / 20520.0;
    constexpr double c1 = 902880.0 / 7618050.0, c3 = 3953664.0 / 7618050.0, c4 = 3855735.0 / 7618050.0;
    constexpr double c5 = -1371249.0 / 7618050.0, c6 = 277020.0 / 7618050.0;
    constexpr double ec1 = 1.0 / 360.0, ec3 = -128.0 / 4275.0, ec4 = -2197.0 / 75240.0, ec5 = 1.0 / 50.0;
    constexpr double ec6 = 2.0 / 55.0;
    S g = rho_guess;   // density guess carried from call to call
    // k2
    S yt2[3];
    for (int i = 0; i < 3; i++) yt2[i] = y[i] + S(ah0) * h * k1[i];
    S k2[3];
    const S rho2 = hydro_rhs(t + S(ah0) * h, yt2, Mtot, g, dir, phase, k2);
    if (magrathea_finite(rho2)) g = rho2;
    // k3
    S yt3[3];
    for (int i = 0; i < 3; i++) yt3[i] = y[i] + h * (S(b3_0) * k1[i] + S(b3_1) * k2[i]);
    S k3[3];
    const S rho3 = hydro_rhs(t + S(ah1) * h, yt3, Mtot, g, dir, phase, k3);
    if (magrathea_finite(rho3)) g = rho3;
    // k4
    S yt4[3];
    for (int i = 0; i < 3; i++) yt4[i] = y[i] + h * (S(b4_0) * k1[i] + S(b4_1) * k2[i] + S(b4_2) * k3[i]);
    S k4[3];
    const S rho4 = hydro_rhs(t + S(ah2) * h, yt4, Mtot, g, dir, phase, k4);
    if (magrathea_finite(rho4)) g = rho4;
    // k5
    S yt5[3];
    for (int i = 0; i < 3; i++)
        yt5[i] = y[i] + h * (S(b5_0) * k1[i] + S(b5_1) * k2[i] + S(b5_2) * k3[i] + S(b5_3) * k4[i]);
    S k5[3];
    const S rho5 = hydro_rhs(t + S(ah3) * h, yt5, Mtot, g, dir, phase, k5);
    if (magrathea_finite(rho5)) g = rho5;
    // k6
    S yt6[3];
    for (int i = 0; i < 3; i++)
        yt6[i] = y[i] + h * (S(b6_0) * k1[i] + S(b6_1) * k2[i] + S(b6_2) * k3[i] + S(b6_3) * k4[i]
                             + S(b6_4) * k5[i]);
    S k6[3];
    const S rho6 = hydro_rhs(t + S(ah4) * h, yt6, Mtot, g, dir, phase, k6);
    if (magrathea_finite(rho6)) g = rho6;
    // fifth-order solution
    for (int i = 0; i < 3; i++)
        y1[i] = y[i] + h * (S(c1) * k1[i] + S(c3) * k3[i] + S(c4) * k4[i] + S(c5) * k5[i] + S(c6) * k6[i]);
    // derivative at the end point
    const S rho7 = hydro_rhs(t + h, y1, Mtot, g, dir, phase, dydt_out);
    if (magrathea_finite(rho7)) g = rho7;
    // difference between the fourth- and fifth-order solutions
    for (int i = 0; i < 3; i++)
        err[i] = aad::value(h * (S(ec1) * k1[i] + S(ec3) * k3[i] + S(ec4) * k4[i] + S(ec5) * k5[i] + S(ec6) * k6[i]));
    return g;
}
// AAD-FORWARD-END rkf45_step
