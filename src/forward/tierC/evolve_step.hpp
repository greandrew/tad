#pragma once
/// @file
/// @brief Tier C: one adaptive RKF45 step of MAGRATHEA's structure equations with its rejections and
/// retries, as GSL's `gsl_odeiv2_evolve_apply` takes it. Host only. Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later
// Port of GSL 2.7.1 ode-initval2/evolve.c (gsl_odeiv2_evolve_apply; Copyright (C) 1996-2000 Gerard Jungman),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.
// Applied to MAGRATHEA's structure equations (https://github.com/Huang-CL/Magrathea, src/hydro.cpp),
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"

/// @brief Advances (@p t0, @p y0) by one accepted RKF45 step of at most @p h, not beyond @p t1, with
/// GSL 2.7.1's `evolve_apply` logic (host only).
///
/// The start derivative is @p dydt_in when @p reuse is 1 (GSL reuses the end derivative of the previous
/// step) and is computed with `hydro_rhs` when @p reuse is 0 (after a reset). A step longer than the
/// remaining interval is clipped to end exactly at @p t1 (final step). After each attempt (`rkf45_step`)
/// the control (`rkf45_hnew`, called on values) suggests a new step; if it shrinks the step, the attempt
/// is rejected and retried from @p y0 with the smaller step, as long as that still moves t by at least one
/// ulp; the
/// number of retries is decided at run time with no cap (host-only loop, DESIGN.md R5). On acceptance
/// the new t is @p t1 for a final step and t0 + step otherwise, and the suggested step is returned
/// except after a final step, which keeps @p h. The density guess is threaded through every
/// right-hand-side call (see `rkf45_step`), rejected attempts included.
/// **The step-size control is not differentiated.** The error estimate is rounding at the tolerances used,
/// so the controller runs on values: a retried step length and the suggested next step @p h_next carry no
/// derivative (@p h_next is a non-differentiated output, DESIGN.md §4, R7). The attempted step @p h and
/// the final-step clip @f$t_1 - t_0@f$ are differentiated, and so is everything in the state update.
/// @p status (a control output, not differentiated) reports GSL's result: 0 accepted; 1 `GSL_FAILURE`
/// (the tolerance cannot be met: @p y holds the rejected attempt, @p th its t and the step that failed);
/// 2 `GSL_EBADFUNC` (a right-hand side is not finite: @p y = @p y0, @p th = (@p t0, @p h)).
/// Host-only (`AAD_HOST`, registry `profile = "host"`): it never runs on device. The adjoint is
/// `evolve_step_adj` (DESIGN.md §4: @p y and @p dydt_out are arrays of output slots, @p t an output slot,
/// the density the trailing output; @p reuse, @p eps_rel, @p dir, @p phase are not differentiated and keep
/// their forward type and position; @p h_next and @p status are non-differentiated outputs, so the
/// adjoint takes `T& h_next` and `int& status` in the same places and sets them as the forward does).
/// @tparam S scalar type (`double`, `dual<T>`)
/// @param t0 mass coordinate at the start, g (differentiated)
/// @param y0 state at the start: r in cm, P in microbar, T in K (differentiated)
/// @param h suggested step, g, h > 0 (differentiated)
/// @param t1 end of the interval (layer end or fitting mass), g (differentiated)
/// @param dydt_in derivative at the start, used when @p reuse = 1 (differentiated)
/// @param reuse 1: start from @p dydt_in; 0: compute the start derivative (not differentiated)
/// @param rho_guess density guess of the first right-hand-side call, g/cm³ (differentiated)
/// @param Mtot total planet mass, g (differentiated)
/// @param eps_rel relative tolerance of the control, not differentiated (R7)
/// @param dir +1 inside-out, −1 outside-in (not differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @param[out] y state after the step
/// @param[out] dydt_out derivative at the end of the last attempt
/// @param[out] t mass coordinate after the step, g
/// @param[out] h_next suggested next step, g (not differentiated)
/// @param[out] status 0 accepted, 1 failure, 2 bad function (not differentiated)
/// @return the last finite density found by the right-hand-side calls, g/cm³ (the next guess)
// AAD-FORWARD-BEGIN evolve_step
template <class S>
AAD_HOST S evolve_step(S t0, const S (&y0)[3], S h, S t1, const S (&dydt_in)[3], int reuse, S rho_guess, S Mtot,
                       S eps_rel, int dir, int phase, S (&y)[3], S (&dydt_out)[3], S& t, aad::scalar_t<S>& h_next,
                       int& status) {
    constexpr int ok = 0;        // GSL_SUCCESS
    constexpr int failure = 1;   // GSL_FAILURE
    constexpr int badfunc = 2;   // GSL_EBADFUNC
    S g = rho_guess;
    for (int i = 0; i < 3; i++) {
        y[i] = y0[i];
        dydt_out[i] = dydt_in[i];
    }
    t = t0;
    h_next = aad::value(h);
    status = ok;
    const S dt = t1 - t0;
    // start derivative: computed after a reset, reused otherwise
    S k1[3];
    if (reuse == 0) {
        const S r = hydro_rhs(t0, y0, Mtot, g, dir, phase, k1);
        if (magrathea_finite(r)) g = r;
        if (!(magrathea_finite(r) && magrathea_finite(k1[0]) && magrathea_finite(k1[1])
              && (dir > 0 || magrathea_finite(k1[2])))) {
            status = badfunc;
            return g;
        }
    } else {
        for (int i = 0; i < 3; i++) k1[i] = dydt_in[i];
    }
    S hs = h;
    for (;;) {
        // try_step: clip to the end of the interval
        bool final_step = false;
        if ((dt >= S(0) && hs > dt) || (dt < S(0) && hs < dt)) {
            hs = dt;
            final_step = true;
        }
        S y1[3];
        aad::scalar_t<S> e[3];
        S d1[3];
        g = rkf45_step(t0, hs, y0, k1, Mtot, g, dir, phase, y1, e, d1);
        for (int i = 0; i < 3; i++) dydt_out[i] = d1[i];
        if (!(magrathea_finite(y1[0]) && magrathea_finite(y1[1]) && magrathea_finite(y1[2]) && magrathea_finite(d1[0])
              && magrathea_finite(d1[1]) && (dir > 0 || magrathea_finite(d1[2])))) {
            status = badfunc;
            return g;
        }
        const S tn = final_step ? t1 : t0 + hs;
        // step-size control on values (not differentiated)
        const aad::scalar_t<S> hv = aad::value(hs);
        const aad::scalar_t<S> tv = aad::value(tn);
        const aad::scalar_t<S> yv[3] = {aad::value(y1[0]), aad::value(y1[1]), aad::value(y1[2])};
        const aad::scalar_t<S> hn = rkf45_hnew(hv, yv, e, aad::value(eps_rel));
        if (hn < hv) {
            // rejected: retry with the smaller step while it still moves t
            if (aad::abs(hn) < aad::abs(hv) && tv + hn != tv) {
                hs = S(hn);
                continue;
            }
            for (int i = 0; i < 3; i++) y[i] = y1[i];
            t = tn;
            h_next = hn;
            status = failure;
            return g;
        }
        for (int i = 0; i < 3; i++) y[i] = y1[i];
        t = tn;
        h_next = final_step ? aad::value(h) : hn;
        return g;
    }
}
// AAD-FORWARD-END evolve_step
