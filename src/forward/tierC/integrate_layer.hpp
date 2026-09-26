#pragma once
/// @file
/// @brief Tier C: adaptive RKF45 integration of MAGRATHEA's structure equations through one layer,
/// with step rejection, final-step clipping and step halving at phase boundaries (port of the layer
/// loop of MAGRATHEA's two-sided `hydro` constructor with GSL's `gsl_odeiv2_evolve_apply` and
/// `gsl_odeiv2_evolve_apply_fixed_step`). Host only. Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/hydro.cpp. Copyright (c) 2022
// Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory. The evolve logic follows GSL 2.7.1
// ode-initval2/evolve.c (G. Jungman; GPL-3.0-or-later).

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"

#include <cmath>   // NAN

/// @brief Integrates radius, pressure and temperature from mass coordinate @p m0 to @p m_end through
/// one layer of the planet, as one pass of MAGRATHEA's layer loop does (host only).
///
/// The loop runs while @f$m < m_{\rm end}@f$ and the pressure is above @p P_stop (inside-out) or below
/// it (outside-in). Each pass is GSL's `evolve_apply`: an RKF45 step (`rkf45_step`), clipped to end
/// exactly at @p m_end, rejected and retried with the smaller step while `rkf45_hnew` shrinks it; the
/// start derivative is recomputed (`hydro_rhs`) only after a reset and otherwise reused from the last
/// step. After an accepted step the phase is re-evaluated (`magrathea_find_phase`) and the density at
/// the new point found (`eos_density`, started from the previous one). If the phase changed and the
/// step was longer than @f$h_{\max} = M_\oplus\,\varepsilon@f$ (@p ode_tol), MAGRATHEA backs up to the last
/// grid point and halves the step, taking fixed steps (`evolve_apply_fixed_step`, which fail when the
/// control would shrink them) with the old phase until the step is at most @f$h_{\max}@f$, keeping each
/// fixed step that stays in the old phase as a new grid point; below @f$h_{\max}/10@f$ it fails. A step
/// whose right-hand side is not finite is retried with half the step while @f$h/M_\oplus > 10^{-13}@f$.
/// The number of steps, rejections and halvings is decided at run time with no cap (host-only loop,
/// DESIGN.md R5); the phase ids are control integers (R7). Two density guesses are carried as MAGRATHEA
/// carries them (the right-hand side's and the grid point's); both are differentiated. The mass
/// coordinate is the enclosed mass inside-out and M_tot minus it outside-in; grid masses are kept in
/// MAGRATHEA's stored form (enclosed mass in both directions), so restores reproduce its rounding.
/// Failures (no phase, a step that cannot meet the tolerance, a failed phase-boundary refinement,
/// a right-hand side still not finite at the smallest step) set every output to NaN.
/// Host-only (`AAD_HOST`, registry `profile = "host"`): it never runs on device. The adjoint is
/// `integrate_layer_adj` (DESIGN.md §4: @p out is an array of output slots).
/// @tparam S scalar type (`double`, `dual<T>`)
/// @param m0 mass coordinate at the start, g (differentiated)
/// @param y0 state at the start: r in cm, P in microbar, T in K (differentiated)
/// @param h0 first step, g, h0 > 0 (differentiated)
/// @param rho0 density at the start, g/cm³, the first density guess (differentiated)
/// @param m_end mass coordinate of the end of the layer or of the fitting point, g (differentiated)
/// @param Mtot total planet mass, g (differentiated)
/// @param P_stop inside-out: stop when P ≤ P_stop (the surface pressure); outside-in: stop when
///        P ≥ P_stop (MAGRATHEA uses 10¹⁵ µbar); not differentiated (R7)
/// @param ode_tol relative tolerance of the step control, not differentiated (R7)
/// @param dir +1 inside-out, −1 outside-in (not differentiated)
/// @param layer 0 core, 1 mantle: the phase diagram (not differentiated)
/// @param phase0 phase id at the start (not differentiated)
/// @param[out] out (m, r, P, T, h) at the end, then the grid point before the last one: its stored
///        mass (enclosed mass in both directions), P and T
// AAD-FORWARD-BEGIN integrate_layer
template <class S>
AAD_HOST void integrate_layer(S m0, const S (&y0)[3], S h0, S rho0, S m_end, S Mtot, S P_stop, S ode_tol,
                              int dir, int layer, int phase0, S (&out)[8]) {
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    const S hmax = S(ME) * ode_tol;
    // integration state
    S m = m0;
    S y[3] = {y0[0], y0[1], y0[2]};
    S h = h0;
    S rhot = rho0;   // density at the current point (MAGRATHEA's rhot)
    S gx = rho0;     // density guess of the next right-hand-side call (MAGRATHEA's params.x[0])
    int phase = phase0;
    // last grid point (restore point) and the one before it; masses in MAGRATHEA's stored form
    S gM = (dir > 0) ? m0 : Mtot - m0;
    S gy[3] = {y0[0], y0[1], y0[2]};
    S grho = rho0;
    S pM = gM;
    S pP = y0[1];
    S pT = y0[2];
    // evolve state: steps since the last reset (0: the start derivative is recomputed), last end derivative
    int count = 0;
    S dydt[3] = {S(0), S(0), S(0)};
    int status = ok;
    bool failed = false;
    while (m < m_end && ((dir > 0) ? (y[1] > P_stop) : (y[1] < P_stop))) {
        // ---- gsl_odeiv2_evolve_apply(m -> at most m_end) ----
        {
            const S t0 = m;
            const S dt = m_end - t0;
            S hs = h;
            S k1[3];
            status = ok;
            if (count == 0) {
                const S r = hydro_rhs(t0, y, Mtot, gx, dir, phase, k1);
                if (magrathea_finite(r)) gx = r;
                if (!(magrathea_finite(r) && magrathea_finite(k1[0]) && magrathea_finite(k1[1])
                      && (dir > 0 || magrathea_finite(k1[2])))) {
                    status = badfunc;
                }
            } else {
                for (int i = 0; i < 3; i++) k1[i] = dydt[i];
            }
            while (status == ok) {
                bool final_step = false;
                if ((dt >= S(0) && hs > dt) || (dt < S(0) && hs < dt)) {
                    hs = dt;
                    final_step = true;
                }
                S y1[3];
                S e[3];
                S d1[3];
                gx = rkf45_step(t0, hs, y, k1, Mtot, gx, dir, phase, y1, e, d1);
                for (int i = 0; i < 3; i++) dydt[i] = d1[i];
                if (!(magrathea_finite(y1[0]) && magrathea_finite(y1[1]) && magrathea_finite(y1[2])
                      && magrathea_finite(d1[0]) && magrathea_finite(d1[1])
                      && (dir > 0 || magrathea_finite(d1[2])))) {
                    status = badfunc;
                    break;
                }
                count++;
                const S t1 = final_step ? m_end : t0 + hs;
                const S hn = rkf45_hnew(hs, y1, e, ode_tol);
                if (hn < hs) {
                    // rejected: retry with the smaller step while it still moves t
                    if (aad::abs(hn) < aad::abs(hs) && t1 + hn != t1) {
                        hs = hn;
                        continue;
                    }
                    h = hn;
                    status = failure;
                    break;
                }
                if (!final_step) h = hn;
                m = t1;
                for (int i = 0; i < 3; i++) y[i] = y1[i];
                break;
            }
        }
        if (status != ok) {
            if (status == badfunc && h / S(ME) > S(1E-13)) {
                h = h / S(2);
                count = 0;
                continue;
            }
            failed = true;
            break;
        }
        int new_phase = magrathea_find_phase(layer, y[1], y[2]);
        if (new_phase < 0) {
            failed = true;
            break;
        }
        rhot = eos_density(y[1], y[2], rhot, new_phase);
        if (new_phase != phase) {
            // phase boundary crossed: back up and halve the step until it is at most hmax
            const S dm = (dir > 0) ? m - gM : gM - Mtot + m;
            if (dm > hmax) {
                h = dm;
                do {
                    if (h > hmax || status == failure) h = h / S(2);
                    if (new_phase != phase || status == failure) {
                        count = 0;
                        gx = grho;
                        for (int i = 0; i < 3; i++) y[i] = gy[i];
                        m = (dir > 0) ? gM : Mtot - gM;
                    } else {
                        pM = gM;
                        pP = gy[1];
                        pT = gy[2];
                        gM = (dir > 0) ? m : Mtot - m;
                        for (int i = 0; i < 3; i++) gy[i] = y[i];
                        grho = rhot;
                    }
                    if (h < hmax / S(10)) {
                        failed = true;
                        break;
                    }
                    // ---- gsl_odeiv2_evolve_apply_fixed_step(m, h) with the old phase ----
                    {
                        const S t0 = m;
                        S k1[3];
                        status = ok;
                        const S r = hydro_rhs(t0, y, Mtot, gx, dir, phase, k1);
                        if (magrathea_finite(r)) gx = r;
                        if (!(magrathea_finite(r) && magrathea_finite(k1[0]) && magrathea_finite(k1[1])
                              && (dir > 0 || magrathea_finite(k1[2])))) {
                            status = badfunc;
                        } else {
                            S y1[3];
                            S e[3];
                            S d1[3];
                            gx = rkf45_step(t0, h, y, k1, Mtot, gx, dir, phase, y1, e, d1);
                            for (int i = 0; i < 3; i++) dydt[i] = d1[i];
                            if (!(magrathea_finite(y1[0]) && magrathea_finite(y1[1]) && magrathea_finite(y1[2])
                                  && magrathea_finite(d1[0]) && magrathea_finite(d1[1])
                                  && (dir > 0 || magrathea_finite(d1[2])))) {
                                status = badfunc;
                            } else if (rkf45_hnew(h, y1, e, ode_tol) < h) {
                                status = failure;   // the control would shrink it: rejected, state kept
                            } else {
                                count++;
                                m = t0 + h;
                                for (int i = 0; i < 3; i++) y[i] = y1[i];
                            }
                        }
                    }
                    if (status == ok) {
                        new_phase = magrathea_find_phase(layer, y[1], y[2]);
                        if (new_phase < 0) {
                            failed = true;
                            break;
                        }
                        rhot = eos_density(y[1], y[2], rhot, new_phase);
                    }
                } while (h > hmax);
                if (failed) break;
            }
            phase = new_phase;
        }
        // new grid point
        pM = gM;
        pP = gy[1];
        pT = gy[2];
        gM = (dir > 0) ? m : Mtot - m;
        for (int i = 0; i < 3; i++) gy[i] = y[i];
        grho = rhot;
        gx = rhot;
    }
    if (failed) {
        for (int i = 0; i < 8; i++) out[i] = S(NAN);
        return;
    }
    out[0] = m;
    out[1] = y[0];
    out[2] = y[1];
    out[3] = y[2];
    out[4] = h;
    out[5] = pM;
    out[6] = pP;
    out[7] = pT;
}
// AAD-FORWARD-END integrate_layer
