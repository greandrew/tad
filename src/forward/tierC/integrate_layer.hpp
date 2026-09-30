#pragma once
/// @file
/// @brief Tier C: adaptive RKF45 integration of MAGRATHEA's structure equations through one layer:
/// MAGRATHEA's layer loop (the two-sided `hydro` constructor) with step halving at phase boundaries, the
/// phase switch placed exactly on the phase boundary. Host only. Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later AND MIT
// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/hydro.cpp and src/phase.cpp,
// Copyright (c) 2022 Huang-CL, MIT License: see LICENSE-MAGRATHEA in this directory.
// The section marked "evolve_apply_fixed_step" is a port of GSL 2.7.1 ode-initval2/evolve.c
// (gsl_odeiv2_evolve_apply_fixed_step; Copyright (C) 1996-2000 Gerard Jungman),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"

#include <cmath>   // NAN

/// @brief Integrates radius, pressure and temperature from mass coordinate @p m0 to @p m_end through
/// one layer of the planet, as one pass of MAGRATHEA's layer loop does, with each phase switch placed on
/// the phase boundary (host only).
///
/// The loop runs while @f$m < m_{\rm end}@f$ and the pressure is above @p P_stop (inside-out) or below
/// it (outside-in). Each pass takes one adaptive step (`evolve_step`: RKF45 with rejections, retries and
/// the final-step clip at @p m_end; the start derivative is recomputed only after a reset). After an
/// accepted step the phase is re-evaluated (`magrathea_find_phase`) and the density at the new point
/// found (`eos_density`, started from the previous one). A step whose right-hand side is not finite is
/// retried with half the step while @f$h/M_\oplus > 10^{-13}@f$.
///
/// **Phase change.** As in MAGRATHEA, if the phase changed and the step was longer than
/// @f$h_{\max} = M_\oplus\,\varepsilon@f$ (@p ode_tol), the integration backs up to the last grid point
/// and halves the step, taking fixed steps (`evolve_apply_fixed_step`: fail when the control would
/// shrink them) with the old phase until the step is at most @f$h_{\max}@f$, keeping each fixed step
/// that stays in the old phase as a new grid point; below @f$h_{\max}/10@f$ it fails. The step that
/// finally crosses (from the last grid point, of length @f$h_c \le h_{\max}@f$) is then cut at the phase
/// boundary instead of switching at its end: with @f$g(P, T) = c_P P + c_T T + c_{TT} T^2 + c_0@f$ (P in GPa)
/// the boundary curve of the phase diagram between the two phases (for the hydrosphere: vertical lines
/// @f$P = 0.208566@f$, @f$0.6324@f$, @f$2.216@f$ and @f$30.9@f$ GPa, and below 2.216 GPa between Ice VI and
/// Ice VII @f$g = T - T_{t2}(P)@f$ with MAGRATHEA's Dunaeva curve
/// @f$T_{t2} = a + bP' + c\ln P' + d/P' + e\sqrt{P'}@f$, P′ in bar), the fraction @f$s@f$ of the step with
/// @f$g(y(s\,h_c)) = 0@f$ is found by a chord through the ends of the step followed by Newton iterations
/// @f$s \leftarrow s - g/(h_c\,\nabla g\cdot y')@f$ (@f$y'@f$ the derivative at the trial point, @f$s@f$ kept in
/// @f$[-1, 2]@f$): at least one, then while @f$|g| > 10^{-13}@f$ of its terms' size, at most 8 in all (bounded
/// loop, DESIGN.md R5; if the last one still misses the test, its trial point is used), each trial point one
/// `rkf45_step` of length @f$s\,h_c@f$ with the old phase. The crossing step is at most @f$M_\oplus\cdot@f$
/// @p ode_tol long, so its end values of @f$g@f$ differ by little more than their rounding; the Newton step makes
/// the switch position depend on the state through the analytic slope instead of through the chord's
/// difference quotient (a documented change of this boundary solve, not of MAGRATHEA's numbers: it moves
/// the end state at the rounding level). The integration continues from the boundary
/// point with the new phase, reusing the old phase's derivative there as MAGRATHEA reuses it at the end
/// of the crossing step. So the switch position follows the boundary, and its motion is part of the
/// derivative. If the ends of the step do not bracket the boundary, the switch stays at the end of the
/// step, as in MAGRATHEA. The numbers of steps, rejections and halvings are decided at run time with no
/// cap (host-only loop, DESIGN.md R5); the phase ids are control integers (R7). Two density guesses are
/// carried as MAGRATHEA carries them (the right-hand side's and the grid point's); both are
/// differentiated. The mass coordinate is the enclosed mass inside-out and M_tot minus it outside-in;
/// grid masses are kept in MAGRATHEA's stored form (enclosed mass in both directions), so restores
/// reproduce its rounding. Failures (no phase, a step that cannot meet the tolerance, a phase-boundary
/// refinement that cannot halve further, a right-hand side still not finite at the smallest step) set
/// every output to NaN.
/// **The step-size control is not differentiated** (as in `evolve_step`): the suggested steps, the
/// halving of a step that is not finite or crosses a phase boundary, and the control's test of a fixed
/// step run on values, so the step lengths after the first carry no derivative. The first step @p h0, the
/// final-step clip at @p m_end, the crossing-step length from the last grid point and its boundary
/// fraction are differentiated, and so is everything in the state update. The last step length and the
/// grid point before the last one depend on where the control put the grid, so they are
/// non-differentiated outputs (@p ctl, DESIGN.md §4, R7). The derivative is therefore taken at the
/// executed step sequence: it omits the steps' response to the state, which is of the order of the
/// tolerance, and agrees with finite differences of the whole integration to about 300·@p ode_tol
/// relative (observed 3·10⁻⁶ at 10⁻⁸, 4·10⁻⁸ at 10⁻¹⁰; at 10⁻¹² and below the agreement is limited by
/// rounding in the finite differences, about 10⁻⁸). Ice VII's density has a slope kink at 300 K
/// (`eos_density`) that is not located: a step across it adds noise at the tolerance level.
/// Host-only (`AAD_HOST`, registry `profile = "host"`): it never runs on device. The adjoint is
/// `integrate_layer_adj` (DESIGN.md §4: @p out is an array of output slots; @p ctl is an array of
/// non-differentiated outputs, `T (&ctl)[4]` in the adjoint).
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
/// @param layer 0 core, 1 mantle, 2 hydrosphere: the phase diagram (not differentiated)
/// @param phase0 phase id at the start (not differentiated)
/// @param[out] out (m, r, P, T) at the end
/// @param[out] ctl the suggested next step h at the end, then the grid point before the last one: its
///        stored mass (enclosed mass in both directions), P and T (not differentiated)
// AAD-FORWARD-BEGIN integrate_layer
template <class S>
AAD_HOST void integrate_layer(S m0, const S (&y0)[3], S h0, S rho0, S m_end, S Mtot, S P_stop, S ode_tol,
                              int dir, int layer, int phase0, S (&out)[4], aad::scalar_t<S> (&ctl)[4]) {
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    constexpr int nb_max = 8;          // cap on the Newton iterations of the boundary solve
    constexpr double g_rel = 1e-13;    // boundary solve: |g| below this fraction of its terms' size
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
    // evolve state: 0 after a reset (the start derivative is recomputed), else the last end derivative is reused
    int count = 0;
    S dydt[3] = {S(0), S(0), S(0)};
    int status = ok;
    bool failed = false;
    while (m < m_end && ((dir > 0) ? (y[1] > P_stop) : (y[1] < P_stop))) {
        {
            S y1[3];
            S d1[3];
            S tn;
            aad::scalar_t<S> hn;
            gx = evolve_step(m, y, h, m_end, dydt, (count > 0) ? 1 : 0, gx, Mtot, ode_tol, dir, phase, y1, d1, tn, hn, status);
            if (status == ok) {
                m = tn;
                h = S(hn);
                for (int i = 0; i < 3; i++) {
                    y[i] = y1[i];
                    dydt[i] = d1[i];
                }
                count = 1;
            }
        }
        if (status != ok) {
            if (status == badfunc && h / S(ME) > S(1E-13)) {
                h = S(aad::value(h) / 2);   // step control on values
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
                h = S(aad::value(dm));   // step control on values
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
                    // ---- evolve_apply_fixed_step(m, h) with the old phase (GSL port, GPL-3.0-or-later) ----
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
                            aad::scalar_t<S> e[3];
                            S d1[3];
                            gx = rkf45_step(t0, h, y, k1, Mtot, gx, dir, phase, y1, e, d1);
                            const aad::scalar_t<S> yv[3] = {aad::value(y1[0]), aad::value(y1[1]), aad::value(y1[2])};
                            for (int i = 0; i < 3; i++) dydt[i] = d1[i];
                            if (!(magrathea_finite(y1[0]) && magrathea_finite(y1[1]) && magrathea_finite(y1[2])
                                  && magrathea_finite(d1[0]) && magrathea_finite(d1[1])
                                  && (dir > 0 || magrathea_finite(d1[2])))) {
                                status = badfunc;
                            } else if (rkf45_hnew(aad::value(h), yv, e, aad::value(ode_tol)) < aad::value(h)) {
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
            if (status == ok && new_phase != phase) {
                // ---- the crossing step from the last grid point: cut it at the phase boundary ----
                // boundary curve g = cP·P[GPa] + cT·T + cTT·T² + c0 = 0 of the higher-priority phase
                // (MAGRATHEA's find_phase_Si_default / find_phase_Fe_default / find_phase_water_legacy), or,
                // for Ice VI | Ice VII below 2.216 GPa, g = T - Tt2(P) with the Dunaeva curve
                // Tt2 = ta + tb·P' + tc·ln P' + td/P' + te·sqrt(P'), P' in bar
                double cP = 1, cT = 0, cTT = 0, c0 = 0;
                bool dunaeva = false;
                constexpr double ta = -47.8507, tb = 0, tc = -389.006, td = 0.9932, te = 28.8539;
                const int q = (phase > new_phase) ? phase : new_phase;
                if (layer == 2) {
                    if (q == 8) {          // Ice Ih | Ice Dummy: P = 0.208566 GPa
                        c0 = -0.208566;
                    } else if (q == 9) {   // Ice Dummy | Ice VI: P = 0.6324 GPa
                        c0 = -0.6324;
                    } else if (q == 10) {  // Ice VI | Ice VII: the Dunaeva curve below 2.216 GPa, else P = 2.216 GPa
                        if (gy[1] / S(1E10) < S(2.216)) {
                            dunaeva = true;
                        } else {
                            c0 = -2.216;
                        }
                    } else {               // Ice VII | Ice X: P = 30.9 GPa
                        c0 = -30.9;
                    }
                } else if (layer == 0) {
                    // Fe liquid if T > 12.8 P + 2424 and T > 13.7 P + 2328: the binding line at the grid point
                    const bool line1 = S(12.8) * (gy[1] / S(1E10)) + S(2424) >= S(13.7) * (gy[1] / S(1E10)) + S(2328);
                    cP = line1 ? -12.8 : -13.7;
                    cT = 1;
                    c0 = line1 ? -2424 : -2328;
                } else if (q == 6) {   // Si PPv: P > 112.5 + 7e-3 T
                    c0 = -112.5;
                    cT = -7E-3;
                } else if (q == 5) {   // Brg: P > 24.3 - 2.12e-4 T - 3.49e-7 T^2
                    c0 = -24.3;
                    cT = 2.12E-4;
                    cTT = 3.49E-7;
                } else if (q == 4) {   // Rwd: P > 8.69 + 6.05e-3 T
                    c0 = -8.69;
                    cT = -6.05E-3;
                } else {               // Wds: P > 9.45 + 2.76e-3 T
                    c0 = -9.45;
                    cT = -2.76E-3;
                }
                const S mb0 = (dir > 0) ? gM : Mtot - gM;   // start of the crossing step (restore point)
                const S hc = m - mb0;
                S g0 = S(cP) * (gy[1] / S(1E10)) + S(cT) * gy[2] + S(cTT) * gy[2] * gy[2] + S(c0);
                if (dunaeva) {
                    const S pb = gy[1] / S(1E10) * S(1E4);
                    g0 = gy[2] - (S(ta) + S(tb) * pb + S(tc) * aad::log(pb) + S(td) / pb + S(te) * aad::sqrt(pb));
                }
                S kb[3];
                S gb = grho;
                const S rb = hydro_rhs(mb0, gy, Mtot, gb, dir, phase, kb);
                if (magrathea_finite(rb)) gb = rb;
                S ye[3];
                aad::scalar_t<S> ee[3];
                S de[3];
                gb = rkf45_step(mb0, hc, gy, kb, Mtot, gb, dir, phase, ye, ee, de);
                S g1 = S(cP) * (ye[1] / S(1E10)) + S(cT) * ye[2] + S(cTT) * ye[2] * ye[2] + S(c0);
                if (dunaeva) {
                    const S pb = ye[1] / S(1E10) * S(1E4);
                    g1 = ye[2] - (S(ta) + S(tb) * pb + S(tc) * aad::log(pb) + S(td) / pb + S(te) * aad::sqrt(pb));
                }
                if (magrathea_finite(g1) && ((g0 < S(0) && g1 > S(0)) || (g0 > S(0) && g1 < S(0)))) {
                    S s = g0 / (g0 - g1);   // chord through the ends of the step
                    S yb[3];
                    aad::scalar_t<S> eb[3];
                    S db[3];
                    gb = rkf45_step(mb0, s * hc, gy, kb, Mtot, gb, dir, phase, yb, eb, db);
                    S gs = S(cP) * (yb[1] / S(1E10)) + S(cT) * yb[2] + S(cTT) * yb[2] * yb[2] + S(c0);
                    if (dunaeva) {
                        const S pb = yb[1] / S(1E10) * S(1E4);
                        gs = yb[2] - (S(ta) + S(tb) * pb + S(tc) * aad::log(pb) + S(td) / pb + S(te) * aad::sqrt(pb));
                    }
                    for (int nb = 0; nb < nb_max; nb++) {
                        S size = aad::abs(S(cP) * (yb[1] / S(1E10))) + aad::abs(S(cT) * yb[2])
                               + aad::abs(S(cTT) * yb[2] * yb[2]) + aad::abs(S(c0));
                        S slope = hc * (S(cP) * (db[1] / S(1E10)) + (S(cT) + S(2 * cTT) * yb[2]) * db[2]);
                        if (dunaeva) {
                            const S pb = yb[1] / S(1E10) * S(1E4);
                            size = aad::abs(yb[2]) + aad::abs(S(ta)) + aad::abs(S(tb) * pb) + aad::abs(S(tc) * aad::log(pb))
                                 + aad::abs(S(td) / pb) + aad::abs(S(te) * aad::sqrt(pb));
                            // dg/dP [per microbar] = -Tt2'(P') dP'/dP, dP'/dP = 1e-6; dg/dT = 1
                            const S dTt = S(tb) + S(tc) / pb - S(td) / (pb * pb) + S(te) / (S(2) * aad::sqrt(pb));
                            slope = hc * (-dTt * S(1E-6) * db[1] + db[2]);
                        }
                        // at least one Newton step: the switch position then follows the analytic slope rather than
                        // the chord's difference of two nearly equal end values
                        if (nb > 0 && !(aad::abs(gs) > S(g_rel) * size)) break;
                        s = aad::min(aad::max(s - gs / slope, S(-1)), S(2));   // Newton on the step fraction
                        gb = rkf45_step(mb0, s * hc, gy, kb, Mtot, gb, dir, phase, yb, eb, db);
                        gs = S(cP) * (yb[1] / S(1E10)) + S(cT) * yb[2] + S(cTT) * yb[2] * yb[2] + S(c0);
                        if (dunaeva) {
                            const S pb = yb[1] / S(1E10) * S(1E4);
                            gs = yb[2] - (S(ta) + S(tb) * pb + S(tc) * aad::log(pb) + S(td) / pb + S(te) * aad::sqrt(pb));
                        }
                    }
                    // continue from the boundary point with the new phase; the old phase's derivative
                    // there is the next start derivative, as MAGRATHEA reuses it at the end of the step
                    m = mb0 + s * hc;
                    for (int i = 0; i < 3; i++) {
                        y[i] = yb[i];
                        dydt[i] = db[i];
                    }
                    count = 1;
                    rhot = eos_density(y[1], y[2], rhot, new_phase);
                }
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
        for (int i = 0; i < 4; i++) {
            out[i] = S(NAN);
            ctl[i] = aad::value(S(NAN));
        }
        return;
    }
    out[0] = m;
    out[1] = y[0];
    out[2] = y[1];
    out[3] = y[2];
    ctl[0] = aad::value(h);
    ctl[1] = aad::value(pM);
    ctl[2] = aad::value(pP);
    ctl[3] = aad::value(pT);
}
// AAD-FORWARD-END integrate_layer
