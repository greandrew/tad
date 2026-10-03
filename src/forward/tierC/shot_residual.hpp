#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's two-sided shooting residual for a planet of up to three layers — iron core,
/// silicate mantle, water/ice hydrosphere — (port of `fitting_error` with the two-sided `hydro` constructor
/// and the fitting-mass choice of `fitting_method`). Host only. Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/hydro.cpp and src/EOS.cpp.
// Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/magrathea_params.hpp"

#include <cmath>   // NAN

/// @brief Mismatch at the fitting mass between an inside-out and an outside-in integration of a
/// planet with an iron core, a silicate mantle and a water/ice hydrosphere, with trial surface radius
/// @p Rp, central pressure @p Pc and central temperature @p Tc: @f$F = \big(\frac{R_i - R_o}{R_i + R_o},
/// \frac{P_i - P_o}{P_i + P_o}, \frac{T_i - T_o}{T_i + T_o}\big)@f$ (host only).
///
/// Layer masses @f$M_c = f_c M@f$, @f$M_m = f_m M@f$ and @f$M_w = (1 - f_c - f_m)M@f$ Earth masses,
/// @f$M_{\rm tot} = (M_c + M_m + M_w)M_\oplus@f$. A layer lighter than 1 g is skipped, as MAGRATHEA skips
/// it (an absolute threshold, as in MAGRATHEA): with @p fm computed as `1 - fc` in floating point the water
/// fraction @f$(1 - f_c) - f_m@f$ is exactly 0 and the planet is the two-layer core–mantle planet, whereas
/// decimal inputs meant as @f$f_m = 1 - f_c@f$ can leave a water layer of order @f$10^{-16}M@f$ (kept) or a
/// negative one (skipped), which changes the derivatives, not the values. A massless mantle puts the water
/// directly on the core. At a face of the simplex the derivative is that of the skip branch, not the
/// one-sided derivative into the simplex. A core lighter than 1 g (MAGRATHEA would start the central ball in
/// the mantle) is not supported and gives NaN.
/// The fitting mass is @f$0.2\,M_{\rm tot}@f$, moved up by @f$2\cdot10^{-4}M_{\rm tot}@f$ when a layer boundary
/// lies within @f$10^{-4}M_{\rm tot}@f$ of it and the next layer outward is heavier than
/// @f$5\cdot10^{-4}M_{\rm tot}@f$ (MAGRATHEA's `fitting_method`; when it has to pass a thin mantle,
/// MAGRATHEA adds the passed mass with an `int` accumulator, which truncates it to 0 — kept).
/// Inside-out: a central ball of mass @f$\min(10^{14}\,{\rm g},\ 0.9M_c)@f$ at the central density, its
/// pressure from the Taylor term @f$P_c - 2\pi G(\rho_c r_1)^2/3@f$ and its temperature and density
/// from one adiabatic step (`eos_density`, `eos_dP`: MAGRATHEA's `EOS::density(P1, T1, ρ, P2, T2)`
/// and `dTdP_S`), then `integrate_layer` through the core and, while the fitting mass lies further out,
/// the mantle and the hydrosphere, until the fitting mass (or the surface pressure @p P0) is reached;
/// the later layers start their density at the central ball's temperature, as MAGRATHEA does.
/// Outside-in: from (@p Rp, @p P0, @p Tsurf) through the hydrosphere, the mantle and, if needed, the core,
/// to the fitting mass. Each layer starts at the phase and density (Newton start −1) of its first point
/// and with MAGRATHEA's first step @f$r^4P/(1000\,G\,m)@f$. MAGRATHEA's corrections for a branch that
/// stops short of the fitting mass (pressure below @p P0 inside-out, P ≥ 10¹⁵ µbar outside-in) are kept;
/// the grid point before the last one, which they interpolate with, is a non-differentiated output of
/// `integrate_layer` (it depends on where the step control put the grid), so its contribution to those
/// corrections is not differentiated. Converged shots reach the fitting mass on both branches and do not
/// take them. Configuration: adiabatic where the phase has a thermal model, no temperature jumps at the
/// layer boundaries, no atmosphere; the hydrosphere uses MAGRATHEA's legacy water phase diagram. Any
/// failure (no phase, a density or integration failure) gives NaN in @p F.
/// Host-only (`AAD_HOST`, registry `profile = "host"`): it never runs on device. The adjoint is
/// `shot_residual_adj` (DESIGN.md §4: @p F is an array of output slots).
/// @tparam S scalar type (`double`, `dual<T>`)
/// @param Rp trial planet radius in cm (differentiated)
/// @param Pc trial central pressure in microbar (differentiated)
/// @param Tc trial central temperature in K (differentiated)
/// @param M planet mass in Earth masses (differentiated)
/// @param fc core mass fraction, 0 < fc ≤ 1 (differentiated)
/// @param fm mantle mass fraction, 0 ≤ fm ≤ 1 − fc; the water fraction is 1 − fc − fm (differentiated)
/// @param Tsurf surface temperature in K, not differentiated (R7)
/// @param P0 surface pressure in microbar (MAGRATHEA's `P_surface`), not differentiated (R7)
/// @param ode_tol relative tolerance of the integrations (`ode_eps_rel1`), not differentiated (R7)
/// @param[out] F normalised mismatch of radius, pressure and temperature at the fitting mass
// AAD-FORWARD-BEGIN shot_residual
template <class S>
AAD_HOST void shot_residual(S Rp, S Pc, S Tc, S M, S fc, S fm, S Tsurf, S P0, S ode_tol, S (&F)[3]) {
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double ME = 5.9722E27;       // Earth mass, g
    constexpr double P_max = 1E15;         // outside-in stop pressure, microbar
    constexpr double mFe = 55.845;         // molar mass, g/mol
    for (int i = 0; i < 3; i++) F[i] = S(NAN);
    // layer masses (Earth masses) and fitting mass (fitting_method)
    const S Mc = fc * M;
    const S Mm = fm * M;
    const S Mw = (S(1) - fc - fm) * M;
    const S Mtot = (Mc + Mm + Mw) * S(ME);
    // massless layers (below 1 g) are skipped, as MAGRATHEA skips them; a massless core is not ported
    if (Mc * S(ME) < S(1)) return;
    const bool mantle_massless = Mm * S(ME) < S(1);
    const bool water_massless = Mw * S(ME) < S(1);
    S Mfit = S(0.2) * Mtot;
    if (aad::abs(Mc * S(ME) - Mfit) / Mtot < S(1E-4)) {
        // the core-mantle boundary lies at the fitting mass: move it past the next massive layer's start
        if (Mm * S(ME) > S(5E-4) * Mtot) {
            Mfit = Mfit + S(2E-4) * Mtot;
        } else if (Mw * S(ME) > S(5E-4) * Mtot) {
            // MAGRATHEA adds the skipped masses with an int accumulator (truncated, not differentiated)
            const int skipped = static_cast<int>(aad::value(Mm));
            Mfit = Mfit + (S(double(skipped)) * S(ME) + S(2E-4) * Mtot);
        }
    } else if (!(Mc * S(ME) > Mfit) && aad::abs((Mc + Mm) * S(ME) - Mfit) / Mtot < S(1E-4)) {
        // the mantle-water boundary lies at the fitting mass
        if (Mw * S(ME) > S(5E-4) * Mtot) {
            Mfit = Mfit + S(2E-4) * Mtot;
        }
    }
    // ---- inside-out: centre and central ball ----
    const int ph_c = magrathea_find_phase(0, Pc, Tc);
    if (ph_c < 0) return;
    double mmol = NAN, V0 = NAN, gamma0 = NAN, beta = NAN, gammainf = NAN;   // core phases (EOSlist.cpp)
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;   // Fe hcp (Smith)
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;          // Fe liquid (Dorogokupets)
    default: break;
    }
    const S rho_c = eos_density(Pc, Tc, S(-1), ph_c);
    if (!magrathea_finite(rho_c)) return;
    const S M1 = aad::min(S(1E14), S(0.9) * Mc * S(ME));
    const S r1 = aad::cbrt(S(3) * M1 / (S(4 * pi) * rho_c));
    const S P1 = Pc - S(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / S(3.);
    // EOS::density(Pc, Tc, rho_c, P1, T1): one adiabatic step with dT/dP from dTdP_S
    S rho_g = rho_c;
    if (rho_g < S(0.01) || !magrathea_finite(rho_g)) {
        rho_g = S(mmol / V0) + P1 / S(1E13);
    }
    const S Pc_GPa = Pc / S(1E10);
    const S rho_s = eos_density(Pc_GPa * S(1E10), Tc, rho_g, ph_c);
    const S Vc = S(mmol) / rho_s;
    const S gam = S(gammainf) + S(gamma0 - gammainf) * aad::pow(Vc / S(V0), S(beta));
    const S dTdV = -gam * Tc / Vc;
    const S dTdP = -Vc * dTdV / (rho_s * eos_dP(rho_s, Tc, ph_c, 0));
    const S T1 = Tc + dTdP * (P1 / S(1E10) - Pc / S(1E10));
    const S rho1 = eos_density(P1, T1, rho_s, ph_c);
    if (!magrathea_finite(rho1) || !magrathea_finite(T1)) return;
    // ---- inside-out: core, then the mantle and the water while the fitting mass lies further out ----
    S out[4];
    aad::scalar_t<S> ctl[4];   // integrate_layer's non-differentiated outputs: last step, previous grid point
    const S yi[3] = {r1, P1, T1};
    const int ph_i0 = magrathea_find_phase(0, P1, T1);
    if (ph_i0 < 0) return;
    const S rs_i0 = eos_density(P1, T1, S(-1), ph_i0);
    integrate_layer(M1, yi, S(0.25) * M1, rs_i0, aad::min(Mfit, Mc * S(ME)), Mtot, P0, ode_tol, 1, 0, ph_i0, out, ctl);
    S mi = out[0];
    S Ri = out[1];
    S Pi = out[2];
    S Ti = out[3];
    S Mprev = S(ctl[1]);
    S Tprev = S(ctl[3]);
    if (!magrathea_finite(mi)) return;
    if (!(mi > S(1 - 1E-15) * Mfit || Pi <= P0) && !mantle_massless) {
        const S ym[3] = {Ri, Pi, Ti};
        const int ph_i1 = magrathea_find_phase(1, Pi, Ti);
        if (ph_i1 < 0) return;
        // MAGRATHEA starts this density at the temperature of the central ball, not at Ti
        const S rs_i1 = eos_density(Pi, T1, S(-1), ph_i1);
        const S h_i1 = aad::pow(Ri, S(4)) * Pi / (S(1000 * G) * mi);
        integrate_layer(mi, ym, h_i1, rs_i1, aad::min(Mfit, (Mc + Mm) * S(ME)), Mtot, P0, ode_tol, 1, 1, ph_i1, out, ctl);
        mi = out[0];
        Ri = out[1];
        Pi = out[2];
        Ti = out[3];
        Mprev = S(ctl[1]);
        Tprev = S(ctl[3]);
        if (!magrathea_finite(mi)) return;
    }
    if (!(mi > S(1 - 1E-15) * Mfit || Pi <= P0) && !water_massless) {
        const S yw[3] = {Ri, Pi, Ti};
        const int ph_i2 = magrathea_find_phase(2, Pi, Ti);
        if (ph_i2 < 0) return;
        const S rs_i2 = eos_density(Pi, T1, S(-1), ph_i2);   // the central ball's temperature, as above
        const S h_i2 = aad::pow(Ri, S(4)) * Pi / (S(1000 * G) * mi);
        integrate_layer(mi, yw, h_i2, rs_i2, aad::min(Mfit, (Mc + Mm + Mw) * S(ME)), Mtot, P0, ode_tol, 1, 2, ph_i2, out, ctl);
        mi = out[0];
        Ri = out[1];
        Pi = out[2];
        Ti = out[3];
        Mprev = S(ctl[1]);
        Tprev = S(ctl[3]);
        if (!magrathea_finite(mi)) return;
    }
    if (mi < S(0.999) * Mfit && Pi <= P0) {
        // pressure reached P0 before the fitting mass: extrapolate to it
        const S Mlast = mi;
        const S rlast = Ri;
        Ri = Ri * aad::cbrt(Mfit / Mlast);
        Pi = Pi - (Mfit - Mlast) * S(G) * Mlast / (S(4 * pi) * aad::pow(rlast, S(4)));
        Ti = (Tprev * (Mlast - Mfit) + Ti * (Mfit - Mprev)) / (Mlast - Mprev);
    }
    // ---- outside-in: from the surface through the water, the mantle and the core to the fitting mass ----
    int lay_s = 2;   // the outermost massive layer
    if (water_massless) lay_s = mantle_massless ? 0 : 1;
    const int ph_s = magrathea_find_phase(lay_s, P0, Tsurf);
    if (ph_s < 0) return;
    const S rho_surf = eos_density(P0, Tsurf, S(-1), ph_s);
    if (!magrathea_finite(rho_surf)) return;
    S mo = Mtot - Mtot;
    S Ro = Rp;
    S Po = P0;
    S To = Tsurf;
    S ho = P0 * aad::pow(Rp, S(4)) / (S(1000 * G) * Mtot);
    S Mnext = S(0);
    S Pnext = S(0);
    S Tnext = S(0);
    bool done_o = false;
    if (!water_massless) {
        const S yw[3] = {Ro, Po, To};
        const int ph_o2 = magrathea_find_phase(2, Po, To);
        if (ph_o2 < 0) return;
        const S rs_o2 = eos_density(Po, To, S(-1), ph_o2);
        integrate_layer(mo, yw, ho, rs_o2, aad::min(Mtot - Mfit, Mw * S(ME)), Mtot, S(P_max), ode_tol, -1, 2, ph_o2, out, ctl);
        mo = out[0];
        Ro = out[1];
        Po = out[2];
        To = out[3];
        Mnext = S(ctl[1]);
        Pnext = S(ctl[2]);
        Tnext = S(ctl[3]);
        if (!magrathea_finite(mo)) return;
        done_o = mo > S(1 - 1E-15) * (Mtot - Mfit) || Po >= S(P_max);
        if (!done_o) {
            ho = aad::pow(Ro, S(4)) * Po / (S(1000 * G) * (Mtot - mo));
        }
    }
    if (!done_o && !mantle_massless) {
        const S ym[3] = {Ro, Po, To};
        const int ph_o1 = magrathea_find_phase(1, Po, To);
        if (ph_o1 < 0) return;
        const S rs_o1 = eos_density(Po, To, S(-1), ph_o1);
        integrate_layer(mo, ym, ho, rs_o1, aad::min(Mtot - Mfit, (Mm + Mw) * S(ME)), Mtot, S(P_max), ode_tol, -1, 1, ph_o1, out, ctl);
        mo = out[0];
        Ro = out[1];
        Po = out[2];
        To = out[3];
        Mnext = S(ctl[1]);
        Pnext = S(ctl[2]);
        Tnext = S(ctl[3]);
        if (!magrathea_finite(mo)) return;
        done_o = mo > S(1 - 1E-15) * (Mtot - Mfit) || Po >= S(P_max);
        if (!done_o) {
            ho = aad::pow(Ro, S(4)) * Po / (S(1000 * G) * (Mtot - mo));
        }
    }
    if (!done_o) {
        const S yc[3] = {Ro, Po, To};
        const int ph_o0 = magrathea_find_phase(0, Po, To);
        if (ph_o0 < 0) return;
        const S rs_o0 = eos_density(Po, To, S(-1), ph_o0);
        integrate_layer(mo, yc, ho, rs_o0, aad::min(Mtot - Mfit, Mtot), Mtot, S(P_max), ode_tol, -1, 0, ph_o0, out, ctl);
        mo = out[0];
        Ro = out[1];
        Po = out[2];
        To = out[3];
        Mnext = S(ctl[1]);
        Pnext = S(ctl[2]);
        Tnext = S(ctl[3]);
        if (!magrathea_finite(mo)) return;
    }
    if (mo < S(0.999) * (Mtot - Mfit) && Po > S(9E14)) {
        // radius reached 0 before the fitting mass: extrapolate to it
        const S Mlast = Mtot - mo;   // enclosed mass of the last grid point, as MAGRATHEA stores it
        Ro = aad::cbrt(aad::pow(Ro, S(3)) - S(3) * (Mtot - mo - Mfit) / S(4 * pi));
        Po = (Pnext * (Mlast - Mfit) + Po * (Mfit - Mnext)) / (Mlast - Mnext);
        To = (Tnext * (Mlast - Mfit) + To * (Mfit - Mnext)) / (Mlast - Mnext);
    }
    F[0] = (Ri - Ro) / (Ri + Ro);
    F[1] = (Pi - Po) / (Pi + Po);
    F[2] = (Ti - To) / (Ti + To);
}
// AAD-FORWARD-END shot_residual
