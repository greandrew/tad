#pragma once
/// @file
/// @brief Tier C: right-hand side of MAGRATHEA's structure equations in mass coordinates (port of
/// `derivs_m3`, inside-out, and `derivs_m2`, outside-in). Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/hydro.cpp. Copyright (c) 2022
// Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"

/// @brief Derivatives of radius, pressure and temperature with respect to the mass coordinate @p x,
/// and the density used, for phase @p phase.
///
/// With @f$\rho@f$ = `eos_density(P, T, rho_guess, phase)`:
/// - inside-out (@p dir = +1, `derivs_m3`; @p x is the enclosed mass m):
///   @f$dr/dm = 1/(4\pi r^2\rho)@f$, @f$dP/dm = -Gm/(4\pi r^4)@f$, @f$dT/dm@f$ = `eos_dTdm(m, r, ρ, T)`;
/// - outside-in (@p dir = −1, `derivs_m2`; @p x = M_tot − m, the mass above the point):
///   the three derivatives with respect to @p x, @f$-1/(4\pi r^2\rho)@f$, @f$G(M_{\rm tot} - x)/(4\pi r^4)@f$,
///   and @f$-@f$`eos_dTdm(M_tot − x, r, ρ, T)`.
///
/// MAGRATHEA's right-hand side keeps the density it found as the Newton start of its next call; here
/// the caller passes it back in as @p rho_guess and receives the new density as the return value.
/// A failed density (NaN) propagates into @p dydx; MAGRATHEA reports it as a failed step, and the
/// callers test the outputs for finiteness. The planet model is not isothermal: dT/dx is
/// `eos_dTdm`'s, which is 0 for the ice phases without a thermal model (MAGRATHEA's right-hand sides
/// set dT/dx = 0 for them; here the outside-in value is −0) and the thermal-expansion gradient for Ice VI
/// and VII. G = 6.67384·10⁻⁸ and
/// π = 3.14159265359 are MAGRATHEA's constants.
/// Device use: one thread per point, all arguments private, constants uniform. The adjoint is
/// `hydro_rhs_adj` (DESIGN.md §4: @p dydx is an array of output slots, the density the trailing output).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param x mass coordinate in g: enclosed mass (@p dir = +1) or M_tot minus enclosed mass (@p dir = −1) (differentiated)
/// @param y state (r in cm, P in microbar, T in K) (differentiated)
/// @param Mtot total planet mass in g, used by @p dir = −1 (differentiated)
/// @param rho_guess Newton start for the density, g/cm³ (differentiated; see `eos_density`)
/// @param dir +1 inside-out, −1 outside-in (not differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @param[out] dydx dr/dx, dP/dx, dT/dx
/// @return the density in g/cm³ (NaN if the inversion failed)
// AAD-FORWARD-BEGIN hydro_rhs
template <class S>
AAD_HD S hydro_rhs(S x, const S (&y)[3], S Mtot, S rho_guess, int dir, int phase, S (&dydx)[3]) {
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    const S rho = eos_density(y[1], y[2], rho_guess, phase);
    if (dir > 0) {
        // derivs_m3: inside-out against the enclosed mass
        dydx[0] = S(1) / (S(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = S(-G) * x / (S(4 * pi) * aad::pow(y[0], S(4)));
        dydx[2] = eos_dTdm(x, y[0], rho, y[2], phase);
    } else {
        // derivs_m2: outside-in against Mtot minus the enclosed mass
        dydx[0] = S(-1) / (S(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = S(G) * (Mtot - x) / (S(4 * pi) * aad::pow(y[0], S(4)));
        dydx[2] = -eos_dTdm(Mtot - x, y[0], rho, y[2], phase);
    }
    return rho;
}
// AAD-FORWARD-END hydro_rhs
