// src/adjoint/hydro_rhs_adj.hpp — adjoint of src/forward/tierC/hydro_rhs.hpp::hydro_rhs (derived via derive-adjoint).
// x, y[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same positions.
// dydx[0..2] are pure output slots (§4 array parameters: each written once, never read); the returned density is the
// trailing output out. The forward's local rho is the SSA local rho, returned through the value copy out = +rho (R8).
// The branch dir > 0 is recorded once in b0 (R4). Composite calls (§4): eos_density and eos_dTdm on values in the forward
// sweep, eos_density_adj and eos_dTdm_adj at the mirrored positions. In the dir <= 0 arm the argument Mtot - x of
// eos_dTdm is the SSA local xm (g_adj needs an ad<T> lvalue) and the call's value is the SSA local dT, negated into
// dydx[2]; in the dir > 0 arm eos_dTdm writes dydx[2] directly.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

template <class T>
AAD_HD void hydro_rhs_adj(aad::ad<T>& x, aad::ad<T> (&y)[3], aad::ad<T>& Mtot, aad::ad<T>& rho_guess, int dir, int phase,
                          aad::ad<T> (&dydx)[3], aad::ad<T>& out) {
    // TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; rho (stmt 3) live; b0 (stmt 4) recorded once (R4); xm (stmt 10) live; dT (stmt 11) live
    // ARGS: x private; y private; Mtot private; rho_guess private; dydx private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    aad::ad<T> rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase);
    const bool b0 = (dir > 0);
    aad::ad<T> xm;
    aad::ad<T> dT;
    if (b0) {
        dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase);
    } else {
        dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        xm = Mtot - x;
        dT = eos_dTdm(xm.v, y[0].v, rho.v, y[2].v, phase);
        dydx[2] = -dT;
    }
    out = +rho;
    // ---- reverse sweep ----
    adj(out) = +rho;
    if (b0) {
        eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2]);
        adj(dydx[1]) = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    } else {
        adj(dydx[2]) = -dT;
        eos_dTdm_adj(xm, y[0], rho, y[2], phase, dT);
        adj(xm) = Mtot - x;
        adj(dydx[1]) = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    }
    eos_density_adj(y[1], y[2], rho_guess, phase, rho);
}
