// src/adjoint/hydro_rhs_adj.hpp — adjoint of src/forward/tierC/hydro_rhs.hpp::hydro_rhs (derived via derive-adjoint).
// x, y[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same positions.
// Array parameters (DESIGN §4): y[0..2] are inputs, dydx[0..2] pure output slots, each written once and never read;
// the returned density is the trailing output out. The branch dir > 0 is recorded once in b1 (R4). The density is the
// SSA local rho (composite call: eos_density on values in the forward sweep, eos_density_adj at the mirrored position),
// returned as out = +rho (R8). In the dir > 0 arm eos_dTdm's result is the output slot dydx[2] itself (composite call);
// in the other arm its mass argument Mtot - x is the SSA local m and its result the SSA local dTdm, negated into dydx[2].
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

template <class T>
AAD_HD void hydro_rhs_adj(aad::ad<T>& x, aad::ad<T> (&y)[3], aad::ad<T>& Mtot, aad::ad<T>& rho_guess, int dir, int phase,
                          aad::ad<T> (&dydx)[3], aad::ad<T>& out) {
    // TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; rho (stmt 3) live; b1 (stmt 4) recorded once (R4); dydx[k] (stmts 5-7, 8-9, 12) pure output slots, written once and never read (§4 array parameters), no snapshot; m (stmt 10) live; dTdm (stmt 11) live
    // ARGS: x private; y private; Mtot private; rho_guess private; dydx private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    aad::ad<T> rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase);
    const bool b1 = (dir > 0);
    aad::ad<T> m;
    aad::ad<T> dTdm;
    if (b1) {
        dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase);
    } else {
        dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        m = Mtot - x;
        dTdm = eos_dTdm(m.v, y[0].v, rho.v, y[2].v, phase);
        dydx[2] = -dTdm;
    }
    out = +rho;
    // ---- reverse sweep ----
    adj(out) = +rho;
    if (b1) {
        eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2]);
        adj(dydx[1]) = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    } else {
        adj(dydx[2]) = -dTdm;
        eos_dTdm_adj(m, y[0], rho, y[2], phase, dTdm);
        adj(m) = Mtot - x;
        adj(dydx[1]) = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    }
    eos_density_adj(y[1], y[2], rho_guess, phase, rho);
}
