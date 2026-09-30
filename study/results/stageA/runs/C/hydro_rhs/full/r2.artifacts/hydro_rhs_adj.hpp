// src/adjoint/hydro_rhs_adj.hpp — adjoint of src/forward/tierC/hydro_rhs.hpp::hydro_rhs (derived via derive-adjoint).
// x, y[3], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same positions; dydx[3]
// is an array of pure output slots (written once, never read) and the returned density is the trailing output out.
// The source branch dir > 0 is recorded once in b0 (R4). eos_density and eos_dTdm are composite calls (§4): called on
// values in the forward sweep, their adjoints at the mirrored positions. In the dir > 0 arm the eos_dTdm result is the
// output slot dydx[2] itself; in the other arm the call argument Mtot - x is the SSA local mx and the result the local
// dTm, which the arm's dydx[2] statement negates. out = +rho is the value copy of the returned density (R8).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

template <class T>
AAD_HD void hydro_rhs_adj(aad::ad<T>& x, aad::ad<T> (&y)[3], aad::ad<T>& Mtot, aad::ad<T>& rho_guess, int dir, int phase,
                          aad::ad<T> (&dydx)[3], aad::ad<T>& out) {
    // TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; rho (stmt 3) live; b0 (stmt 4) recorded once from dir (R4); mx (stmt 10) live on the dir <= 0 arm; dTm (stmt 11) live on the dir <= 0 arm; dydx[0], dydx[1], dydx[2] pure output slots written once and never read (§4 array parameters), no snapshot
    // ARGS: x private; y private; Mtot private; rho_guess private; dydx private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    aad::ad<T> rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase);
    const bool b0 = (dir > 0);
    aad::ad<T> mx;
    aad::ad<T> dTm;
    if (b0) {
        dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase);
    } else {
        dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        mx = Mtot - x;
        dTm = eos_dTdm(mx.v, y[0].v, rho.v, y[2].v, phase);
        dydx[2] = -dTm;
    }
    out = +rho;
    // ---- reverse sweep ----
    adj(out) = +rho;
    if (b0) {
        eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2]);
        adj(dydx[1]) = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    } else {
        adj(dydx[2]) = -dTm;
        eos_dTdm_adj(mx, y[0], rho, y[2], phase, dTm);
        adj(mx) = Mtot - x;
        adj(dydx[1]) = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    }
    eos_density_adj(y[1], y[2], rho_guess, phase, rho);
}
