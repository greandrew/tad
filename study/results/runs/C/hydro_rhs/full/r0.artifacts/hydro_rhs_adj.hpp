// src/adjoint/hydro_rhs_adj.hpp — adjoint of src/forward/tierC/hydro_rhs.hpp::hydro_rhs (derived via derive-adjoint).
// x, y[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same positions. y is a
// pure-input array (ad<T> (&)[3], never assigned); dydx is an array of three pure output slots (DESIGN §4), each written
// once on every path and never read; the returned density is the trailing output out. The density is the composite
// eos_density on values (SSA local rho, read by dydx[0], by eos_dTdm and by out) with eos_density_adj last in the reverse
// sweep, after every use of rho has pushed into rho.a. The dir > 0 test is recorded once in b1 (R4); both arms assign all
// three slots. Inside-out, eos_dTdm's result is the slot dydx[2] itself (composite call, §4). Outside-in, its mass
// argument Mtot - x is the SSA local menc and its result the local dTdm, negated into dydx[2]; dydx[1] keeps the
// forward's expression text (Mtot - x) verbatim. Both branch locals are declared ahead of the branch and assigned once in
// the else arm.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

template <class T>
AAD_HD void hydro_rhs_adj(aad::ad<T>& x, aad::ad<T> (&y)[3], aad::ad<T>& Mtot, aad::ad<T>& rho_guess, int dir, int phase,
                          aad::ad<T> (&dydx)[3], aad::ad<T>& out) {
    // TBR: rho (stmt 1) live; b1 (stmt 2) recorded once from dir, live (R4); menc (stmt 8) live on the !b1 arm; dTdm (stmt 9) live on the !b1 arm
    // ARGS: x private; y private; Mtot private; rho_guess private; dydx private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    aad::ad<T> rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase);
    const bool b1 = (dir > 0);
    aad::ad<T> menc;
    aad::ad<T> dTdm;
    if (b1) {
        dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)));
        dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase);
    } else {
        dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
        dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        menc = Mtot - x;
        dTdm = eos_dTdm(menc.v, y[0].v, rho.v, y[2].v, phase);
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
        eos_dTdm_adj(menc, y[0], rho, y[2], phase, dTdm);
        adj(menc) = Mtot - x;
        adj(dydx[1]) = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)));
        adj(dydx[0]) = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho);
    }
    eos_density_adj(y[1], y[2], rho_guess, phase, rho);
}
