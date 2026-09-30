// src/adjoint/rkf45_hnew_adj.hpp — adjoint of src/forward/tierC/rkf45_hnew.hpp::rkf45_hnew (derived via derive-adjoint).
// The forward's early returns are the recorded branch chain b1, b2 (R4); every arm assigns out once. The two
// arm-local r are renamed rdec (decrease arm) and rinc (increase arm) and declared ahead of the chain (as
// piecewise_mix does) so both sweeps see them. Not differentiated (R7): eps_rel and the constexpr constants.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void rkf45_hnew_adj(aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&err)[3], T eps_rel, aad::ad<T>& out) {
    // TBR: eps_abs, safety, dbl_min, ord R7 constexpr constants; D0, D1, D2 (stmts 1-3) live; r0, r1, r2 (stmts 4-6) live; rmax (stmt 7) live; b1, b2 (stmts 8-9) recorded once from rmax.v, live (R4); rdec (stmt 10) live on the b1 arm; rinc (stmt 12) live on the b2 arm; no external state written, no snapshot
    // ARGS: h private; y private; err private
    // ---- forward sweep ----
    constexpr double eps_abs = 1e-15;
    constexpr double safety = 0.9;
    constexpr double dbl_min = 2.2250738585072014e-308;
    constexpr int ord = 5;
    aad::ad<T> D0 = eps_rel * aad::abs(y[0]) + T(eps_abs);
    aad::ad<T> D1 = eps_rel * aad::abs(y[1]) + T(eps_abs);
    aad::ad<T> D2 = eps_rel * aad::abs(y[2]) + T(eps_abs);
    aad::ad<T> r0 = aad::abs(err[0]) / aad::abs(D0);
    aad::ad<T> r1 = aad::abs(err[1]) / aad::abs(D1);
    aad::ad<T> r2 = aad::abs(err[2]) / aad::abs(D2);
    aad::ad<T> rmax = aad::max(aad::max(aad::max(T(dbl_min), r0), r1), r2);
    const bool b1 = (rmax.v > T(1.1));
    const bool b2 = (rmax.v < T(0.5));
    aad::ad<T> rdec;
    aad::ad<T> rinc;
    if (b1) {
        rdec = T(safety) / aad::pow(rmax, T(1.0 / ord));
        out = aad::max(rdec, T(0.2)) * h;
    } else if (b2) {
        rinc = T(safety) / aad::pow(rmax, T(1.0 / (ord + 1.0)));
        out = aad::max(aad::min(rinc, T(5.0)), T(1.0)) * h;
    } else {
        out = +h;
    }
    // ---- reverse sweep ----
    if (b1) {
        adj(out) = aad::max(rdec, T(0.2)) * h;
        adj(rdec) = T(safety) / aad::pow(rmax, T(1.0 / ord));
    } else if (b2) {
        adj(out) = aad::max(aad::min(rinc, T(5.0)), T(1.0)) * h;
        adj(rinc) = T(safety) / aad::pow(rmax, T(1.0 / (ord + 1.0)));
    } else {
        adj(out) = +h;
    }
    adj(rmax) = aad::max(aad::max(aad::max(T(dbl_min), r0), r1), r2);
    adj(r2) = aad::abs(err[2]) / aad::abs(D2);
    adj(r1) = aad::abs(err[1]) / aad::abs(D1);
    adj(r0) = aad::abs(err[0]) / aad::abs(D0);
    adj(D2) = eps_rel * aad::abs(y[2]) + T(eps_abs);
    adj(D1) = eps_rel * aad::abs(y[1]) + T(eps_abs);
    adj(D0) = eps_rel * aad::abs(y[0]) + T(eps_abs);
}
