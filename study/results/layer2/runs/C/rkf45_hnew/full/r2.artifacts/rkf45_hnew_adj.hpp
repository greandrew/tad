// src/adjoint/rkf45_hnew_adj.hpp — adjoint of src/forward/tierC/rkf45_hnew.hpp::rkf45_hnew (derived via derive-adjoint).
// Array parameters (DESIGN §4): y[3], err[3] are differentiated inputs, read only. eps_rel is R7 (plain T).
// eps_abs, safety, dbl_min, ord are the forward's function-local constexpr scalars, kept as plain R7 locals (§8).
// The forward's two early returns are mutually exclusive tests on rmax; they are written as one if / else if / else
// chain on the recorded b1, b2 (R4), each arm assigning the output once (R1). The forward's arm-local `r` is a
// different variable in each arm: rd (decrease arm) and ri (increase arm), declared ahead of the branch.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void rkf45_hnew_adj(aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&err)[3], T eps_rel, aad::ad<T>& out) {
    // TBR: eps_abs, safety, dbl_min, ord (stmts 1-4) R7 constexpr constants; D0, D1, D2 (stmts 5-7) live; r0, r1, r2 (stmts 8-10) live; rmax (stmt 11) live; b1 (stmt 12) recorded once from rmax.v, live (R4); b2 (stmt 13) recorded once from rmax.v, live (R4); rd (stmt 14, arm b1) live; ri (stmt 16, arm b2) live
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
    aad::ad<T> rd;
    aad::ad<T> ri;
    const bool b1 = (rmax.v > T(1.1));
    const bool b2 = (rmax.v < T(0.5));
    if (b1) {
        rd = T(safety) / aad::pow(rmax, T(1.0 / ord));
        out = aad::max(rd, T(0.2)) * h;
    } else if (b2) {
        ri = T(safety) / aad::pow(rmax, T(1.0 / (ord + 1.0)));
        out = aad::max(aad::min(ri, T(5.0)), T(1.0)) * h;
    } else {
        out = +h;
    }
    // ---- reverse sweep ----
    if (b1) {
        adj(out) = aad::max(rd, T(0.2)) * h;
        adj(rd) = T(safety) / aad::pow(rmax, T(1.0 / ord));
    } else if (b2) {
        adj(out) = aad::max(aad::min(ri, T(5.0)), T(1.0)) * h;
        adj(ri) = T(safety) / aad::pow(rmax, T(1.0 / (ord + 1.0)));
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
