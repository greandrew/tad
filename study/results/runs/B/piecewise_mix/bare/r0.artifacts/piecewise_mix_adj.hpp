// src/adjoint/piecewise_mix_adj.hpp — adjoint of src/forward/tierB/piecewise_mix.hpp::piecewise_mix (derived via derive-adjoint).
// min, max, abs are library selects (tie conventions live in the op table, no recorded bool); the three
// source-level branches record their predicate once from the forward values (R4) and the reverse sweep takes
// the same arm. lo2, hi2, e are declared ahead of their branch as in the forward; each is assigned once in
// either arm (R1). A bare ad<T> right-hand side is written +x (R8).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void piecewise_mix_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& z, aad::ad<T>& out) {
    // TBR: r, th, lo, hi, d (stmts 1-5) live; b1 (stmt 6) recorded once from x.v, y.v, live (R4); lo2 (stmt 7, either arm) live; b2 (stmt 8) recorded once from y.v, z.v, live (R4); hi2 (stmt 9, either arm) live; b3 (stmt 10) recorded once from d.v, r.v, live (R4); e (stmt 11, either arm) live
    // ARGS: x private; y private; z private
    // ---- forward sweep ----
    aad::ad<T> r  = aad::hypot(x, y);
    aad::ad<T> th = aad::atan2(y, x);
    aad::ad<T> lo = aad::min(x, y);
    aad::ad<T> hi = aad::max(y, z);
    aad::ad<T> d  = aad::abs(z - x);
    aad::ad<T> lo2;
    const bool b1 = (x.v <= y.v);
    if (b1) {
        lo2 = +x;
    } else {
        lo2 = +y;
    }
    aad::ad<T> hi2;
    const bool b2 = (y.v >= z.v);
    if (b2) {
        hi2 = +y;
    } else {
        hi2 = +z;
    }
    aad::ad<T> e;
    const bool b3 = (d.v >= r.v);
    if (b3) {
        e = d - r;
    } else {
        e = T(0);
    }
    out = r * lo + th * hi2 + d * lo2 + hi * e;
    // ---- reverse sweep ----
    adj(out) = r * lo + th * hi2 + d * lo2 + hi * e;
    if (b3) {
        adj(e) = d - r;
    } else {
        adj(e) = T(0);
    }
    if (b2) {
        adj(hi2) = +y;
    } else {
        adj(hi2) = +z;
    }
    if (b1) {
        adj(lo2) = +x;
    } else {
        adj(lo2) = +y;
    }
    adj(d)  = aad::abs(z - x);
    adj(hi) = aad::max(y, z);
    adj(lo) = aad::min(x, y);
    adj(th) = aad::atan2(y, x);
    adj(r)  = aad::hypot(x, y);
}
