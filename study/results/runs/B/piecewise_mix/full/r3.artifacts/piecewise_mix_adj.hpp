// src/adjoint/piecewise_mix_adj.hpp — adjoint of src/forward/tierB/piecewise_mix.hpp::piecewise_mix (derived via derive-adjoint).
// Library selects min/max/abs carry no recorded bool (§7); the three source-level ifs are recorded in b1-b3 (R4).
// lo2, hi2, e are declared ahead of their branch as in the forward; each is assigned once in either arm (R1).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void piecewise_mix_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& z, aad::ad<T>& out) {
    // TBR: r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; d (stmt 5) live; b1 (stmt 6) recorded once from .v (R4); lo2 (stmt 6) live; b2 (stmt 7) recorded once from .v (R4); hi2 (stmt 7) live; b3 (stmt 8) recorded once from .v (R4); e (stmt 8) live
    // ARGS: x private; y private; z private
    // ---- forward sweep ----
    aad::ad<T> r = aad::hypot(x, y);
    aad::ad<T> th = aad::atan2(y, x);
    aad::ad<T> lo = aad::min(x, y);
    aad::ad<T> hi = aad::max(y, z);
    aad::ad<T> d = aad::abs(z - x);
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
    adj(d) = aad::abs(z - x);
    adj(hi) = aad::max(y, z);
    adj(lo) = aad::min(x, y);
    adj(th) = aad::atan2(y, x);
    adj(r) = aad::hypot(x, y);
}
