// src/adjoint/piecewise_mix_adj.hpp — adjoint of src/forward/tierB/piecewise_mix.hpp::piecewise_mix (derived via derive-adjoint).
// The branch-assigned locals d, lo2, hi2, e are declared ahead of their branch, as in the forward source.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void piecewise_mix_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& z, aad::ad<T>& out) {
    // TBR: r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; b1 (stmt 5) recorded once from z.v, y.v, live (R4); d (stmt 6) live; b2 (stmt 7) recorded once from x.v, y.v, live (R4); lo2 (stmt 8) live; b3 (stmt 9) recorded once from y.v, z.v, live (R4); hi2 (stmt 10) live; b4 (stmt 11) recorded once from d.v, r.v, live (R4); e (stmt 12) live
    // ARGS: x private; y private; z private
    // ---- forward sweep ----
    aad::ad<T> r  = aad::hypot(x, y);
    aad::ad<T> th = aad::atan2(y, x);
    aad::ad<T> lo = aad::min(x, y);
    aad::ad<T> hi = aad::max(y, z);
    aad::ad<T> d;
    const bool b1 = (z.v > y.v);
    if (b1) { d = aad::abs(z - x); } else { d = T(0.5) * aad::abs(z - x); }
    aad::ad<T> lo2;
    const bool b2 = (x.v <= y.v);
    if (b2) { lo2 = +x; } else { lo2 = +y; }
    aad::ad<T> hi2;
    const bool b3 = (y.v >= z.v);
    if (b3) { hi2 = +y; } else { hi2 = +z; }
    aad::ad<T> e;
    const bool b4 = (d.v >= r.v);
    if (b4) { e = d - r; } else { e = T(0); }
    out = r * lo + th * hi2 + d * lo2 + hi * e;
    // ---- reverse sweep ----
    adj(out) = r * lo + th * hi2 + d * lo2 + hi * e;
    if (b4) { adj(e) = d - r; } else { adj(e) = T(0); }
    if (b3) { adj(hi2) = +y; } else { adj(hi2) = +z; }
    if (b2) { adj(lo2) = +x; } else { adj(lo2) = +y; }
    if (b1) { adj(d) = aad::abs(z - x); } else { adj(d) = T(0.5) * aad::abs(z - x); }
    adj(hi) = aad::max(y, z);
    adj(lo) = aad::min(x, y);
    adj(th) = aad::atan2(y, x);
    adj(r)  = aad::hypot(x, y);
}
