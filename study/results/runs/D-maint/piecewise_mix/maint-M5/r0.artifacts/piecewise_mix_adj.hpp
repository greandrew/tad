// src/adjoint/piecewise_mix_adj.hpp — adjoint of src/forward/tierB/piecewise_mix.hpp::piecewise_mix (derived via derive-adjoint).
// The branch-assigned locals lo2, hi2, e are declared ahead of their branch, as in the forward source.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void piecewise_mix_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& z, aad::ad<T>& out) {
    // TBR: r[0] (stmt 1) live; r[i + 1] (stmt 2) stored per iteration, fixed trip count 3 (R5); th (stmt 3) live; lo (stmt 4) live; hi (stmt 5) live; d (stmt 6) live; b1 (stmt 7) recorded once from x.v, y.v, live (R4); lo2 (stmt 8) live; b2 (stmt 9) recorded once from y.v, z.v, live (R4); hi2 (stmt 10) live; b3 (stmt 11) recorded once from d.v, r[3].v, live (R4); e (stmt 12) live
    // ARGS: x private; y private; z private
    // ---- forward sweep ----
    aad::ad<T> r[3 + 1];
    r[0] = aad::hypot(x, y);
    for (int i = 0; i < 3; ++i) { r[i + 1] = T(0.5) * (r[i] + (x * x + y * y + T(1)) / r[i]); }
    aad::ad<T> th = aad::atan2(y, x);
    aad::ad<T> lo = aad::min(x, y);
    aad::ad<T> hi = aad::max(y, z);
    aad::ad<T> d  = aad::abs(z - x);
    aad::ad<T> lo2;
    const bool b1 = (x.v <= y.v);
    if (b1) { lo2 = +x; } else { lo2 = +y; }
    aad::ad<T> hi2;
    const bool b2 = (y.v >= z.v);
    if (b2) { hi2 = +y; } else { hi2 = +z; }
    aad::ad<T> e;
    const bool b3 = (d.v >= r[3].v);
    if (b3) { e = d - r[3]; } else { e = T(0); }
    out = r[3] * lo + th * hi2 + d * lo2 + hi * e;
    // ---- reverse sweep ----
    adj(out) = r[3] * lo + th * hi2 + d * lo2 + hi * e;
    if (b3) { adj(e) = d - r[3]; } else { adj(e) = T(0); }
    if (b2) { adj(hi2) = +y; } else { adj(hi2) = +z; }
    if (b1) { adj(lo2) = +x; } else { adj(lo2) = +y; }
    adj(d)  = aad::abs(z - x);
    adj(hi) = aad::max(y, z);
    adj(lo) = aad::min(x, y);
    adj(th) = aad::atan2(y, x);
    for (int i = 3 - 1; i >= 0; --i) { adj(r[i + 1]) = T(0.5) * (r[i] + (x * x + y * y + T(1)) / r[i]); }
    adj(r[0]) = aad::hypot(x, y);
}
