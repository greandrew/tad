// src/adjoint/piecewise_mix_adj.hpp — adjoint of src/forward/tierB/piecewise_mix.hpp::piecewise_mix (derived via derive-adjoint).
// The branch-assigned locals lo2, hi2, e are declared ahead of their branch, as in the forward source.
// The ba_weight argument 0.5 z is the SSA local hz; ba_weight is called on its value in the forward sweep and
// ba_weight_adj at the mirrored position (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

template <class T>
AAD_HD void piecewise_mix_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& z, aad::ad<T>& out) {
    // TBR: r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; d (stmt 5) live; b1 (stmt 6) recorded once from x.v, y.v, live (R4); lo2 (stmt 7) live; b2 (stmt 8) recorded once from y.v, z.v, live (R4); hi2 (stmt 9) live; b3 (stmt 10) recorded once from d.v, r.v, live (R4); e (stmt 11) live; hz (stmt 12) live; wb (stmt 13) live
    // ARGS: x private; y private; z private
    // ---- forward sweep ----
    aad::ad<T> r  = aad::hypot(x, y);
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
    const bool b3 = (d.v >= r.v);
    if (b3) { e = d - r; } else { e = T(0); }
    aad::ad<T> hz = T(0.5) * z;
    aad::ad<T> wb = ba_weight(hz.v);
    out = r * lo + th * hi2 + d * lo2 + hi * e * wb;
    // ---- reverse sweep ----
    adj(out) = r * lo + th * hi2 + d * lo2 + hi * e * wb;
    ba_weight_adj(hz, wb);
    adj(hz) = T(0.5) * z;
    if (b3) { adj(e) = d - r; } else { adj(e) = T(0); }
    if (b2) { adj(hi2) = +y; } else { adj(hi2) = +z; }
    if (b1) { adj(lo2) = +x; } else { adj(lo2) = +y; }
    adj(d)  = aad::abs(z - x);
    adj(hi) = aad::max(y, z);
    adj(lo) = aad::min(x, y);
    adj(th) = aad::atan2(y, x);
    adj(r)  = aad::hypot(x, y);
}
