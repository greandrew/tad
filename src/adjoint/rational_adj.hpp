// src/adjoint/rational_adj.hpp — adjoint of src/forward/rational.hpp::rational (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void rational_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: b1 (stmt 1) recorded once from x.v (R4); out (stmt 2) needs x, y — inputs, never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    const bool b1 = (x.v > T(0));
    if (b1) { out = (x * y + T(1)) / (x + T(2)); } else { out = (x - y) / (T(1) + y * y); }
    // ---- reverse sweep ----
    if (b1) { adj(out) = (x * y + T(1)) / (x + T(2)); } else { adj(out) = (x - y) / (T(1) + y * y); }
}
