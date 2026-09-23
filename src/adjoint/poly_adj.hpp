// src/adjoint/poly_adj.hpp — adjoint of src/forward/poly.hpp::poly (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void poly_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: out (stmt 1) needs x, y — inputs, never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    out = x * x * y + T(2) * x - y * y * y;
    // ---- reverse sweep ----
    adj(out) = x * x * y + T(2) * x - y * y * y;
}
