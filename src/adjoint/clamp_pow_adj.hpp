// src/adjoint/clamp_pow_adj.hpp — adjoint of src/forward/clamp_pow.hpp::clamp_pow (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void clamp_pow_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: m (stmt 1) live; x, y inputs never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> m = aad::max(x, y);
    out = aad::pow(m, T(1.5)) + aad::pow(x, y);
    // ---- reverse sweep ----
    adj(out) = aad::pow(m, T(1.5)) + aad::pow(x, y);
    adj(m) = aad::max(x, y);
}
