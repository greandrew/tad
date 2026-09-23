// src/adjoint/attenuate_adj.hpp — adjoint of src/forward/attenuate.hpp::attenuate (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void attenuate_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: t (stmt 1) live; x, y inputs never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> t = aad::sqrt(x * x + y);
    out = aad::exp(-t) * aad::log(T(1) + t);
    // ---- reverse sweep ----
    adj(out) = aad::exp(-t) * aad::log(T(1) + t);
    adj(t) = aad::sqrt(x * x + y);
}
