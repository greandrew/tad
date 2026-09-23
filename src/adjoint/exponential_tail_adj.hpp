// src/adjoint/exponential_tail_adj.hpp — adjoint of src/forward/exponential_tail.hpp::exponential_tail (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void exponential_tail_adj(aad::ad<T>& u, aad::ad<T>& out) {
    // TBR: out (stmt 1) needs u — input, never assigned, live; no locals
    // ARGS: u private
    // ---- forward sweep ----
    out = (T(1) + u) / aad::exp(u);
    // ---- reverse sweep ----
    adj(out) = (T(1) + u) / aad::exp(u);
}
