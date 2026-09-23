// src/adjoint/chain_adj.hpp — adjoint of src/forward/chain.hpp::chain (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void chain_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: t0 (stmt 1) live; t1 (stmt 2) live; out (stmt 3) needs t1, y — t1 local assigned once, x, y inputs never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> t0 = x * y;
    aad::ad<T> t1 = t0 + x;
    out = t1 / y;
    // ---- reverse sweep ----
    adj(out) = t1 / y;
    adj(t1) = t0 + x;
    adj(t0) = x * y;
}
