// src/adjoint/llsq_term_adj.hpp — adjoint of src/forward/gradbench/llsq_term.hpp::llsq_term (derived via derive-adjoint).
// x[0..M-1] is a pure input array (DESIGN §4 array parameters); t is data (R7), so s = sign(t) and p[j] = t^j are plain T.
#pragma once
#include <aad/aad.hpp>

template <int M, class T>
AAD_HD void llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out) {
    // TBR: b1 (stmt 1) forward only; b2 (stmt 2) forward only; s (stmt 3) live; p[j] stored per iteration (R5); r[j] stored per iteration (R5)
    // ARGS: x uniform
    // ---- forward sweep ----
    const bool b1 = (t > T(0));
    const bool b2 = (t < T(0));
    T s;
    if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }
    aad::ad<T> r[M];
    T p[M];
    p[0] = T(1);
    r[0] = s - x[0] * p[0];
    for (int j = 1; j < M; ++j) {
        p[j] = p[j - 1] * t;
        r[j] = r[j - 1] - x[j] * p[j];
    }
    out = T(0.5) * r[M - 1] * r[M - 1];
    // ---- reverse sweep ----
    adj(out) = T(0.5) * r[M - 1] * r[M - 1];
    for (int j = M - 1; j >= 1; --j) {
        adj(r[j]) = r[j - 1] - x[j] * p[j];
    }
    adj(r[0]) = s - x[0] * p[0];
}
