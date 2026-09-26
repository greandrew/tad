// src/adjoint/llsq_term_adj.hpp — adjoint of src/forward/gradbench/llsq_term.hpp::llsq_term (derived via derive-adjoint).
// x[0..M-1] is an array input (DESIGN §4 array parameters), t is data (R7, plain T), the return value is the trailing out.
#pragma once
#include <aad/aad.hpp>

template <int M, class T>
AAD_HD void llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out) {
    // TBR: b1, b2 (stmts 1-2) recorded once from t, forward only (R4, R7); s (stmt 3) plain T, live (R7); r[j] stored per iteration (R5); p[j] plain T stored per iteration (R5, R7)
    // ARGS: x uniform
    // ---- forward sweep ----
    const bool b1 = (t > T(0));
    const bool b2 = (t < T(0));
    T s;
    if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }
    aad::ad<T> r[M + 1];
    T p[M + 1];
    r[0] = s;
    p[0] = T(1);
    for (int j = 0; j < M; ++j) {
        r[j + 1] = r[j] - x[j] * p[j];
        p[j + 1] = p[j] * t;
    }
    out = T(0.5) * r[M] * r[M];
    // ---- reverse sweep ----
    adj(out) = T(0.5) * r[M] * r[M];
    for (int j = M - 1; j >= 0; --j) {
        adj(r[j + 1]) = r[j] - x[j] * p[j];
    }
    adj(r[0]) = s;
}
