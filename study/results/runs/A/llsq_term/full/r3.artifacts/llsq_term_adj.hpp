// src/adjoint/llsq_term_adj.hpp — adjoint of src/forward/gradbench/llsq_term.hpp::llsq_term (derived via derive-adjoint).
// t is data (R7): it keeps its plain type T, and so do the locals computed from t alone (b1, b2, s, p[j]);
// their statements are forward-only (no adjoint to mirror), like recorded bools.
// x is a const input array (DESIGN §4 array parameters): M input slots, read only.
#pragma once
#include <aad/aad.hpp>

template <int M, class T>
AAD_HD void llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out) {
    // TBR: b1 (stmt 1) recorded once from t, used only in the forward sweep (R4, R7); b2 (stmt 2) recorded once from t, used only in the forward sweep (R4, R7); s (stmt 3) plain T, live, constant leaf of stmt 4 whose partial is never evaluated (R7); r[j] stored per iteration (R5); p[j] plain T stored per iteration, read by the partial of stmt 6a w.r.t. x[j] (R5, R7)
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
