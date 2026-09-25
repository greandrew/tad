// src/adjoint/llsq_term_adj.hpp — adjoint of src/forward/gradbench/llsq_term.hpp::llsq_term (derived via derive-adjoint).
// Array parameter (DESIGN §4): x[0..M-1] are pure inputs. t is data (R7): a plain T in its forward position, so the
// sign s and the powers p[j] = t^j are non-differentiated plain-T locals that appear in the forward sweep only.
// The first loop iteration is peeled so the constant s enters only inside an expression (R7); r[j] is the residual
// after j+1 terms.
#pragma once
#include <aad/aad.hpp>

template <int M, class T>
AAD_HD void llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out) {
    // TBR: b1, b2 (stmts 1-2) forward only (R4, no ad statement in the arms); s (stmt 3) plain T constant; p[j] plain T stored per iteration (R5); r[j] stored per iteration (R5)
    // ARGS: x uniform
    // ---- forward sweep ----
    const bool b1 = (t > T(0));
    const bool b2 = (t < T(0));
    T s;
    if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }
    T p[M];
    aad::ad<T> r[M];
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
