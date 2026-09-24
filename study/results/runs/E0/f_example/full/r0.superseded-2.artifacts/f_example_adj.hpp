// src/adjoint/f_example_adj.hpp — adjoint of src/forward/f_example.hpp::f_example (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void f_example_adj(aad::ad<T>& x1, aad::ad<T>& x2, aad::ad<T>& out) {
    // TBR: t (stmt 1) live
    // ARGS: x1 private; x2 private
    // ---- forward sweep ----
    aad::ad<T> t = x1 * x2;
    out = aad::sin(t) + x1;
    // ---- reverse sweep ----
    adj(out) = aad::sin(t) + x1;
    adj(t) = x1 * x2;
}
