// src/adjoint/f_example_adj.hpp — adjoint of src/forward/f_example.hpp::f_example (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void f_example_adj(aad::ad<T>& x1, aad::ad<T>& x2, aad::ad<T>& y) {
    // TBR: t (stmt 1) live; x1, x2 inputs never assigned, live
    // ARGS: x1 private; x2 private
    // ---- forward sweep ----
    aad::ad<T> t = x1 * x2;
    y = aad::sin(t) + x1;
    // ---- reverse sweep ----
    adj(y) = aad::sin(t) + x1;
    adj(t) = x1 * x2;
}
