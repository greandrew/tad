// src/adjoint/lambert_w_adj.hpp — adjoint of src/forward/lambert_w.hpp::lambert_w (derived via derive-adjoint).
#pragma once
#include <aad/aad.hpp>

template <int NMAX, class T>
AAD_HD void lambert_w_adj(aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: w[i], ew[i], dw[i] stored per iteration, n recorded (R5)
    // ARGS: y private
    // ---- forward sweep ----
    aad::ad<T> w[NMAX + 1];
    aad::ad<T> ew[NMAX];
    aad::ad<T> dw[NMAX];
    w[0] = aad::log1p(y);
    int n = NMAX;
    for (int i = 0; i < NMAX; ++i) {
        ew[i] = aad::exp(w[i]);
        dw[i] = (w[i] * ew[i] - y) / (ew[i] * (w[i] + T(1)));
        w[i + 1] = w[i] - dw[i];
        if (aad::abs(dw[i].v) < T(1e-13)) { n = i + 1; break; }
    }
    out = +w[n];
    // ---- reverse sweep ----
    adj(out) = +w[n];
    for (int i = n - 1; i >= 0; --i) {
        adj(w[i + 1]) = w[i] - dw[i];
        adj(dw[i]) = (w[i] * ew[i] - y) / (ew[i] * (w[i] + T(1)));
        adj(ew[i]) = aad::exp(w[i]);
    }
    adj(w[0]) = aad::log1p(y);
}
