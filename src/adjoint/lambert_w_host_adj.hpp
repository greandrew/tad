// src/adjoint/lambert_w_host_adj.hpp — adjoint of src/forward/lambert_w_host.hpp::lambert_w_host (derived via derive-adjoint).
#pragma once
#include <deque>
#include <aad/aad.hpp>

template <class T>
AAD_HOST void lambert_w_host_adj(aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: w[i], ew[i], dw[i] stored per iteration (std::deque), n recorded (R5)
    // ARGS: y private
    // ---- forward sweep ----
    std::deque<aad::ad<T>> w(1);
    std::deque<aad::ad<T>> ew;
    std::deque<aad::ad<T>> dw;
    w[0] = aad::log1p(y);
    int n = 0;
    for (int i = 0; ; ++i) {
        ew.emplace_back();  ew[i] = aad::exp(w[i]);
        dw.emplace_back();  dw[i] = (w[i] * ew[i] - y) / (ew[i] * (w[i] + T(1)));
        w.emplace_back();   w[i + 1] = w[i] - dw[i];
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
