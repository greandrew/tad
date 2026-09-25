// src/adjoint/gmm_log_wishart_adj.hpp — adjoint of src/forward/gradbench/gmm_log_wishart.hpp::gmm_log_wishart (derived via derive-adjoint).
// Array parameters (DESIGN §4): q[K*D] and l[K*L] are pure inputs, never assigned; only row k is read.
// k, gamma, m are R7 constants (gamma documented "not differentiated" in the forward) and keep their forward types.
// The frob accumulator runs through both source loops: one per-iteration array fr[D + L + 1] (R5).
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_log_wishart_adj(int k, aad::ad<T> (&q)[K * D], aad::ad<T> (&l)[K * (D * (D - 1) / 2)], T gamma, int m,
                                aad::ad<T>& out) {
    // TBR: L (stmt 1) R7 constexpr int; fr[i] stored per iteration across both loops (R5); sq[j] stored per iteration (R5); e[j] stored per iteration (R5); n (stmt 8) R7 int, live
    // ARGS: q private; l private
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> fr[D + L + 1];
    aad::ad<T> sq[D + 1];
    aad::ad<T> e[D];
    fr[0] = T(0);
    sq[0] = T(0);
    for (int j = 0; j < D; ++j) {
        e[j]      = aad::exp(q[k * D + j]);
        fr[j + 1] = fr[j] + e[j] * e[j];
        sq[j + 1] = sq[j] + q[k * D + j];
    }
    for (int t = 0; t < L; ++t) {
        fr[D + t + 1] = fr[D + t] + l[k * L + t] * l[k * L + t];
    }
    const int n = D + m + 1;
    out = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * fr[D + L] + T(m) * sq[D];
    // ---- reverse sweep ----
    adj(out) = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * fr[D + L] + T(m) * sq[D];
    for (int t = L - 1; t >= 0; --t) {
        adj(fr[D + t + 1]) = fr[D + t] + l[k * L + t] * l[k * L + t];
    }
    for (int j = D - 1; j >= 0; --j) {
        adj(sq[j + 1]) = sq[j] + q[k * D + j];
        adj(fr[j + 1]) = fr[j] + e[j] * e[j];
        adj(e[j])      = aad::exp(q[k * D + j]);
    }
    adj(sq[0]) = T(0);
    adj(fr[0]) = T(0);
}
