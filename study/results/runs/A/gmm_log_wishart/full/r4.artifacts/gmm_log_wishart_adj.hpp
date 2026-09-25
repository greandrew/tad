// src/adjoint/gmm_log_wishart_adj.hpp — adjoint of src/forward/gradbench/gmm_log_wishart.hpp::gmm_log_wishart (derived via derive-adjoint).
// Array parameters (DESIGN §4): q[K*D] and l[K*L] are pure inputs; only row k is read, so only row k accumulates.
// k, gamma, m are R7 constants (gamma documented "not differentiated" in the forward, kept as plain T).
// frob is carried through both loops in one per-iteration array frob[D + L + 1] (R5).
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_log_wishart_adj(int k, aad::ad<T> (&q)[K * D], aad::ad<T> (&l)[K * (D * (D - 1) / 2)], T gamma, int m,
                                aad::ad<T>& out) {
    // TBR: frob[0] (stmt 1) live; sumq[0] (stmt 2) live; e[j] (stmt 3) stored per iteration (R5); frob[j + 1] (stmt 4) stored per iteration (R5); sumq[j + 1] (stmt 5) stored per iteration (R5); frob[D + t + 1] (stmt 6) stored per iteration (R5); n (stmt 7) R7 int, not differentiated
    // ARGS: q private; l private
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> frob[D + L + 1];
    aad::ad<T> sumq[D + 1];
    aad::ad<T> e[D];
    frob[0] = T(0);
    sumq[0] = T(0);
    for (int j = 0; j < D; ++j) {
        e[j]        = aad::exp(q[k * D + j]);
        frob[j + 1] = frob[j] + e[j] * e[j];
        sumq[j + 1] = sumq[j] + q[k * D + j];
    }
    for (int t = 0; t < L; ++t) {
        frob[D + t + 1] = frob[D + t] + l[k * L + t] * l[k * L + t];
    }
    const int n = D + m + 1;
    out = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * frob[D + L] + T(m) * sumq[D];
    // ---- reverse sweep ----
    adj(out) = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * frob[D + L] + T(m) * sumq[D];
    for (int t = L - 1; t >= 0; --t) {
        adj(frob[D + t + 1]) = frob[D + t] + l[k * L + t] * l[k * L + t];
    }
    for (int j = D - 1; j >= 0; --j) {
        adj(sumq[j + 1]) = sumq[j] + q[k * D + j];
        adj(frob[j + 1]) = frob[j] + e[j] * e[j];
        adj(e[j])        = aad::exp(q[k * D + j]);
    }
    adj(sumq[0]) = T(0);
    adj(frob[0]) = T(0);
}
