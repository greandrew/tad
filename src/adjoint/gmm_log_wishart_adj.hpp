// src/adjoint/gmm_log_wishart_adj.hpp — adjoint of src/forward/gradbench/gmm_log_wishart.hpp::gmm_log_wishart (derived via derive-adjoint).
// Array parameters q, l are pure inputs (read only, never written); only row k receives an accumulation.
// k, gamma, m are R7 constants and keep their forward types and positions; the return value is the trailing y.
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_log_wishart_adj(int k, aad::ad<T> (&q)[K * D], aad::ad<T> (&l)[K * (D * (D - 1) / 2)], T gamma, int m,
                                aad::ad<T>& y) {
    // TBR: fr[i] stored per assignment (R5, fr[0] stmt 1, fr[j + 1] stmt 4, fr[D + t + 1] stmt 6); sq[j] stored per iteration (R5, sq[0] stmt 2, sq[j + 1] stmt 5); e[j] (stmt 3) stored per iteration (R5), live for stmt 4; n (stmt 7) plain int (R7), not needed by any partial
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
    y = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * fr[D + L] + T(m) * sq[D];
    // ---- reverse sweep ----
    adj(y) = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * fr[D + L] + T(m) * sq[D];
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
