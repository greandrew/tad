// src/adjoint/gmm_beta_adj.hpp — adjoint of src/forward/gradbench/gmm_beta.hpp::gmm_beta (derived via derive-adjoint).
// Array parameters (DESIGN §4): alpha, mu, q, l are const pure-input arrays (never written), ad<T> (&)[N] in place;
// only row k of each is read. x is data (R7) and keeps its forward type const T (&)[D]; k is an R7 index.
// Loop-carried z (inner loop, trip count i fixed by D), sq and sumq (outer loop) are stored per iteration (R5).
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_beta_adj(int k, aad::ad<T> (&alpha)[K], aad::ad<T> (&mu)[K * D], aad::ad<T> (&q)[K * D],
                         aad::ad<T> (&l)[K * (D * (D - 1) / 2)], const T (&x)[D], aad::ad<T>& beta) {
    // TBR: d[j] one local per element, live (constant-index loop, no carried state); sumq[i] stored per iteration (R5); sq[i] stored per iteration (R5); z[i][j] stored per outer and inner iteration (R5); no external state written, no snapshot
    // ARGS: alpha uniform; mu uniform; q uniform; l uniform
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> d[D];
    for (int j = 0; j < D; ++j) {
        d[j] = x[j] - mu[k * D + j];
    }
    aad::ad<T> sumq[D + 1];
    aad::ad<T> sq[D + 1];
    aad::ad<T> z[D][D];
    sumq[0] = T(0);
    sq[0]   = T(0);
    for (int i = 0; i < D; ++i) {
        z[i][0] = aad::exp(q[k * D + i]) * d[i];
        for (int j = 0; j < i; ++j) {
            z[i][j + 1] = z[i][j] + l[k * L + j * (2 * D - j - 1) / 2 + (i - j - 1)] * d[j];
        }
        sq[i + 1]   = sq[i] + z[i][i] * z[i][i];
        sumq[i + 1] = sumq[i] + q[k * D + i];
    }
    beta = alpha[k] + sumq[D] - T(0.5) * sq[D];
    // ---- reverse sweep ----
    adj(beta) = alpha[k] + sumq[D] - T(0.5) * sq[D];
    for (int i = D - 1; i >= 0; --i) {
        adj(sumq[i + 1]) = sumq[i] + q[k * D + i];
        adj(sq[i + 1])   = sq[i] + z[i][i] * z[i][i];
        for (int j = i - 1; j >= 0; --j) {
            adj(z[i][j + 1]) = z[i][j] + l[k * L + j * (2 * D - j - 1) / 2 + (i - j - 1)] * d[j];
        }
        adj(z[i][0]) = aad::exp(q[k * D + i]) * d[i];
    }
    adj(sq[0])   = T(0);
    adj(sumq[0]) = T(0);
    for (int j = D - 1; j >= 0; --j) {
        adj(d[j]) = x[j] - mu[k * D + j];
    }
}
