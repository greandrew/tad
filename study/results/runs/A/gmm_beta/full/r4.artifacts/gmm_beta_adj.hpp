// src/adjoint/gmm_beta_adj.hpp — adjoint of src/forward/gradbench/gmm_beta.hpp::gmm_beta (derived via derive-adjoint).
// Array parameters alpha, mu, q, l are pure inputs (read, never written): ad<T> arrays whose adjoints accumulate.
// k (component index) and x (data point) are not differentiated (R7) and keep their forward types.
// Loop-carried z (inner loop), sq and sumq (outer loop) are stored per iteration (R5): z[i][j] is the value of z
// in row i after j inner steps, so z[i][i] is the row's final value.
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_beta_adj(int k, aad::ad<T> (&alpha)[K], aad::ad<T> (&mu)[K * D], aad::ad<T> (&q)[K * D],
                         aad::ad<T> (&l)[K * (D * (D - 1) / 2)], const T (&x)[D], aad::ad<T>& out) {
    // TBR: d[j] (stmt 1) live, one local per element; sumq[i], sq[i] stored per iteration (R5); z[i][j] stored per iteration of both loops (R5); no external state written, no snapshot
    // ARGS: alpha uniform; mu uniform; q uniform; l uniform
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> d[D];
    aad::ad<T> sumq[D + 1];
    aad::ad<T> sq[D + 1];
    aad::ad<T> z[D][D];
    for (int j = 0; j < D; ++j) {
        d[j] = x[j] - mu[k * D + j];
    }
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
    out = alpha[k] + sumq[D] - T(0.5) * sq[D];
    // ---- reverse sweep ----
    adj(out) = alpha[k] + sumq[D] - T(0.5) * sq[D];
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
