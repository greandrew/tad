// src/adjoint/gmm_beta_adj.hpp — adjoint of src/forward/gradbench/gmm_beta.hpp::gmm_beta (derived via derive-adjoint).
// Array parameters alpha, mu, q, l are pure inputs (never assigned, adjoints accumulated); k and x are R7.
// Rows z[i][0..i] of Q(x - mu) are computed first (inner trip count i, fixed by the outer index and the template D);
// the sums sq[i], sumq[i] start from the first term (i = 0), so no ad<T> holds a constant (R7).
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_beta_adj(int k, aad::ad<T> (&alpha)[K], aad::ad<T> (&mu)[K * D], aad::ad<T> (&q)[K * D],
                         aad::ad<T> (&l)[K * (D * (D - 1) / 2)], const T (&x)[D], aad::ad<T>& beta) {
    // TBR: d[j] (stmt 1) live; z[i][j] stored per iteration of the nested loop (R5); sq[i] stored per iteration (R5); sumq[i] stored per iteration (R5)
    // ARGS: alpha uniform; mu uniform; q uniform; l uniform
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> d[D];
    aad::ad<T> z[D][D];
    aad::ad<T> sq[D];
    aad::ad<T> sumq[D];
    for (int j = 0; j < D; ++j) {
        d[j] = x[j] - mu[k * D + j];
    }
    for (int i = 0; i < D; ++i) {
        z[i][0] = aad::exp(q[k * D + i]) * d[i];
        for (int j = 0; j < i; ++j) {
            z[i][j + 1] = z[i][j] + l[k * L + j * (2 * D - j - 1) / 2 + (i - j - 1)] * d[j];
        }
    }
    sq[0]   = z[0][0] * z[0][0];
    sumq[0] = +q[k * D];
    for (int i = 1; i < D; ++i) {
        sq[i]   = sq[i - 1] + z[i][i] * z[i][i];
        sumq[i] = sumq[i - 1] + q[k * D + i];
    }
    beta = alpha[k] + sumq[D - 1] - T(0.5) * sq[D - 1];
    // ---- reverse sweep ----
    adj(beta) = alpha[k] + sumq[D - 1] - T(0.5) * sq[D - 1];
    for (int i = D - 1; i >= 1; --i) {
        adj(sumq[i]) = sumq[i - 1] + q[k * D + i];
        adj(sq[i])   = sq[i - 1] + z[i][i] * z[i][i];
    }
    adj(sumq[0]) = +q[k * D];
    adj(sq[0])   = z[0][0] * z[0][0];
    for (int i = D - 1; i >= 0; --i) {
        for (int j = i - 1; j >= 0; --j) {
            adj(z[i][j + 1]) = z[i][j] + l[k * L + j * (2 * D - j - 1) / 2 + (i - j - 1)] * d[j];
        }
        adj(z[i][0]) = aad::exp(q[k * D + i]) * d[i];
    }
    for (int j = D - 1; j >= 0; --j) {
        adj(d[j]) = x[j] - mu[k * D + j];
    }
}
