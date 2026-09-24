#pragma once
/// @file
/// @brief GradBench `gmm`: the per-component score @f$\beta_{i,k}@f$ of one data point (Tier A,
/// written from `evals/gmm/README.md`, Session A2). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief Score of data point @f$x@f$ under mixture component @f$k@f$:
/// @f$\beta_k = \alpha_k + \sum_j q_{k,j} - \tfrac12 \|Q(q_k, l_k)(x - \mu_k)\|^2@f$, where
/// @f$Q@f$ is lower triangular with diagonal @f$\exp(q_{k,j})@f$ and strictly lower part
/// @f$l_k@f$ filled column by column (GradBench `gmm` specification).
///
/// Parameters are the GradBench `Independent` arrays flattened row-major: `mu[k*D + j]`,
/// `q[k*D + j]`, `l[k*L + t]` with @f$L = D(D-1)/2@f$. Only row @f$k@f$ of each is read.
/// The adjoint is `gmm_beta_adj` (DESIGN.md §4).
/// @tparam D dimension of the space (@f$D \ge 2@f$), a compile-time trip count (R5)
/// @tparam K number of mixture components
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param k component index, @f$0 \le k < K@f$ (not differentiated, R7)
/// @param alpha weight parametrisation @f$\alpha@f$ (differentiated)
/// @param mu means @f$M@f$, @f$K \times D@f$ (differentiated)
/// @param q log-diagonals of the precision factors, @f$K \times D@f$ (differentiated)
/// @param l strictly lower parts of the precision factors, @f$K \times L@f$ (differentiated)
/// @param x the data point, @f$D@f$ values (data: not differentiated, R7)
/// @return @f$\beta_k@f$
// AAD-FORWARD-BEGIN gmm_beta
template <int D, int K, class S>
AAD_HD S gmm_beta(int k, const S (&alpha)[K], const S (&mu)[K * D], const S (&q)[K * D],
                  const S (&l)[K * (D * (D - 1) / 2)], const S (&x)[D]) {
    constexpr int L = D * (D - 1) / 2;
    S d[D];
    for (int j = 0; j < D; ++j) {
        d[j] = x[j] - mu[k * D + j];
    }
    S sumq = S(0);
    S sq   = S(0);
    for (int i = 0; i < D; ++i) {
        // row i of Q(x - mu): Q[i][i] = exp(q_i); Q[i][j] (j < i) is l at column j's offset
        // j*(2D - j - 1)/2 plus (i - j - 1)
        S z = aad::exp(q[k * D + i]) * d[i];
        for (int j = 0; j < i; ++j) {
            z = z + l[k * L + j * (2 * D - j - 1) / 2 + (i - j - 1)] * d[j];
        }
        sq   = sq + z * z;
        sumq = sumq + q[k * D + i];
    }
    return alpha[k] + sumq - S(0.5) * sq;
}
// AAD-FORWARD-END gmm_beta
