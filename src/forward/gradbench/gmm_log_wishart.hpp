#pragma once
/// @file
/// @brief GradBench `gmm`: Wishart log-prior of one component's precision matrix (Tier A, written
/// from `evals/gmm/README.md`, Session A2). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief Log of the Wishart density @f$f_{W_D(V,n)}(\Sigma_k^{-1})@f$ with
/// @f$V = \gamma^{-2} I@f$ and @f$n = D + m + 1@f$, **without** the normaliser
/// @f$-\log\Gamma_D(n/2)@f$:
/// @f$nD \log(\gamma/\sqrt2) - \tfrac{\gamma^2}{2}\|Q(q_k, l_k)\|_F^2 + m \sum_j q_{k,j}@f$,
/// where @f$\|Q\|_F^2 = \sum_j \exp(q_{k,j})^2 + \sum_t l_{k,t}^2@f$ (GradBench `gmm`
/// specification, "Implementation"; the prior is summed over the @f$K@f$ components). The
/// multivariate log-gamma term is constant in the independent variables and needs `lgamma`, which
/// the aad math library does not provide; the tool's driver adds @f$-K\log\Gamma_D(n/2)@f$.
/// Only row @f$k@f$ of `q` and `l` is read. The adjoint is `gmm_log_wishart_adj` (DESIGN.md §4).
/// @tparam D dimension of the space (@f$D \ge 2@f$)
/// @tparam K number of mixture components (not deducible: call as `gmm_log_wishart<D, K>(...)`)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param k component index, @f$0 \le k < K@f$ (not differentiated, R7)
/// @param q log-diagonals of the precision factors, @f$K \times D@f$ row-major (differentiated)
/// @param l strictly lower parts of the precision factors, @f$K \times D(D-1)/2@f$ (differentiated)
/// @param gamma Wishart precision @f$\gamma > 0@f$ (not differentiated, R7)
/// @param m additional degrees of freedom, @f$m \ge 0@f$ (not differentiated, R7)
/// @return the component's log-prior without the log-gamma normaliser
// AAD-FORWARD-BEGIN gmm_log_wishart
template <int D, int K, class S>
AAD_HD S gmm_log_wishart(int k, const S (&q)[K * D], const S (&l)[K * (D * (D - 1) / 2)], S gamma, int m) {
    constexpr int L = D * (D - 1) / 2;
    S frob = S(0);
    S sumq = S(0);
    for (int j = 0; j < D; ++j) {
        S e  = aad::exp(q[k * D + j]);
        frob = frob + e * e;
        sumq = sumq + q[k * D + j];
    }
    for (int t = 0; t < L; ++t) {
        frob = frob + l[k * L + t] * l[k * L + t];
    }
    const int n = D + m + 1;
    return S(n * D) * aad::log(gamma / aad::sqrt(S(2))) - S(0.5) * gamma * gamma * frob + S(m) * sumq;
}
// AAD-FORWARD-END gmm_log_wishart
