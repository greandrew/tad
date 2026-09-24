#pragma once
/// @file
/// @brief GradBench `gmm`: log-likelihood of one data point under the mixture (Tier A, written
/// from `evals/gmm/README.md`, Session A2). Registry hashes the marked region only.

#include <aad/aad.hpp>
#include "src/forward/gradbench/gmm_beta.hpp"

/// @brief Log-density of one data point @f$x_i@f$ under the Gaussian mixture:
/// @f$\log \sum_k \phi_k f_{\mathcal N}(x_i) = \mathrm{logsumexp}_k(\beta_{i,k})
///    - \mathrm{logsumexp}(\alpha) - \tfrac D2 \log 2\pi@f$,
/// with @f$\beta_{i,k}@f$ from `gmm_beta` and each logsumexp computed stably by subtracting the
/// maximum (GradBench `gmm` specification, "Implementation"). The GradBench objective is the sum
/// of this over the @f$N@f$ points plus @f$\sum_k@f$ `gmm_log_wishart`; the tool's driver forms
/// that sum. Calls the registered function `gmm_beta`. The adjoint is `gmm_loglik_adj`
/// (DESIGN.md §4).
/// @tparam D dimension of the space (@f$D \ge 2@f$)
/// @tparam K number of mixture components
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param alpha weight parametrisation @f$\alpha@f$ (differentiated)
/// @param mu means, @f$K \times D@f$ row-major (differentiated)
/// @param q log-diagonals of the precision factors, @f$K \times D@f$ (differentiated)
/// @param l strictly lower parts of the precision factors, @f$K \times D(D-1)/2@f$ (differentiated)
/// @param x the data point, @f$D@f$ values (data: not differentiated, R7)
/// @return the point's log-likelihood
// AAD-FORWARD-BEGIN gmm_loglik
template <int D, int K, class S>
AAD_HD S gmm_loglik(const S (&alpha)[K], const S (&mu)[K * D], const S (&q)[K * D],
                    const S (&l)[K * (D * (D - 1) / 2)], const S (&x)[D]) {
    S beta[K];
    for (int k = 0; k < K; ++k) {
        beta[k] = gmm_beta<D, K>(k, alpha, mu, q, l, x);
    }
    S bmax = beta[0];
    S amax = alpha[0];
    for (int k = 1; k < K; ++k) {
        bmax = aad::max(bmax, beta[k]);
        amax = aad::max(amax, alpha[k]);
    }
    S bsum = S(0);
    S asum = S(0);
    for (int k = 0; k < K; ++k) {
        bsum = bsum + aad::exp(beta[k] - bmax);
        asum = asum + aad::exp(alpha[k] - amax);
    }
    // log(2 pi) = 1.8378770664093453
    return (bmax + aad::log(bsum)) - (amax + aad::log(asum)) - S(0.5 * D * 1.8378770664093453);
}
// AAD-FORWARD-END gmm_loglik
