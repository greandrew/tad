// src/adjoint/gmm_loglik_adj.hpp — adjoint of src/forward/gradbench/gmm_loglik.hpp::gmm_loglik (derived via derive-adjoint).
// x (data point) is not differentiated (R7) and keeps its forward type; alpha, mu, q, l are the differentiated arrays.
// Composite: beta[k] is gmm_beta on values in the forward sweep (the array arguments' values are plain-T R7 local
// arrays alpha_v, mu_v, q_v, l_v, forward only), gmm_beta_adj on the ad<T> arrays at the mirrored position.
// Running maxima bmax/amax and running sums bsum/asum are stored per iteration (R5); aad::max is a library select
// re-evaluated on unchanged leaves, so no recorded bool (DESIGN §7).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/gmm_beta.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"

template <int D, int K, class T>
AAD_HD void gmm_loglik_adj(aad::ad<T> (&alpha)[K], aad::ad<T> (&mu)[K * D], aad::ad<T> (&q)[K * D],
                           aad::ad<T> (&l)[K * (D * (D - 1) / 2)], const T (&x)[D], aad::ad<T>& out) {
    // TBR: alpha_v[i], mu_v[i], q_v[i], l_v[i] (stmt 1) plain-T R7 values, read only by the forward gmm_beta calls; beta[k] (stmt 2) live; bmax[k] stored per iteration (R5); amax[k] stored per iteration (R5); bsum[k] stored per iteration (R5); asum[k] stored per iteration (R5)
    // ARGS: alpha uniform; mu uniform; q uniform; l uniform
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    T alpha_v[K];
    T mu_v[K * D];
    T q_v[K * D];
    T l_v[K * L];
    aad::ad<T> beta[K];
    aad::ad<T> bmax[K];
    aad::ad<T> amax[K];
    aad::ad<T> bsum[K + 1];
    aad::ad<T> asum[K + 1];
    for (int i = 0; i < K; ++i) {
        alpha_v[i] = alpha[i].v;
    }
    for (int i = 0; i < K * D; ++i) {
        mu_v[i] = mu[i].v;
        q_v[i]  = q[i].v;
    }
    for (int i = 0; i < K * L; ++i) {
        l_v[i] = l[i].v;
    }
    for (int k = 0; k < K; ++k) {
        beta[k] = gmm_beta<D, K>(k, alpha_v, mu_v, q_v, l_v, x);
    }
    bmax[0] = +beta[0];
    amax[0] = +alpha[0];
    for (int k = 1; k < K; ++k) {
        bmax[k] = aad::max(bmax[k - 1], beta[k]);
        amax[k] = aad::max(amax[k - 1], alpha[k]);
    }
    bsum[0] = T(0);
    asum[0] = T(0);
    for (int k = 0; k < K; ++k) {
        bsum[k + 1] = bsum[k] + aad::exp(beta[k] - bmax[K - 1]);
        asum[k + 1] = asum[k] + aad::exp(alpha[k] - amax[K - 1]);
    }
    out = (bmax[K - 1] + aad::log(bsum[K])) - (amax[K - 1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453);
    // ---- reverse sweep ----
    adj(out) = (bmax[K - 1] + aad::log(bsum[K])) - (amax[K - 1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453);
    for (int k = K - 1; k >= 0; --k) {
        adj(asum[k + 1]) = asum[k] + aad::exp(alpha[k] - amax[K - 1]);
        adj(bsum[k + 1]) = bsum[k] + aad::exp(beta[k] - bmax[K - 1]);
    }
    adj(asum[0]) = T(0);
    adj(bsum[0]) = T(0);
    for (int k = K - 1; k >= 1; --k) {
        adj(amax[k]) = aad::max(amax[k - 1], alpha[k]);
        adj(bmax[k]) = aad::max(bmax[k - 1], beta[k]);
    }
    adj(amax[0]) = +alpha[0];
    adj(bmax[0]) = +beta[0];
    for (int k = K - 1; k >= 0; --k) {
        gmm_beta_adj<D, K>(k, alpha, mu, q, l, x, beta[k]);
    }
}
