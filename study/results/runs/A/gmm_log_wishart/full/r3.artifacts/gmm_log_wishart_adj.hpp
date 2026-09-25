// src/adjoint/gmm_log_wishart_adj.hpp — adjoint of src/forward/gradbench/gmm_log_wishart.hpp::gmm_log_wishart (derived via derive-adjoint).
// Array parameters (DESIGN §4): q[K*D] and l[K*L] are pure differentiated inputs; only row k is read.
// k, gamma, m are not differentiated (R7) and keep their forward types; the return value is the trailing out.
// q and l are whole K-row parameter arrays indexed by the runtime component k (and accumulated by other gmm terms
// as well), so every element access goes through aad::shared (R9) and both are listed under `shared` in the registry.
#pragma once
#include <aad/aad.hpp>

template <int D, int K, class T>
AAD_HD void gmm_log_wishart_adj(int k, aad::ad<T> (&q)[K * D], aad::ad<T> (&l)[K * (D * (D - 1) / 2)], T gamma, int m,
                                aad::ad<T>& out) {
    // TBR: L (stmt 0) plain int constant (R7); frob[i] stored per iteration (R5); sumq[j] stored per iteration (R5); e[j] stored per iteration (R5); n (stmt 7) plain int constant (R7)
    // ARGS: q shared-scattered; l shared-scattered
    // ---- forward sweep ----
    constexpr int L = D * (D - 1) / 2;
    aad::ad<T> frob[D + L + 1];
    aad::ad<T> sumq[D + 1];
    aad::ad<T> e[D];
    frob[0] = T(0);
    sumq[0] = T(0);
    for (int j = 0; j < D; ++j) {
        e[j]        = aad::exp(aad::shared(q[k * D + j]));
        frob[j + 1] = frob[j] + e[j] * e[j];
        sumq[j + 1] = sumq[j] + aad::shared(q[k * D + j]);
    }
    for (int t = 0; t < L; ++t) {
        frob[D + t + 1] = frob[D + t] + aad::shared(l[k * L + t]) * aad::shared(l[k * L + t]);
    }
    const int n = D + m + 1;
    out = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * frob[D + L] + T(m) * sumq[D];
    // ---- reverse sweep ----
    adj(out) = T(n * D) * aad::log(gamma / aad::sqrt(T(2))) - T(0.5) * gamma * gamma * frob[D + L] + T(m) * sumq[D];
    for (int t = L - 1; t >= 0; --t) {
        adj(frob[D + t + 1]) = frob[D + t] + aad::shared(l[k * L + t]) * aad::shared(l[k * L + t]);
    }
    for (int j = D - 1; j >= 0; --j) {
        adj(sumq[j + 1]) = sumq[j] + aad::shared(q[k * D + j]);
        adj(frob[j + 1]) = frob[j] + e[j] * e[j];
        adj(e[j])        = aad::exp(aad::shared(q[k * D + j]));
    }
    adj(sumq[0]) = T(0);
    adj(frob[0]) = T(0);
}
