// tests/adjoint/test_gmm_beta.cpp — V1/V2/V3 for gmm_beta (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_beta.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"

#include <array>
#include <cstddef>
#include <type_traits>

// gmm_beta<D, K>(k, alpha[K], mu[K*D], q[K*D], l[K*L], x[D]), L = D(D-1)/2. The component index k and
// the data point x are not differentiated (R7), so each case fixes them; the differentiated arrays are
// flattened into the scalar drivers' argument list in signature order: alpha, mu, q, l (N = K + 2KD + KL).
// Rows other than k are not read: their V1 finite differences and adjoints are both exactly 0.
// Smooth everywhere (exp and polynomials, no branches, no kinks). Domain: alpha in [-1, 1],
// mu in [-1.5, 1.5], q in [-0.5, 0.5] (exp(q) in [0.61, 1.65]), l in [-1, 1].
// Cases: minimal dimension with a middle row (D=2, K=3, k=1), first row (D=3, K=2, k=0), last row with
// the deepest inner loop (D=4, K=3, k=2). k is a parameter but nothing is written in place, so there is
// no j == k aliasing case; the three cases cover first/middle/last row selection instead.
// Hand-chosen points (V1 and V2/V3, no kinks): identity factor (all parameters 0, Q = I, mu = 0), data on
// the mean (mu row k = x, d = 0: the l and q-through-exp adjoints vanish), and domain corners (q = 0.5,
// l = 1, mu = -1.5: the largest z).

template <int D_, int K_, int k_>
struct gmm_case {
    static constexpr int D = D_, K = K_, k = k_;
    static constexpr int L = D * (D - 1) / 2;
    static constexpr std::size_t N = std::size_t(K + 2 * K * D + K * L);
    static constexpr std::size_t off_mu = K, off_q = K + K * D, off_l = K + 2 * K * D;
    static constexpr double xval(int j) { return 0.4 * j - 0.3 + (j % 2 == 0 ? 0.15 : -0.2); }   // data point x
};

template <class C>
aad::verify::spec<C::N> gmm_spec(const char* name) {
    aad::verify::spec<C::N> s{name, {}, {}, {}};
    for (std::size_t i = 0; i < C::N; ++i) {
        if (i < C::off_mu)     s.domain[i] = {-1.0, 1.0};   // alpha
        else if (i < C::off_q) s.domain[i] = {-1.5, 1.5};   // mu
        else if (i < C::off_l) s.domain[i] = {-0.5, 0.5};   // q
        else                   s.domain[i] = {-1.0, 1.0};   // l
    }
    std::array<double, C::N> identity{};                    // all zero: Q = I, mu = 0
    std::array<double, C::N> on_mean{};                     // mu row k = x, q = 0.2, l = 0.5, alpha = 0.3
    std::array<double, C::N> corner{};                      // q = 0.5, l = 1, mu = -1.5, alpha = 1
    for (std::size_t i = 0; i < C::N; ++i) {
        if (i < C::off_mu)     { on_mean[i] = 0.3; corner[i] = 1.0; }
        else if (i < C::off_q) { const int e = int(i - C::off_mu); on_mean[i] = C::xval(e % C::D); corner[i] = -1.5; }
        else if (i < C::off_l) { on_mean[i] = 0.2; corner[i] = 0.5; }
        else                   { on_mean[i] = 0.5; corner[i] = 1.0; }
    }
    s.v1_points  = {identity, on_mean, corner};
    s.v23_points = {identity, on_mean, corner};
    return s;
}

// Forward on double / dual<double>: pack the flat arguments into the array parameters, call.
template <class C>
constexpr auto gmm_flat = [](auto... a) {
    static_assert(sizeof...(a) == C::N);
    using S = std::common_type_t<decltype(a)...>;
    const S flat[C::N] = {a...};
    S alpha[C::K], mu[C::K * C::D], q[C::K * C::D], l[C::K * C::L], x[C::D];
    for (int i = 0; i < C::K; ++i) alpha[i] = flat[i];
    for (int i = 0; i < C::K * C::D; ++i) mu[i] = flat[C::off_mu + i];
    for (int i = 0; i < C::K * C::D; ++i) q[i] = flat[C::off_q + i];
    for (int i = 0; i < C::K * C::L; ++i) l[i] = flat[C::off_l + i];
    for (int j = 0; j < C::D; ++j) x[j] = S(C::xval(j));
    return gmm_beta<C::D, C::K>(C::k, alpha, mu, q, l, x);
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
// The drivers pass the N inputs then the output beta.
template <class C>
constexpr auto gmm_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == C::N + 1);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
    aad::ad<double>* p[C::N + 1] = {&a...};
    aad::ad<double> alpha[C::K], mu[C::K * C::D], q[C::K * C::D], l[C::K * C::L];
    double x[C::D];
    for (int i = 0; i < C::K; ++i) alpha[i] = *p[i];
    for (int i = 0; i < C::K * C::D; ++i) mu[i] = *p[C::off_mu + i];
    for (int i = 0; i < C::K * C::D; ++i) q[i] = *p[C::off_q + i];
    for (int i = 0; i < C::K * C::L; ++i) l[i] = *p[C::off_l + i];
    for (int j = 0; j < C::D; ++j) x[j] = C::xval(j);
    gmm_beta_adj<C::D, C::K>(C::k, alpha, mu, q, l, x, *p[C::N]);
    for (int i = 0; i < C::K; ++i) *p[i] = alpha[i];
    for (int i = 0; i < C::K * C::D; ++i) *p[C::off_mu + i] = mu[i];
    for (int i = 0; i < C::K * C::D; ++i) *p[C::off_q + i] = q[i];
    for (int i = 0; i < C::K * C::L; ++i) *p[C::off_l + i] = l[i];
};

#define GMM_BETA_CASE(TAG, CASE)                                                                   \
    TEST_CASE("V1 finite difference: gmm_beta " TAG) {                                            \
        ::aad::verify::v1(gmm_spec<CASE>("gmm_beta " TAG), gmm_flat<CASE>, gmm_adj_flat<CASE>);   \
    }                                                                                              \
    TEST_CASE("V2 dot-product: gmm_beta " TAG) {                                                  \
        ::aad::verify::v2(gmm_spec<CASE>("gmm_beta " TAG), gmm_flat<CASE>, gmm_adj_flat<CASE>);   \
    }                                                                                              \
    TEST_CASE("V3 contract: gmm_beta " TAG) {                                                     \
        ::aad::verify::v3(gmm_spec<CASE>("gmm_beta " TAG), gmm_flat<CASE>, gmm_adj_flat<CASE>);   \
    }

using gmm_d2k3k1 = gmm_case<2, 3, 1>;
using gmm_d3k2k0 = gmm_case<3, 2, 0>;
using gmm_d4k3k2 = gmm_case<4, 3, 2>;
GMM_BETA_CASE("D2 K3 k1", gmm_d2k3k1)
GMM_BETA_CASE("D3 K2 k0", gmm_d3k2k0)
GMM_BETA_CASE("D4 K3 k2", gmm_d4k3k2)
