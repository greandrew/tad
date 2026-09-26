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
#include <vector>

// gmm_beta<D, K>(k, alpha[K], mu[K*D], q[K*D], l[K*L], x[D]) with L = D(D-1)/2: scalar return,
// differentiated array inputs alpha, mu, q, l; k (component index) and x (data point) are R7.
// The scalar drivers take a flat argument list, so the four arrays are flattened in signature order
// (alpha, mu, q, l); k and x are fixed per configuration (x is data: FD in x would have no adjoint).
// Only row k is read, so every other row must get a zero adjoint (checked by V1 against FD = 0).
// Smooth everywhere (exp, products, sums): no branches, no kinks, no domain constraint beyond keeping
// exp(q) moderate. Configurations: D=3, K=2 with k=0 and k=1 (first/last row, full l offset formula
// for two columns), and D=4, K=3 with k=1 (interior row, three columns of l).
// Hand-chosen points: mu row k == x (d == 0: every z vanishes, only alpha[k] and q row k have nonzero
// adjoints) and q row k == 0 (unit diagonal); both are V1 and V2/V3 points (no kinks).

namespace {

template <int D, int K>
struct gmm_layout {
    static constexpr int L = D * (D - 1) / 2;
    static constexpr std::size_t N = std::size_t(K + 2 * K * D + K * L);
};

// Forward on double / dual<double>: unpack the flat list into the four arrays, call.
template <int D, int K>
auto forward_flat(int k, const double (&xd)[D]) {
    return [k, &xd](auto... a) {
        using S = std::common_type_t<decltype(a)...>;
        constexpr int L = gmm_layout<D, K>::L;
        const std::array<S, gmm_layout<D, K>::N> v{a...};
        S alpha[K], mu[K * D], q[K * D], l[K * L], x[D];
        std::size_t o = 0;
        for (int i = 0; i < K; ++i) alpha[i] = v[o++];
        for (int i = 0; i < K * D; ++i) mu[i] = v[o++];
        for (int i = 0; i < K * D; ++i) q[i] = v[o++];
        for (int i = 0; i < K * L; ++i) l[i] = v[o++];
        for (int j = 0; j < D; ++j) x[j] = S(xd[j]);
        return gmm_beta<D, K>(k, alpha, mu, q, l, x);
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
template <int D, int K>
auto adjoint_flat(int k, const double (&xd)[D]) {
    return [k, &xd](auto&... a) {
        constexpr int L = gmm_layout<D, K>::L;
        constexpr std::size_t N = gmm_layout<D, K>::N;
        static_assert(sizeof...(a) == N + 1);
        std::array<aad::ad<double>*, N + 1> p{&a...};
        aad::ad<double> alpha[K], mu[K * D], q[K * D], l[K * L];
        std::size_t o = 0;
        for (int i = 0; i < K; ++i) alpha[i] = *p[o++];
        for (int i = 0; i < K * D; ++i) mu[i] = *p[o++];
        for (int i = 0; i < K * D; ++i) q[i] = *p[o++];
        for (int i = 0; i < K * L; ++i) l[i] = *p[o++];
        gmm_beta_adj<D, K>(k, alpha, mu, q, l, xd, *p[N]);
        o = 0;
        for (int i = 0; i < K; ++i) *p[o++] = alpha[i];
        for (int i = 0; i < K * D; ++i) *p[o++] = mu[i];
        for (int i = 0; i < K * D; ++i) *p[o++] = q[i];
        for (int i = 0; i < K * L; ++i) *p[o++] = l[i];
    };
}

// Domain: alpha, mu, l in [-1, 1]; q in [-1, 1] (exp(q) in [0.37, 2.7]).
template <std::size_t N>
aad::verify::spec<N> make_spec(const char* name, std::vector<std::array<double, N>> extra) {
    aad::verify::spec<N> s{name, {}, extra, extra};
    for (std::size_t i = 0; i < N; ++i) s.domain[i] = {-1.0, 1.0};
    return s;
}

// Flat point with alpha, mu, q, l given row by row; rows other than k are filled with fixed values.
template <int D, int K>
std::array<double, gmm_layout<D, K>::N> point(int k, const double (&xd)[D], bool mu_eq_x, bool q_zero) {
    constexpr int L = gmm_layout<D, K>::L;
    std::array<double, gmm_layout<D, K>::N> v{};
    std::size_t o = 0;
    for (int i = 0; i < K; ++i) v[o++] = 0.3 - 0.2 * i;                                      // alpha
    for (int i = 0; i < K * D; ++i) v[o++] = (mu_eq_x && i / D == k) ? xd[i % D] : 0.1 * (i % 5) - 0.2;   // mu
    for (int i = 0; i < K * D; ++i) v[o++] = (q_zero && i / D == k) ? 0.0 : 0.15 * (i % 7) - 0.4;        // q
    for (int i = 0; i < K * L; ++i) v[o++] = 0.2 * (i % 4) - 0.3;                             // l
    return v;
}

constexpr double x3[3] = {0.4, -0.7, 0.25};
constexpr double x4[4] = {-0.35, 0.6, 0.1, -0.8};

template <int D, int K>
void run(const char* name, int k, const double (&xd)[D]) {
    const auto s = make_spec<gmm_layout<D, K>::N>(
        name, {point<D, K>(k, xd, true, false), point<D, K>(k, xd, false, true)});
    ::aad::verify::v1(s, forward_flat<D, K>(k, xd), adjoint_flat<D, K>(k, xd));
    ::aad::verify::v2(s, forward_flat<D, K>(k, xd), adjoint_flat<D, K>(k, xd));
    ::aad::verify::v3(s, forward_flat<D, K>(k, xd), adjoint_flat<D, K>(k, xd));
}

}  // namespace

TEST_CASE("V1/V2/V3: gmm_beta D=3 K=2 k=0") { run<3, 2>("gmm_beta_D3K2k0", 0, x3); }
TEST_CASE("V1/V2/V3: gmm_beta D=3 K=2 k=1") { run<3, 2>("gmm_beta_D3K2k1", 1, x3); }
TEST_CASE("V1/V2/V3: gmm_beta D=4 K=3 k=1") { run<4, 3>("gmm_beta_D4K3k1", 1, x4); }
