// tests/adjoint/test_gmm_beta.cpp — V1/V2/V3 for gmm_beta (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_beta.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// gmm_beta<D, K>(k, alpha[K], mu[K*D], q[K*D], l[K*L], x[D]), L = D(D-1)/2: the differentiated arguments are
// the four parameter arrays; k (component index) and x (data point) are R7 and held fixed per case. The
// scalar-return drivers take a flat argument list, so the arrays are flattened in the order
// alpha, mu, q, l (N = K + 2KD + KL arguments); the wrappers below pack them for the call. Every element
// of every row is an argument, so V1/V2 also check that rows other than k receive exactly zero.
// Smooth everywhere (exp, products, sums, the polynomial ba_weight(0.1 z) = 1 - 0.01 z^2): no branches,
// no kinks, no domain constraints; exp(q) with q in [-1, 1] stays O(1). Cases: D = 3, K = 2 with k = 0 and k = K-1, and D = 4, K = 3, k = 2 (L = 6,
// three-deep triangular inner loop). Hand-chosen point per case: all parameters 0.25 except row k of
// mu equal to x, so d = 0 and z = 0 (the quadratic term and its gradient vanish); V1 and V2/V3.

constexpr double gmm_x(int j) { return 0.1 + 0.4 * double(j + 1) * ((j % 2 == 0) ? 1.0 : -1.0); }   // in [-1.5, 1.5]

template <int D, int K, int k>
struct gmm_beta_case {
    static constexpr int L = D * (D - 1) / 2;
    static constexpr std::size_t N = std::size_t(K + 2 * K * D + K * L);

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S alpha[K], mu[K * D], q[K * D], l[K * L], x[D];
        std::size_t n = 0;
        for (auto& v : alpha) v = all[n++];
        for (auto& v : mu) v = all[n++];
        for (auto& v : q) v = all[n++];
        for (auto& v : l) v = all[n++];
        for (int j = 0; j < D; ++j) x[j] = S(gmm_x(j));
        return gmm_beta<D, K>(k, alpha, mu, q, l, x);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> alpha[K], mu[K * D], q[K * D], l[K * L];
        double x[D];
        std::size_t n = 0;
        for (auto& v : alpha) v = *p[n++];
        for (auto& v : mu) v = *p[n++];
        for (auto& v : q) v = *p[n++];
        for (auto& v : l) v = *p[n++];
        for (int j = 0; j < D; ++j) x[j] = gmm_x(j);
        gmm_beta_adj<D, K>(k, alpha, mu, q, l, x, *p[N]);
        n = 0;
        for (auto& v : alpha) *p[n++] = v;
        for (auto& v : mu) *p[n++] = v;
        for (auto& v : q) *p[n++] = v;
        for (auto& v : l) *p[n++] = v;
    };

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < K; ++i) s.domain[n++] = {-1.0, 1.0};       // alpha
        for (int i = 0; i < K * D; ++i) s.domain[n++] = {-1.5, 1.5};   // mu
        for (int i = 0; i < K * D; ++i) s.domain[n++] = {-1.0, 1.0};   // q
        for (int i = 0; i < K * L; ++i) s.domain[n++] = {-1.0, 1.0};   // l
        std::array<double, N> at_mean{};
        at_mean.fill(0.25);
        for (int j = 0; j < D; ++j) at_mean[std::size_t(K + k * D + j)] = gmm_x(j);   // mu row k == x
        s.v1_points.push_back(at_mean);
        s.v23_points.push_back(at_mean);
        return s;
    }
};

using case_a = gmm_beta_case<3, 2, 0>;
using case_b = gmm_beta_case<3, 2, 1>;
using case_c = gmm_beta_case<4, 3, 2>;
static const auto spec_a = case_a::make_spec("gmm_beta D3 K2 k0");
static const auto spec_b = case_b::make_spec("gmm_beta D3 K2 k1");
static const auto spec_c = case_c::make_spec("gmm_beta D4 K3 k2");

TEST_CASE("V1 finite difference: gmm_beta") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: gmm_beta") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: gmm_beta") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
