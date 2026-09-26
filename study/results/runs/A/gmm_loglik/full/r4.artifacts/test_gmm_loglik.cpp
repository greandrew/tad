// tests/adjoint/test_gmm_loglik.cpp — V1/V2/V3 for gmm_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_loglik.hpp"
#include "src/adjoint/gmm_loglik_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// gmm_loglik<D, K>(alpha[K], mu[K*D], q[K*D], l[K*L], x[D]), L = D(D-1)/2: the differentiated arguments are the
// four parameter arrays; x (data point) is R7 and held fixed per case. The scalar-return drivers take a flat
// argument list, so the arrays are flattened in the order alpha, mu, q, l (N = K + 2KD + KL arguments).
// The two logsumexps subtract a running aad::max; the result does not depend on which element the max selects,
// so the function is smooth at max ties (only the internal select switches) and tie points are valid V1 points.
// Domains as gmm_beta (exp(q) with q in [-1, 1] stays O(1)); log arguments are sums containing exp(0) = 1 >= 1.
// Cases: D = 2, K = 1 (max loops empty), D = 3, K = 2, D = 4, K = 3. Hand-chosen points per case, V1 and V2/V3:
// all parameters 0.25 (every row identical: alpha tie and bitwise beta tie at every max), and alpha strictly
// increasing from -1 to 1 with the rest 0.25 (the running max switches to the last element in both loops).

constexpr double gmm_x(int j) { return 0.1 + 0.4 * double(j + 1) * ((j % 2 == 0) ? 1.0 : -1.0); }   // in [-1.5, 1.5]

template <int D, int K>
struct gmm_loglik_case {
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
        return gmm_loglik<D, K>(alpha, mu, q, l, x);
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
        gmm_loglik_adj<D, K>(alpha, mu, q, l, x, *p[N]);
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
        std::array<double, N> ties{};
        ties.fill(0.25);
        std::array<double, N> rising{};
        rising.fill(0.25);
        for (int i = 0; i < K; ++i) rising[std::size_t(i)] = (K == 1) ? 0.0 : -1.0 + 2.0 * double(i) / double(K - 1);
        s.v1_points.push_back(ties);
        s.v1_points.push_back(rising);
        s.v23_points.push_back(ties);
        s.v23_points.push_back(rising);
        return s;
    }
};

// D = 2, K = 1 has L = 1, so every case has K * L >= 1 (no zero-length arrays).
using case_a = gmm_loglik_case<2, 1>;
using case_b = gmm_loglik_case<3, 2>;
using case_c = gmm_loglik_case<4, 3>;
static const auto spec_a = case_a::make_spec("gmm_loglik D2 K1");
static const auto spec_b = case_b::make_spec("gmm_loglik D3 K2");
static const auto spec_c = case_c::make_spec("gmm_loglik D4 K3");

TEST_CASE("V1 finite difference: gmm_loglik") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: gmm_loglik") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: gmm_loglik") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
