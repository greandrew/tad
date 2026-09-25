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
// four parameter arrays; x (data point) is R7 and held fixed. The scalar-return drivers take a flat argument
// list, so the arrays are flattened in the order alpha, mu, q, l (N = K + 2KD + KL arguments).
// f itself is smooth (two logsumexps); the only non-smooth pieces are the internal running maxima bmax, amax
// (aad::max selects). Their kinks are ties between components. Random points almost surely have no ties.
// Hand-chosen points per case:
//  - "near tie" (V1): every row identical (all 0.25) except alpha[k] = 0.25 + 1e-3*k, so beta[k] and alpha[k]
//    both increase by exactly 1e-3 per component; 1e-3 is >= 160 h for alpha (h ~ 6e-6), and an FD step on any
//    row moves beta[k] by O(10 h), far below the 1e-3 gap: each central difference stays on one arm of every max.
//  - "at mean, near tie" (V1): as above with mu row 0 equal to x, so beta[0] has no quadratic term.
//  - "exact tie" (V2/V3): every parameter 0.25, so all rows are identical: every max compare is a tie
//    (tie -> first argument, partials.md).
// Cases: D = 2, K = 2; D = 3, K = 3; D = 4, K = 3 (L = 6).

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

        std::array<double, N> tie{};
        tie.fill(0.25);
        s.v23_points.push_back(tie);

        std::array<double, N> near_tie = tie;
        for (int k = 0; k < K; ++k) near_tie[std::size_t(k)] = 0.25 + 1e-3 * double(k);
        s.v1_points.push_back(near_tie);

        std::array<double, N> at_mean = near_tie;
        for (int j = 0; j < D; ++j) at_mean[std::size_t(K + j)] = gmm_x(j);   // mu row 0 == x
        s.v1_points.push_back(at_mean);
        return s;
    }
};

using case_a = gmm_loglik_case<2, 2>;
using case_b = gmm_loglik_case<3, 3>;
using case_c = gmm_loglik_case<4, 3>;
static const auto spec_a = case_a::make_spec("gmm_loglik D2 K2");
static const auto spec_b = case_b::make_spec("gmm_loglik D3 K3");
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
