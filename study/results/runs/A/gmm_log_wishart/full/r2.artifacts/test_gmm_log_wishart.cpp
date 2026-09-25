// tests/adjoint/test_gmm_log_wishart.cpp — V1/V2/V3 for gmm_log_wishart (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"

#include <type_traits>

// gmm_log_wishart<D, K>(k, q[K*D], l[K*L], gamma, m): scalar return, two fixed-size input arrays.
// Instantiated at D = 3, K = 2 (L = 3). The scalar drivers take a flat argument list, so arguments
// 0..5 are q (row-major K x D) and 6..11 are l (K x L); the lambdas pack them into C arrays.
// k, gamma, m are R7 constants fixed per configuration (gamma enters the forward as S(gamma), tangent 0).
// Both rows are free arguments, so V1 also checks that the row not selected by k gets zero adjoint.
// Smooth everywhere: exp, squares and sums only (log/sqrt act on the constant gamma > 0); no kinks.
// Domain q in [-1.5, 1.5], l in [-2, 2]. Hand points: all zero (e = 1, l = 0), the domain corners,
// and a mixed-sign point; used for V1 and V2/V3 alike (no kink, so no distance constraint).
namespace {
constexpr int D = 3;
constexpr int K = 2;
constexpr int L = D * (D - 1) / 2;
constexpr int N = K * D + K * L;

auto forward_at(int k, double gamma, int m) {
    return [=](auto... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<decltype(x)...>;
        const S a[N] = {x...};
        S q[K * D];
        S l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = a[i];
        for (int i = 0; i < K * L; ++i) l[i] = a[K * D + i];
        return gmm_log_wishart<D, K>(k, q, l, S(gamma), m);
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(int k, double gamma, int m) {
    return [=](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[N + 1] = {&a...};
        aad::ad<double> q[K * D];
        aad::ad<double> l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = *p[i];
        for (int i = 0; i < K * L; ++i) l[i] = *p[K * D + i];
        gmm_log_wishart_adj<D, K>(k, q, l, gamma, m, *p[N]);
        for (int i = 0; i < K * D; ++i) *p[i] = q[i];
        for (int i = 0; i < K * L; ++i) *p[K * D + i] = l[i];
    };
}

const std::vector<std::array<double, N>> hand_points{
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},                                          // e = 1, l = 0
    {1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0},                  // upper corner
    {-1.5, -1.5, -1.5, -1.5, -1.5, -1.5, -2.0, -2.0, -2.0, -2.0, -2.0, -2.0},      // lower corner
    {0.3, -1.2, 0.9, -0.4, 1.1, -0.7, 1.5, -0.2, 0.8, -1.9, 0.6, -1.1},            // mixed signs
};

const aad::verify::spec<N> spec_k1{
    "gmm_log_wishart_k1_g1.3_m2",
    {{-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    hand_points,
    hand_points,
};

const aad::verify::spec<N> spec_k0{
    "gmm_log_wishart_k0_g0.7_m0",
    {{-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    hand_points,
    hand_points,
};
}  // namespace

TEST_CASE("V1 finite difference: gmm_log_wishart (k=1, gamma=1.3, m=2)") {
    ::aad::verify::v1(spec_k1, forward_at(1, 1.3, 2), adjoint_at(1, 1.3, 2));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=1, gamma=1.3, m=2)") {
    ::aad::verify::v2(spec_k1, forward_at(1, 1.3, 2), adjoint_at(1, 1.3, 2));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=1, gamma=1.3, m=2)") {
    ::aad::verify::v3(spec_k1, forward_at(1, 1.3, 2), adjoint_at(1, 1.3, 2));
}
TEST_CASE("V1 finite difference: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v1(spec_k0, forward_at(0, 0.7, 0), adjoint_at(0, 0.7, 0));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v2(spec_k0, forward_at(0, 0.7, 0), adjoint_at(0, 0.7, 0));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v3(spec_k0, forward_at(0, 0.7, 0), adjoint_at(0, 0.7, 0));
}
