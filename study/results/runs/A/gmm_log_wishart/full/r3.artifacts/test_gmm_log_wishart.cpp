// tests/adjoint/test_gmm_log_wishart.cpp — V1/V2/V3 for gmm_log_wishart (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"

#include <type_traits>

// gmm_log_wishart<D, K>(k, q[K*D], l[K*L], gamma, m): scalar return, two differentiated array inputs,
// three R7 parameters (k, gamma, m). Instantiated at D = 3, K = 2 (L = 3): the scalar-return drivers take
// a flat argument list, so arguments 0-5 are q (row-major K x D) and 6-11 are l (K x L); the lambdas
// below pack them into the array parameters. k, gamma, m are not differentiated, so they are fixed per
// configuration and captured by the lambdas (gamma enters f<dual> with zero tangent).
// Two configurations: k = 1, gamma = 1.5, m = 2 (row 0 is never read: its adjoint must be exactly 0,
// which V1 checks against a zero central difference), and k = 0, gamma = 0.7, m = 0 (the sum-of-q term
// vanishes, row 1 unread).
// Smooth everywhere: exp, products and sums only; no branches or kinks. q in [-1.5, 1.5] keeps exp(q)^2
// <= e^3; l in [-2, 2]. Hand-chosen points (V1 and V2/V3): all zero (frob = D, d/dl = 0), the domain
// corner (q = 1.5, l = -2 everywhere), and a mixed-sign interior point.
namespace {

constexpr int D = 3;
constexpr int K = 2;
constexpr int L = D * (D - 1) / 2;
constexpr int N = K * D + K * L;

struct config {
    int k;
    double gamma;
    int m;
};

// Forward on double / dual<double>: pack the flat arguments into q and l, call.
auto flat_forward(config c) {
    return [c](auto... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<decltype(x)...>;
        const S a[N] = {x...};
        S q[K * D];
        S l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = a[i];
        for (int i = 0; i < K * L; ++i) l[i] = a[K * D + i];
        return gmm_log_wishart<D, K>(c.k, q, l, S(c.gamma), c.m);
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
auto flat_adjoint(config c) {
    return [c](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> q[K * D];
        aad::ad<double> l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = *p[i];
        for (int i = 0; i < K * L; ++i) l[i] = *p[K * D + i];
        gmm_log_wishart_adj<D, K>(c.k, q, l, c.gamma, c.m, *p[N]);
        for (int i = 0; i < K * D; ++i) *p[i] = q[i];
        for (int i = 0; i < K * L; ++i) *p[K * D + i] = l[i];
    };
}

using pt = std::array<double, N>;
const pt zero_pt   = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
const pt corner_pt = {1.5, 1.5, 1.5, 1.5, 1.5, 1.5, -2, -2, -2, -2, -2, -2};
const pt mixed_pt  = {-1.2, 0.4, 1.1, 0.9, -0.3, -1.4, 1.7, -0.6, 0.2, -1.8, 0.5, 1.3};

const aad::verify::spec<N> spec_k1{
    "gmm_log_wishart_k1_m2",
    {{-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {zero_pt, corner_pt, mixed_pt},   // V1 extra points (no kinks)
    {zero_pt, corner_pt, mixed_pt},   // V2/V3 extra points
};
const aad::verify::spec<N> spec_k0{
    "gmm_log_wishart_k0_m0",
    {{-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {zero_pt, corner_pt, mixed_pt},
    {zero_pt, corner_pt, mixed_pt},
};

constexpr config cfg_k1{1, 1.5, 2};
constexpr config cfg_k0{0, 0.7, 0};

}  // namespace

TEST_CASE("V1 finite difference: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v1(spec_k1, flat_forward(cfg_k1), flat_adjoint(cfg_k1));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v2(spec_k1, flat_forward(cfg_k1), flat_adjoint(cfg_k1));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v3(spec_k1, flat_forward(cfg_k1), flat_adjoint(cfg_k1));
}
TEST_CASE("V1 finite difference: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v1(spec_k0, flat_forward(cfg_k0), flat_adjoint(cfg_k0));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v2(spec_k0, flat_forward(cfg_k0), flat_adjoint(cfg_k0));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v3(spec_k0, flat_forward(cfg_k0), flat_adjoint(cfg_k0));
}
