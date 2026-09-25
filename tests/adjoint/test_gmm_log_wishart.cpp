// tests/adjoint/test_gmm_log_wishart.cpp — V1/V2/V3 for gmm_log_wishart (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"

#include <type_traits>

// gmm_log_wishart<D, K>(k, q[K*D], l[K*L], gamma, m): scalar return, two fixed-size array inputs
// (pure inputs, never written), and three R7 constants (component index k, Wishart precision gamma,
// extra degrees of freedom m). Instantiated at D = 3, K = 2 (L = 3). The drivers take a flat
// argument list, so the arrays are flattened: arguments 0-5 are q (row-major K x D), 6-11 are l
// (K x L); the lambdas below pack them into C arrays for the call. k, gamma, m are not differentiated,
// so they are fixed per configuration inside the lambdas, not driver arguments.
// Smooth everywhere: no branches, no kinks; exp(q) with q in [-1, 1] is far from overflow; gamma > 0
// so log(gamma / sqrt 2) is finite. Only row k is read: the FD derivative w.r.t. the other row is
// exactly 0 and the adjoint must leave those slots at 0 (checked by V1 component-wise).
// Two configurations cover both row offsets and the m = 0 case (the sum-of-q term vanishes):
//   (k = 1, gamma = 1.5, m = 2) and (k = 0, gamma = 0.7, m = 0).
// There is one index parameter only, so no aliasing case exists.
// Hand-chosen points: the origin (exp(q) = 1, all l partials 0), both domain corners, a mixed-sign point.

namespace {
constexpr int D  = 3;
constexpr int K  = 2;
constexpr int L  = D * (D - 1) / 2;
constexpr int NQ = K * D;
constexpr int NL = K * L;
constexpr int N  = NQ + NL;

// Forward on double / dual<double>: pack the flat arguments into q and l, call.
auto forward_flat(int k, double gamma, int m) {
    return [=](auto... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<decltype(x)...>;
        const S a[N] = {x...};
        S q[NQ];
        S l[NL];
        for (int i = 0; i < NQ; ++i) q[i] = a[i];
        for (int i = 0; i < NL; ++i) l[i] = a[NQ + i];
        return gmm_log_wishart<D, K>(k, q, l, S(gamma), m);
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
auto adjoint_flat(int k, double gamma, int m) {
    return [=](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N + 1] = {&a...};
        aad::ad<double> q[NQ];
        aad::ad<double> l[NL];
        for (int i = 0; i < NQ; ++i) q[i] = *p[i];
        for (int i = 0; i < NL; ++i) l[i] = *p[NQ + i];
        gmm_log_wishart_adj<D, K>(k, q, l, gamma, m, *p[N]);
        for (int i = 0; i < NQ; ++i) *p[i] = q[i];
        for (int i = 0; i < NL; ++i) *p[NQ + i] = l[i];
    };
}

const std::vector<std::array<double, N>> hand_points{
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},                                     // origin
    {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},                                     // upper corner
    {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},                         // lower corner
    {0.3, -0.8, 0.5, -0.2, 0.9, -0.6, 0.4, -0.7, 0.1, -0.9, 0.6, -0.3},       // mixed signs
};

const aad::verify::spec<N> spec_k1{
    "gmm_log_wishart",
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}},
    hand_points,   // V1 extra points (no kinks, so no distance constraint applies)
    hand_points,   // V2/V3 extra points
};

const aad::verify::spec<N> spec_k0{
    "gmm_log_wishart_k0_m0",
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}},
    hand_points,
    hand_points,
};
}  // namespace

TEST_CASE("V1 finite difference: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v1(spec_k1, forward_flat(1, 1.5, 2), adjoint_flat(1, 1.5, 2));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v2(spec_k1, forward_flat(1, 1.5, 2), adjoint_flat(1, 1.5, 2));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=1, gamma=1.5, m=2)") {
    ::aad::verify::v3(spec_k1, forward_flat(1, 1.5, 2), adjoint_flat(1, 1.5, 2));
}
TEST_CASE("V1 finite difference: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v1(spec_k0, forward_flat(0, 0.7, 0), adjoint_flat(0, 0.7, 0));
}
TEST_CASE("V2 dot-product: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v2(spec_k0, forward_flat(0, 0.7, 0), adjoint_flat(0, 0.7, 0));
}
TEST_CASE("V3 contract: gmm_log_wishart (k=0, gamma=0.7, m=0)") {
    ::aad::verify::v3(spec_k0, forward_flat(0, 0.7, 0), adjoint_flat(0, 0.7, 0));
}
