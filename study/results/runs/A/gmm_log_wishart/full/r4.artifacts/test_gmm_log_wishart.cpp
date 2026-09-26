// tests/adjoint/test_gmm_log_wishart.cpp — V1/V2/V3 for gmm_log_wishart (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"

#include <type_traits>

// gmm_log_wishart<D, K>(k, q[K*D], l[K*L], gamma, m), L = D(D-1)/2: scalar return, two array inputs.
// k, gamma, m are R7 constants (not differentiated), so each case fixes them and the scalar drivers see
// only the flattened arrays: arguments 0 .. K*D-1 are q (row-major), K*D .. K*D+K*L-1 are l. The
// lambdas pack them into C arrays for the call (and, for the adjoint, unpack .v/.a afterwards).
// Only row k is read: the V1 finite difference on every other row is exactly 0 and the adjoint must
// leave those .a at 0, which each case checks by taking k = 0, a middle row, or the last row.
// Smooth everywhere: exp(q) and l*l, no branches or kinks, no domain constraints on q or l
// (gamma > 0 is fixed per case). Domains q in [-1.5, 1.5], l in [-2, 2]; hand-chosen points: the
// origin (q = l = 0) and a mixed-sign point with the extremes of both domains.

namespace {

template <int D, int K>
constexpr int n_args = K * D + K * (D * (D - 1) / 2);

template <int D, int K>
auto forward_flat(int k, double gamma, int m) {
    return [=](auto... x) {
        constexpr int L = D * (D - 1) / 2;
        static_assert(sizeof...(x) == n_args<D, K>);
        using S = std::common_type_t<decltype(x)...>;
        const S a[n_args<D, K>] = {x...};
        S q[K * D];
        S l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = a[i];
        for (int i = 0; i < K * L; ++i) l[i] = a[K * D + i];
        return gmm_log_wishart<D, K>(k, q, l, S(gamma), m);
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
template <int D, int K>
auto adjoint_flat(int k, double gamma, int m) {
    return [=](auto&... a) {
        constexpr int L = D * (D - 1) / 2;
        static_assert(sizeof...(a) == n_args<D, K> + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> q[K * D];
        aad::ad<double> l[K * L];
        for (int i = 0; i < K * D; ++i) q[i] = *p[i];
        for (int i = 0; i < K * L; ++i) l[i] = *p[K * D + i];
        gmm_log_wishart_adj<D, K>(k, q, l, gamma, m, *p[n_args<D, K>]);
        for (int i = 0; i < K * D; ++i) *p[i] = q[i];
        for (int i = 0; i < K * L; ++i) *p[K * D + i] = l[i];
    };
}

template <int D, int K>
aad::verify::spec<n_args<D, K>> make_spec(const char* name) {
    constexpr int N = n_args<D, K>;
    aad::verify::spec<N> s{name, {}, {}, {}};
    std::array<double, N> origin{};
    std::array<double, N> mixed{};
    for (int i = 0; i < N; ++i) {
        const bool is_q = i < K * D;
        s.domain[i] = is_q ? aad::verify::range{-1.5, 1.5} : aad::verify::range{-2.0, 2.0};
        const double mag = is_q ? 1.5 : 2.0;
        mixed[i] = (i % 3 == 0) ? mag : (i % 3 == 1) ? -mag : 0.25 * mag;
    }
    s.v1_points  = {origin, mixed};
    s.v23_points = {origin, mixed};
    return s;
}

template <int D, int K>
void run(const char* name, int k, double gamma, int m) {
    const auto s = make_spec<D, K>(name);
    SUBCASE("V1 finite difference") { aad::verify::v1(s, forward_flat<D, K>(k, gamma, m), adjoint_flat<D, K>(k, gamma, m)); }
    SUBCASE("V2 dot-product") { aad::verify::v2(s, forward_flat<D, K>(k, gamma, m), adjoint_flat<D, K>(k, gamma, m)); }
    SUBCASE("V3 contract") { aad::verify::v3(s, forward_flat<D, K>(k, gamma, m), adjoint_flat<D, K>(k, gamma, m)); }
}

}  // namespace

// (D, K, k, gamma, m): first row with m = 0 (sumq term off); last row with m > 0; minimal D = 2
// (L = 1, K = 1); a larger D with a middle row.
TEST_CASE("gmm_log_wishart D=3 K=2 k=0 gamma=1 m=0") { run<3, 2>("gmm_log_wishart_d3_k0", 0, 1.0, 0); }
TEST_CASE("gmm_log_wishart D=3 K=2 k=1 gamma=0.5 m=2") { run<3, 2>("gmm_log_wishart_d3_k1", 1, 0.5, 2); }
TEST_CASE("gmm_log_wishart D=2 K=1 k=0 gamma=2 m=1") { run<2, 1>("gmm_log_wishart_d2_k0", 0, 2.0, 1); }
TEST_CASE("gmm_log_wishart D=5 K=3 k=1 gamma=1.3 m=3") { run<5, 3>("gmm_log_wishart_d5_k1", 1, 1.3, 3); }
