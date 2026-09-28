// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>

// burgers_steps<N, M>(u0[M]): the M cells of u0 are the differentiated arguments, flattened in order.
// Kinks: the upwind predicate a = (u_i + u_{i+1}) / 2 >= 0 at every interface and step. V1 points keep every |a| well
// above 10h ~ 6e-5 (h = eps^(1/3) * 1 for the domain magnitude 1); min |a| over every step and interface of the V1
// points, computed when the test was written: mixed 2.6e-3, positive 0.21, negative 0.26, long 8.4e-3, M2 8.5e-2,
// M1 0.16. Cases:
//  "mixed"    N = 4, M = 8, u0 in [-1, 1]: both arms, shocks and rarefactions.
//  "positive" N = 4, M = 8, u0 in [0.2, 1]: every a > 0 (left-upwind arm throughout).
//  "negative" N = 4, M = 8, u0 in [-1, -0.2]: every a < 0 (right-upwind arm throughout).
//  "long"     N = 16, M = 8, u0 in [0.2, 1] (every a > 0 at the random points) plus the mixed-sign hand V1 points
//             below (min |a| >= 1e-3 over all 16 steps): longer chain.
//  "long mixed" N = 16, M = 8, u0 in [-1, 1]: V2/V3 only. Sixteen steps of mixed-sign data form shocks whose sonic
//             interfaces put |a| within 10h of 0 at several random points, so they may not be V1 points.
//  "M2"       N = 3, M = 2: each interface pair shares both cells.
//  "M1"       N = 1, M = 1: the smallest instantiation; ip == im == i, the aliasing case (both arms read the same cell).
// Hand-chosen points. V1: a sine wave, a shock and a rarefaction profile (both arms, clear of a = 0). V2/V3 exactly on
// the kink: alternating +-0.5 (a == 0 at every interface of step 0), all zeros (a == 0 everywhere, every step).

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);

    // Forward on double / dual<double> / long double: pack the flat arguments into u0, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == K + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[K]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<K> make_spec(const char* name, double lo, double hi,
                                          std::vector<std::array<double, K>> v1 = {},
                                          std::vector<std::array<double, K>> v23 = {}) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {lo, hi};
        s.v1_points = v1;
        s.v23_points = v1;
        s.v23_points.insert(s.v23_points.end(), v23.begin(), v23.end());
        return s;
    }
};

inline std::array<double, 8> sine8() {
    std::array<double, 8> p{};
    for (int i = 0; i < 8; ++i) p[i] = 0.8 * std::sin(2.0 * 3.141592653589793 * (i + 0.3) / 8.0);
    return p;
}
inline const std::array<double, 8> shock8 = {0.9, 0.7, 0.5, 0.3, -0.2, -0.4, -0.6, 0.1};
inline const std::array<double, 8> rare8 = {-0.9, -0.7, -0.5, -0.3, 0.2, 0.4, 0.6, 0.8};
inline const std::array<double, 8> alt8 = {0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5};
inline const std::array<double, 8> zero8 = {0, 0, 0, 0, 0, 0, 0, 0};

using C48 = burgers_case<4, 8>;
using C168 = burgers_case<16, 8>;
using C32 = burgers_case<3, 2>;
using C11 = burgers_case<1, 1>;
static const auto spec_mixed = C48::make_spec("burgers_steps N4 M8 mixed", -1.0, 1.0, {sine8(), shock8, rare8}, {alt8, zero8});
static const auto spec_pos = C48::make_spec("burgers_steps N4 M8 positive", 0.2, 1.0);
static const auto spec_neg = C48::make_spec("burgers_steps N4 M8 negative", -1.0, -0.2);
static const auto spec_long = C168::make_spec("burgers_steps N16 M8 long", 0.2, 1.0, {sine8(), shock8, rare8}, {alt8, zero8});
static const auto spec_long_mixed = C168::make_spec("burgers_steps N16 M8 long mixed", -1.0, 1.0, {}, {alt8, zero8});
static const auto spec_m2 = C32::make_spec("burgers_steps N3 M2", -1.0, 1.0, {{0.6, -0.2}, {-0.6, 0.2}}, {{0.4, -0.4}, {0.0, 0.0}});
static const auto spec_m1 = C11::make_spec("burgers_steps N1 M1", -1.0, 1.0, {{0.3}, {-0.3}}, {{0.0}});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_mixed, C48::f, C48::adj);
    ::aad::verify::v1(spec_pos, C48::f, C48::adj);
    ::aad::verify::v1(spec_neg, C48::f, C48::adj);
    ::aad::verify::v1(spec_long, C168::f, C168::adj);
    ::aad::verify::v1(spec_m2, C32::f, C32::adj);
    ::aad::verify::v1(spec_m1, C11::f, C11::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_mixed, C48::f, C48::adj);
    ::aad::verify::v2(spec_pos, C48::f, C48::adj);
    ::aad::verify::v2(spec_neg, C48::f, C48::adj);
    ::aad::verify::v2(spec_long, C168::f, C168::adj);
    ::aad::verify::v2(spec_long_mixed, C168::f, C168::adj);
    ::aad::verify::v2(spec_m2, C32::f, C32::adj);
    ::aad::verify::v2(spec_m1, C11::f, C11::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_mixed, C48::f, C48::adj);
    ::aad::verify::v3(spec_pos, C48::f, C48::adj);
    ::aad::verify::v3(spec_neg, C48::f, C48::adj);
    ::aad::verify::v3(spec_long, C168::f, C168::adj);
    ::aad::verify::v3(spec_long_mixed, C168::f, C168::adj);
    ::aad::verify::v3(spec_m2, C32::f, C32::adj);
    ::aad::verify::v3(spec_m1, C11::f, C11::adj);
}
