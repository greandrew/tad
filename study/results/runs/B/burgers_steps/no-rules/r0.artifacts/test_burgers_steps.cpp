// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

// burgers_steps<N, M>(u0[M]) -> J: the M differentiated arguments are u0, flattened in order; J is the scalar output.
// Kinks: the source-level branch a = (u_i + u_{i+1})/2 >= 0, one per interface per step (the flux is continuous there).
// V1 points keep every predicate at every step far from 0 (h = eps^(1/3) * 1 ~ 6e-6, 10h ~ 6e-5):
//  - random points: domain [0.2, 1] (or [-1, -0.2]). With every a > 0 the update u_i - lambda (f(u_i) - f(u_{i-1})) is
//    monotone (lambda |u| <= 0.5) and conservative, so the state stays in [min u0, max u0] and every a >= 0.2 at every
//    step; the negative domain is the mirror image (x -> -x, u -> -u), every a <= -0.2 (the else arm).
//  - M = 2: both interfaces see a = (u_0 + u_1)/2, which the conservative update keeps exactly, so [0.8, -0.4]
//    (a = +0.2) and [-0.8, 0.4] (a = -0.2) hold their margin at every step.
//  - mixed, N = 4, M = 4: [0.8, 0.4, -0.3, -0.6] takes both arms; iterated by hand, min |a| over steps 0..3 is 0.029
//    (interface 3 at step 3); its mirror [0.6, 0.3, -0.4, -0.8] has the same margins with the arms swapped.
// V2/V3 points on the kink: alternating +-0.5 has a == 0 exactly at every interface and every step (the >= arm),
// the zero state likewise, and a centred shock +-0.5 has a == 0 at its interface at step 0.
// Instantiations: N10 M6 (state carried over many steps), N4 M4 (mixed), N3 M2 (ip == im), N1 M1 (ip == im == i).

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);

    // Forward on double / long double / dual: pack the flat arguments into u0, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == K + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N>(u0, *p[K]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<K> make_spec(const char* name, double lo, double hi,
                                          std::vector<std::array<double, K>> v1,
                                          std::vector<std::array<double, K>> v23) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {lo, hi};
        s.v1_points = v1;
        s.v23_points = v23;
        return s;
    }
};

using c10_6 = burgers_case<10, 6>;
using c4_4  = burgers_case<4, 4>;
using c3_2  = burgers_case<3, 2>;
using c1_1  = burgers_case<1, 1>;

static const auto spec_pos = c10_6::make_spec(
    "burgers_steps N10 M6 positive", 0.2, 1.0,
    {{1.0, 0.8, 0.6, 0.4, 0.2, 0.5}},
    {{0.5, -0.5, 0.5, -0.5, 0.5, -0.5},
     {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
     {0.5, 0.5, 0.5, -0.5, -0.5, -0.5},
     {0.7, -0.2, 0.9, 0.4, -0.6, -0.3}});
static const auto spec_neg = c10_6::make_spec(
    "burgers_steps N10 M6 negative", -1.0, -0.2,
    {{-1.0, -0.8, -0.6, -0.4, -0.2, -0.5}},
    {{-0.5, 0.5, -0.5, 0.5, -0.5, 0.5},
     {-0.5, -0.5, -0.5, 0.5, 0.5, 0.5}});
static const auto spec_mixed = c4_4::make_spec(
    "burgers_steps N4 M4 mixed", 0.2, 1.0,
    {{0.8, 0.4, -0.3, -0.6}, {0.6, 0.3, -0.4, -0.8}},
    {{0.8, 0.4, -0.3, -0.6}, {0.6, 0.3, -0.4, -0.8}, {0.5, -0.5, 0.5, -0.5}});
static const auto spec_m2 = c3_2::make_spec(
    "burgers_steps N3 M2", 0.2, 1.0,
    {{0.8, -0.4}, {-0.8, 0.4}},
    {{0.5, -0.5}, {0.0, 0.0}});
static const auto spec_m1 = c1_1::make_spec(
    "burgers_steps N1 M1", 0.2, 1.0,
    {{-0.5}},
    {{0.0}});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_pos, c10_6::f, c10_6::adj);
    ::aad::verify::v1(spec_neg, c10_6::f, c10_6::adj);
    ::aad::verify::v1(spec_mixed, c4_4::f, c4_4::adj);
    ::aad::verify::v1(spec_m2, c3_2::f, c3_2::adj);
    ::aad::verify::v1(spec_m1, c1_1::f, c1_1::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_pos, c10_6::f, c10_6::adj);
    ::aad::verify::v2(spec_neg, c10_6::f, c10_6::adj);
    ::aad::verify::v2(spec_mixed, c4_4::f, c4_4::adj);
    ::aad::verify::v2(spec_m2, c3_2::f, c3_2::adj);
    ::aad::verify::v2(spec_m1, c1_1::f, c1_1::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_pos, c10_6::f, c10_6::adj);
    ::aad::verify::v3(spec_neg, c10_6::f, c10_6::adj);
    ::aad::verify::v3(spec_mixed, c4_4::f, c4_4::adj);
    ::aad::verify::v3(spec_m2, c3_2::f, c3_2::adj);
    ::aad::verify::v3(spec_m1, c1_1::f, c1_1::adj);
}
