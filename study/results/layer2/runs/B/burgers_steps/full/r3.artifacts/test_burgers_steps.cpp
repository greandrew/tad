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

// burgers_steps<N, M>(u0[M]): the M cells of u0 are the differentiated arguments, flattened in order.
// Kinks: the N*M source-level branches a = (u_i + u_{i+1}) / 2 >= 0 (the flux is continuous there, its derivative is not).
// h = eps^(1/3) * max(|x|, 1) ~ 6.1e-6 for every case (domain magnitude 1), so V1 needs |a| >> 10h ~ 6e-5 at every step.
//  Random points: for u in [0.2, 1] every a > 0 and the update u_i + c (u_{i-1} - u_i), c = (u_i + u_{i-1}) / 4 in
//  [0.1, 0.5], is a convex combination, so the state stays in [0.2, 1] and |a| >= 0.2 at every step (first arm only).
//  [-1, -0.2] is the mirror image (else arm only). M = 1: F[i] - F[im] = 0, the state never changes, a = u.
//  V1 hand points exercising both arms in one run (min |a| over all steps, stepped by hand when the test was written):
//   <4,8> shock    [0.8 x4, -0.4 x4]: min |a| = 0.0765 (interface 7, step 3); interfaces 4..6 take the else arm.
//   <4,8> expansion [-0.6 x4, 0.8 x4]: min |a| = 0.029 (interface 3, step 3); interfaces 0..2 take the else arm.
//   <1,2> (0.7, -0.3): a = 0.2, (-0.7, 0.3): a = -0.2, (-0.7, -0.3): a = -0.5.  <3,1> (-0.5): a = -0.5.
//  V2/V3 exactly on the kink: alternating +-0.5 gives a == 0 at every interface; the recorded arm is a >= 0 and the flux
//  f(u_i) = f(u_{i+1}) = 0.125, so the state never changes and a == 0 at every step. All-zero state: a == 0 everywhere.

template <int N, int M>
struct burgers_case {
    // Forward on double / dual<double>: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == std::size_t(M));
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == std::size_t(M) + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };
};

using case_48 = burgers_case<4, 8>;
using case_12 = burgers_case<1, 2>;
using case_31 = burgers_case<3, 1>;

static const aad::verify::spec<8> spec_right{
    "burgers_steps<4,8> right-moving",
    {{0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}, {0.2, 1.0}},
    {{0.8, 0.8, 0.8, 0.8, -0.4, -0.4, -0.4, -0.4},       // shock: both arms
     {-0.6, -0.6, -0.6, -0.6, 0.8, 0.8, 0.8, 0.8}},      // expansion: both arms
    {{0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5},       // a == 0 at every interface and step
     {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},           // a == 0, zero state
     {0.8, 0.8, 0.8, 0.8, -0.4, -0.4, -0.4, -0.4}}};
static const aad::verify::spec<8> spec_left{
    "burgers_steps<4,8> left-moving",
    {{-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}, {-1.0, -0.2}},
    {},
    {{-0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5}}};
static const aad::verify::spec<2> spec_12{
    "burgers_steps<1,2> smallest",
    {{0.2, 1.0}, {0.2, 1.0}},
    {{0.7, -0.3}, {-0.7, 0.3}, {-0.7, -0.3}},
    {{0.4, -0.4}, {0.0, 0.0}}};
static const aad::verify::spec<1> spec_31{
    "burgers_steps<3,1> single cell",
    {{0.2, 1.0}},
    {{-0.5}},
    {{0.0}}};

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_right, case_48::f, case_48::adj);
    ::aad::verify::v1(spec_left, case_48::f, case_48::adj);
    ::aad::verify::v1(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v1(spec_31, case_31::f, case_31::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_right, case_48::f, case_48::adj);
    ::aad::verify::v2(spec_left, case_48::f, case_48::adj);
    ::aad::verify::v2(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v2(spec_31, case_31::f, case_31::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_right, case_48::f, case_48::adj);
    ::aad::verify::v3(spec_left, case_48::f, case_48::adj);
    ::aad::verify::v3(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v3(spec_31, case_31::f, case_31::adj);
}
