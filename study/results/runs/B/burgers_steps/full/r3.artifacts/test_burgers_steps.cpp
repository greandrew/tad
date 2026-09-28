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

// burgers_steps<N, M>(u0[M]): N upwind steps of inviscid Burgers on M periodic cells, J = sum u_i^2. The M cells of
// u0 are flattened into the drivers' argument list. N and M are template parameters, so the drivers are called
// directly with packing lambdas (as in test_libor_pathwise.cpp).
// Kinks: the N*M source-level branches a = (u_i + u_{i+1})/2 >= 0 (a kink in the flux derivative only).
// V1 points keep every |a| >= 0.08 >> 10h (h <= eps^(1/3) * 1 ~ 6.1e-6):
//  "positive" <8,8>, u0 in [0.2, 1]: the scheme is monotone (lambda * max|u| <= 0.5), u stays in [0.2, 1], a >= 0.2,
//             every flux takes the a >= 0 arm; hand V1 point a steep positive profile.
//  "negative" <8,8>, u0 in [-1, -0.2]: the mirror, a <= -0.2, every flux takes the else arm.
//  "mixed"    <2,4>, u0 in [0.6,1] x [0.6,1] x [-0.3,-0.2] x [-0.3,-0.2]: both arms in each step; worked by hand over
//             both steps, min |a| >= 0.08. Hand V1 points (0.8, 0.6, -0.3, -0.5) (min |a| = 0.10) and
//             (-0.7, 0.2, 0.9, -0.1) (min |a| = 0.19), both arms in both steps.
//             Near-kink V1 points either side of a = 0 at the interface between cells 3 and 0 (h0 = eps^(1/3) * 1
//             ~ 6.1e-6, h3 = eps^(1/3) * 0.3 ~ 1.8e-6): (0.3, 0.6, -0.3, -0.2995) gives a = +2.5e-4 in step 0 and
//             +2.1e-4 in step 1; (0.2995, 0.6, -0.3, -0.3) gives a = -2.5e-4 and -2.1e-4. da/du0 = da/du3 ~ 0.5 in
//             step 0 and ~ 0.425 in step 1, so the flip is ~ 5e-4 away along u0 (~ 83 h0) and u3 (~ 275 h3); every
//             other |a| >= 0.15. (0.3, 0.6, -0.3, -0.3) sits exactly on that tie (V2/V3 only).
//  "two"      <1,2>, u0 in [0.5,1] x [-0.4,-0.1]: both interfaces join the same two cells (ip == im), a in
//             [0.05, 0.45]; hand V1 point (-0.9, 0.3), a = -0.3 (else arm).
//  "one"      <2,1>, u0 in [-1, 1]: one cell, ip == im == i; F - F cancels, J = u0^2 is smooth whatever the arm.
// V2/V3 exactly on the kink: alternating +-0.5 (a == 0 at every interface in every step, the state is steady, b
// records the >= arm), all zeros, and single-interface ties (a == 0 at one interface of step 0).

namespace {

template <int N, int M>
struct burgers_case {
    // Forward on double / dual<double> / long double: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };
};

using case_pos = burgers_case<8, 8>;
using case_neg = burgers_case<8, 8>;
using case_mix = burgers_case<2, 4>;
using case_two = burgers_case<1, 2>;
using case_one = burgers_case<2, 1>;

aad::verify::spec<8> make_pos() {
    aad::verify::spec<8> s{"burgers_steps<8,8> positive", {}, {}, {}};
    for (auto& d : s.domain) d = {0.2, 1.0};
    s.v1_points = {{0.2, 0.4, 0.6, 0.8, 1.0, 0.8, 0.6, 0.4}};
    s.v23_points = {{0.2, 0.4, 0.6, 0.8, 1.0, 0.8, 0.6, 0.4},
                    {0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5},
                    {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
    return s;
}

aad::verify::spec<8> make_neg() {
    aad::verify::spec<8> s{"burgers_steps<8,8> negative", {}, {}, {}};
    for (auto& d : s.domain) d = {-1.0, -0.2};
    s.v1_points = {{-0.2, -0.4, -0.6, -0.8, -1.0, -0.8, -0.6, -0.4}};
    s.v23_points = {{-0.2, -0.4, -0.6, -0.8, -1.0, -0.8, -0.6, -0.4},
                    {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5},
                    {0.9, -0.9, 0.3, 0.6, -0.6, -0.2, 0.2, 0.7}};
    return s;
}

aad::verify::spec<4> make_mix() {
    aad::verify::spec<4> s{"burgers_steps<2,4> mixed", {{0.6, 1.0}, {0.6, 1.0}, {-0.3, -0.2}, {-0.3, -0.2}}, {}, {}};
    s.v1_points = {{0.8, 0.6, -0.3, -0.5}, {-0.7, 0.2, 0.9, -0.1},
                   {0.3, 0.6, -0.3, -0.2995}, {0.2995, 0.6, -0.3, -0.3}};
    s.v23_points = {{0.8, 0.6, -0.3, -0.5},
                    {-0.7, 0.2, 0.9, -0.1},
                    {0.3, 0.6, -0.3, -0.2995},
                    {0.2995, 0.6, -0.3, -0.3},
                    {0.3, 0.6, -0.3, -0.3},
                    {0.5, -0.5, 0.5, -0.5},
                    {0.4, -0.4, 0.9, -0.2},
                    {0.0, 0.0, 0.0, 0.0}};
    return s;
}

aad::verify::spec<2> make_two() {
    aad::verify::spec<2> s{"burgers_steps<1,2> two cells", {{0.5, 1.0}, {-0.4, -0.1}}, {}, {}};
    s.v1_points = {{-0.9, 0.3}};
    s.v23_points = {{-0.9, 0.3}, {0.3, -0.3}};
    return s;
}

aad::verify::spec<1> make_one() {
    aad::verify::spec<1> s{"burgers_steps<2,1> one cell", {{-1.0, 1.0}}, {}, {}};
    s.v1_points = {{0.5}, {-0.5}};
    s.v23_points = {{0.0}};
    return s;
}

const auto spec_pos = make_pos();
const auto spec_neg = make_neg();
const auto spec_mix = make_mix();
const auto spec_two = make_two();
const auto spec_one = make_one();

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_pos, case_pos::f, case_pos::adj);
    ::aad::verify::v1(spec_neg, case_neg::f, case_neg::adj);
    ::aad::verify::v1(spec_mix, case_mix::f, case_mix::adj);
    ::aad::verify::v1(spec_two, case_two::f, case_two::adj);
    ::aad::verify::v1(spec_one, case_one::f, case_one::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_pos, case_pos::f, case_pos::adj);
    ::aad::verify::v2(spec_neg, case_neg::f, case_neg::adj);
    ::aad::verify::v2(spec_mix, case_mix::f, case_mix::adj);
    ::aad::verify::v2(spec_two, case_two::f, case_two::adj);
    ::aad::verify::v2(spec_one, case_one::f, case_one::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_pos, case_pos::f, case_pos::adj);
    ::aad::verify::v3(spec_neg, case_neg::f, case_neg::adj);
    ::aad::verify::v3(spec_mix, case_mix::f, case_mix::adj);
    ::aad::verify::v3(spec_two, case_two::f, case_two::adj);
    ::aad::verify::v3(spec_one, case_one::f, case_one::adj);
}
