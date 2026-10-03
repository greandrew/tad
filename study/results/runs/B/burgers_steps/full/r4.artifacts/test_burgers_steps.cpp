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

// burgers_steps<N, M>(u0[M]) -> J: M differentiated inputs (the initial cells), scalar output. The flat argument list
// is u0[0..M-1]; the lambdas pack it into the C array.
// Kinks: the source branch a = (u_i + u_{i+1})/2 >= 0 at every interface and step (flux continuous, derivative not).
// Step h = eps^(1/3) * 1 ~ 6.1e-6 for every domain below, so V1 points keep every |a| >= 10h ~ 6e-5.
//  right-moving: u0 in [0.1, 1]. All a >= 0, u_i <- u_i - u_i^2/4 + u_{i-1}^2/4 stays in (0.09, 1] over 4 steps, so
//                every predicate is >= 0.09 from its threshold (then arm everywhere).
//  left-moving:  u0 in [-1, -0.1], the mirror image: every a <= -0.09 (else arm everywhere).
//  Mixed hand point (N4 M6) {-0.4 x3, 0.8 x3}: both arms at every step, min |a| over the 4 steps = 0.0765 (by hand).
//  Mixed hand point (N2 M4) {0.8, 0.6, -0.2, -0.6}: both arms at both steps, min |a| = 0.065 (by hand).
// V2/V3 on the kink: {0.5, -0.5, ...} gives a = 0 at every interface (stationary, every step a tie, then arm);
// the stationary shock {1, 1, 1, -1, -1, -1} has a = 0 exactly at both jumps.
// Smallest instantiation N1 M1: ip = im = i (the periodic index aliasing case), F cancels, J = u^2; u = 0 is on the
// predicate threshold (both arms give the same flux) and goes in V2/V3.

template <int N, int M>
struct burgers_case {
    // Forward on double / long double / dual: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, M> all{a...};
        S u0[M];
        for (int i = 0; i < M; ++i) u0[i] = all[i];
        return burgers_steps<N, M>(u0);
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

    static aad::verify::spec<std::size_t(M)> make_spec(const char* name, double lo, double hi) {
        aad::verify::spec<std::size_t(M)> s{name, {}, {}, {}};
        for (int i = 0; i < M; ++i) s.domain[i] = {lo, hi};
        return s;
    }
};

using case_46 = burgers_case<4, 6>;
using case_24 = burgers_case<2, 4>;
using case_11 = burgers_case<1, 1>;

static aad::verify::spec<6> spec_right() {
    auto s = case_46::make_spec("burgers_steps N4 M6 right-moving", 0.1, 1.0);
    s.v1_points = {
        {-0.4, -0.4, -0.4, 0.8, 0.8, 0.8},        // both arms every step, min |a| = 0.0765
    };
    s.v23_points = {
        {0.5, -0.5, 0.5, -0.5, 0.5, -0.5},        // a = 0 at every interface, every step
        {1.0, 1.0, 1.0, -1.0, -1.0, -1.0},        // stationary shock, a = 0 at both jumps
        {-0.4, -0.4, -0.4, 0.8, 0.8, 0.8},
        {0.7, 0.3, -0.4, -0.6, 0.2, 0.5},         // mixed signs
    };
    return s;
}
static aad::verify::spec<6> spec_left() {
    return case_46::make_spec("burgers_steps N4 M6 left-moving", -1.0, -0.1);
}
static aad::verify::spec<4> spec_24() {
    auto s = case_24::make_spec("burgers_steps N2 M4 right-moving", 0.1, 1.0);
    s.v1_points = {
        {0.8, 0.6, -0.2, -0.6},                   // both arms both steps, min |a| = 0.065
    };
    s.v23_points = {
        {0.5, -0.5, 0.5, -0.5},                   // a = 0 at every interface
        {0.8, 0.6, -0.2, -0.6},
    };
    return s;
}
static aad::verify::spec<1> spec_11() {
    auto s = case_11::make_spec("burgers_steps N1 M1", -1.0, 1.0);
    s.v23_points = {
        {0.0},                                    // on the predicate threshold
    };
    return s;
}

static const auto s_right = spec_right();
static const auto s_left  = spec_left();
static const auto s_24    = spec_24();
static const auto s_11    = spec_11();

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(s_right, case_46::f, case_46::adj);
    ::aad::verify::v1(s_left, case_46::f, case_46::adj);
    ::aad::verify::v1(s_24, case_24::f, case_24::adj);
    ::aad::verify::v1(s_11, case_11::f, case_11::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(s_right, case_46::f, case_46::adj);
    ::aad::verify::v2(s_left, case_46::f, case_46::adj);
    ::aad::verify::v2(s_24, case_24::f, case_24::adj);
    ::aad::verify::v2(s_11, case_11::f, case_11::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(s_right, case_46::f, case_46::adj);
    ::aad::verify::v3(s_left, case_46::f, case_46::adj);
    ::aad::verify::v3(s_24, case_24::f, case_24::adj);
    ::aad::verify::v3(s_11, case_11::f, case_11::adj);
}
