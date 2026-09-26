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

// burgers_steps<STEPS, CELLS>(u0[CELLS]): the differentiated argument is the initial-state array, flattened.
// Kink: the upwind select at each interface, a = (u_i + u_{i+1}) / 2 >= 0, at every step.
// Random domains are sign-definite, so every predicate stays far from 0 by construction: for data of one sign the
// Murman-Roe update is the convex combination (1 - nu) u_i + nu u_{i-1}, nu = lambda (u_i + u_{i-1}) / 2 in (0, 0.5],
// so the state stays in [lo, hi] and |a| >= 0.1. Case A: u0 in [0.1, 1] (taken arm everywhere); case B: u0 in
// [-1, -0.1] (else arm everywhere).
// V1 hand points (h = eps^(1/3) * 1 ~ 6.1e-6, 10h ~ 6.1e-5): the opposite sign-definite state (other arm everywhere,
// |a| >= 0.2), and a shock + transonic-rarefaction state exercising both arms, traced by hand over every step:
// A [0.8 x3, -0.4 x3], 4 steps: min |a| = 0.0765; B [0.8 x2, -0.4 x3], 3 steps: min |a| = 0.1022.
// V2/V3 kink points: +-0.5 blocks give a = 0 exactly at both sign changes at step 0; the zero state is a = 0 everywhere.
// Cases: 4 steps on 6 cells and 3 steps on 5 cells.

template <int STEPS, int CELLS>
struct burgers_steps_case {
    static constexpr std::size_t N = std::size_t(CELLS);

    // Forward on double / dual<double>: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S u0[CELLS];
        for (int i = 0; i < CELLS; ++i) u0[i] = all[std::size_t(i)];
        return burgers_steps<STEPS, CELLS>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[CELLS];
        for (int i = 0; i < CELLS; ++i) u0[i] = *p[i];
        burgers_steps_adj<STEPS, CELLS>(u0, *p[N]);
        for (int i = 0; i < CELLS; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<N> make_spec(const char* name, aad::verify::range dom,
                                          std::array<double, N> other_arm, std::array<double, N> mixed,
                                          std::array<double, N> on_kink) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) s.domain[i] = dom;
        s.v1_points.push_back(other_arm);
        s.v1_points.push_back(mixed);
        s.v23_points.push_back(other_arm);
        s.v23_points.push_back(mixed);
        s.v23_points.push_back(on_kink);
        s.v23_points.push_back(std::array<double, N>{});
        return s;
    }
};

using case_a = burgers_steps_case<4, 6>;
using case_b = burgers_steps_case<3, 5>;
static const auto spec_a = case_a::make_spec("burgers_steps N4 M6", {0.1, 1.0},
                                             {-0.2, -0.9, -0.5, -0.3, -0.8, -0.6},
                                             {0.8, 0.8, 0.8, -0.4, -0.4, -0.4},
                                             {0.5, 0.5, 0.5, -0.5, -0.5, -0.5});
static const auto spec_b = case_b::make_spec("burgers_steps N3 M5", {-1.0, -0.1},
                                             {0.3, 0.9, 0.5, 0.2, 0.7},
                                             {0.8, 0.8, -0.4, -0.4, -0.4},
                                             {0.5, 0.5, -0.5, -0.5, -0.5});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
}
