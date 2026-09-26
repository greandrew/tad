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

// burgers_steps<Steps, Cells>(u0[Cells]) -> J: the differentiated argument is the initial state array, flattened.
// Kink: the upwind select at every interface and step, a = (u_i + u_{i+1})/2 >= 0 (flux continuous, derivative not).
// Random domain [0.1, 1]: the positive-data update u_i <- u_i (1 - u_i/4) + u_{i-1}^2/4 is increasing in both
// arguments, so min u is preserved and a >= 0.1 at every step (>= 10h, h = eps^(1/3) ~ 6e-6). Hand-chosen points:
//   all negative in [-0.9, -0.2]: mirrored map, a <= -0.2 at every step (other arm). V1 ok.
//   period 2 / Cells = 2: every interface has a = mean(u), conserved by the scheme: {0.7, -0.4} a = +0.15,
//                         {0.4, -0.7} a = -0.15 at every step, sign-changing data. V1 ok.
//   mixed (Steps = 3, Cells = 6) {0.8, -0.3, 0.5, -0.9, 0.6, -0.2}: both arms in every step, min |a| over the three
//                         steps 0.1, 0.079, 0.054 (computed by hand). V1 ok.
//   exact kink (V2/V3 only): {0.5, -0.5} period 2 has a = 0 exactly at every step; {-0.5, 0.5, 0.3, -0.3, 0.7, -0.7}
//                         has a = 0 exactly at interfaces 0, 2, 4 of step 0.
// Cases: Steps = 3, Cells = 6 (mixed arms); Steps = 4, Cells = 2 (periodic neighbour ip == im); Steps = 8, Cells = 5.

template <int Steps, int Cells>
struct burgers_case {
    static constexpr std::size_t N = std::size_t(Cells);
    using point = std::array<double, N>;

    // Forward on double / dual<double>: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S u0[Cells];
        for (int i = 0; i < Cells; ++i) u0[i] = all[std::size_t(i)];
        return burgers_steps<Steps, Cells>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[Cells];
        for (int i = 0; i < Cells; ++i) u0[i] = *p[i];
        burgers_steps_adj<Steps, Cells>(u0, *p[N]);
        for (int i = 0; i < Cells; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<N> make_spec(const char* name, std::vector<point> v1, std::vector<point> v23) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) s.domain[i] = {0.1, 1.0};
        s.v1_points = v1;
        s.v23_points = v1;
        s.v23_points.insert(s.v23_points.end(), v23.begin(), v23.end());
        return s;
    }
};

using case_a = burgers_case<3, 6>;
using case_b = burgers_case<4, 2>;
using case_c = burgers_case<8, 5>;

static const auto spec_a = case_a::make_spec(
    "burgers_steps N3 M6",
    {
        {-0.3, -0.8, -0.5, -0.9, -0.2, -0.6},   // all negative: a < 0 everywhere
        {0.7, -0.4, 0.7, -0.4, 0.7, -0.4},      // period 2: a = +0.15 everywhere
        {0.4, -0.7, 0.4, -0.7, 0.4, -0.7},      // period 2: a = -0.15 everywhere
        {0.8, -0.3, 0.5, -0.9, 0.6, -0.2},      // mixed arms in every step, min |a| = 0.054
    },
    {
        {0.5, -0.5, 0.5, -0.5, 0.5, -0.5},      // a = 0 exactly at every step
        {-0.5, 0.5, 0.3, -0.3, 0.7, -0.7},      // a = 0 exactly at interfaces 0, 2, 4 of step 0
    });
static const auto spec_b = case_b::make_spec(
    "burgers_steps N4 M2",
    {
        {0.7, -0.4},    // a = +0.15 at every step
        {0.4, -0.7},    // a = -0.15 at every step
        {-0.6, -0.2},   // all negative
    },
    {
        {0.5, -0.5},    // a = 0 exactly at every step
    });
static const auto spec_c = case_c::make_spec(
    "burgers_steps N8 M5",
    {
        {-0.3, -0.9, -0.5, -0.2, -0.7},   // all negative
    },
    {});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
