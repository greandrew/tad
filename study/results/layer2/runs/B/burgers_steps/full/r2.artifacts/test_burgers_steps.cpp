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

// burgers_steps<N, M>(u0[M]): N Murman-Roe upwind steps of inviscid Burgers on M periodic cells, returns sum u^2.
// The trip counts are template parameters and the argument is an array, so AAD_VERIFY_ADJOINT (which pastes
// NAME##_adj on scalar arguments) cannot be used; the drivers are called with pack/unpack lambdas (as in
// test_gmm_loglik.cpp, test_lorenz_rk4.cpp). The flat argument list is u0[0..M-1].
// Kinks: every interface predicate a = (u_i + u_{i+1})/2 >= 0 at every step (flux derivative jumps at a = 0).
// Domain u0 in [-1, 1] (the stability range |u| <= 1 stated by the forward). Hand-chosen points:
//   V1 — all positive (every interface takes the u_i arm at every step), all negative (every interface takes the
//        u_{i+1} arm), and two mixed-sign profiles with a shock and an expansion whose predicates stay clear of 0;
//   V2/V3 — additionally a point with a = 0 exactly at interface 0 of step 0, the zero state (a = 0 at every
//        interface of every step), and the alternating +-0.5 state (a = 0 at every interface of every step with
//        u != 0, so the tie arm u_i is taken with a nonzero partial).
// Cases: N = 8, M = 6 (main); N = 32, M = 8 (long run, predicates evolve); N = 1, M = 1 and N = 1, M = 2
// (smallest instantiations: one iteration of every loop, and the periodic wrap ip = im = 0 for M = 1).

template <int N, int M>
struct burgers_case {
    // Forward on double / dual<double>: pack the flat arguments into u0[M], call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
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

    static aad::verify::spec<M> make_spec(const char* name, std::vector<std::array<double, M>> v1,
                                          std::vector<std::array<double, M>> v23) {
        aad::verify::spec<M> s{name, {}, {}, {}};
        for (int i = 0; i < M; ++i) s.domain[i] = {-1.0, 1.0};
        s.v1_points = v1;
        s.v23_points = v23;
        return s;
    }
};

using case_a = burgers_case<8, 6>;
using case_b = burgers_case<32, 8>;
using case_c = burgers_case<1, 1>;
using case_d = burgers_case<1, 2>;

static const auto spec_a = case_a::make_spec(
    "burgers_steps N=8 M=6",
    {
        {0.2, 0.5, 0.9, 0.7, 0.4, 0.3},
        {-0.2, -0.5, -0.9, -0.7, -0.4, -0.3},
        {0.8, 0.6, -0.3, -0.7, -0.2, 0.4},
        {-0.6, -0.2, 0.3, 0.9, 0.5, -0.1},
    },
    {
        {0.2, 0.5, 0.9, 0.7, 0.4, 0.3},
        {-0.2, -0.5, -0.9, -0.7, -0.4, -0.3},
        {0.8, 0.6, -0.3, -0.7, -0.2, 0.4},
        {0.5, -0.5, 0.3, 0.1, -0.2, 0.6},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5},
    });
static const auto spec_b = case_b::make_spec(
    "burgers_steps N=32 M=8",
    {
        {0.2, 0.5, 0.9, 0.7, 0.4, 0.3, 0.6, 0.8},
        {-0.2, -0.5, -0.9, -0.7, -0.4, -0.3, -0.6, -0.8},
        {0.9, 0.7, -0.3, -0.8, -0.5, 0.2, 0.6, 0.4},
    },
    {
        {0.2, 0.5, 0.9, 0.7, 0.4, 0.3, 0.6, 0.8},
        {0.9, 0.7, -0.3, -0.8, -0.5, 0.2, 0.6, 0.4},
        {0.5, -0.5, 0.3, 0.1, -0.2, 0.6, 0.4, 0.7},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5},
    });
static const auto spec_c = case_c::make_spec(
    "burgers_steps N=1 M=1",
    {{0.7}, {-0.4}},
    {{0.7}, {-0.4}, {0.0}});
static const auto spec_d = case_d::make_spec(
    "burgers_steps N=1 M=2",
    {{0.7, -0.3}, {-0.6, 0.2}},
    {{0.7, -0.3}, {-0.6, 0.2}, {0.5, -0.5}, {0.0, 0.0}});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
    ::aad::verify::v1(spec_d, case_d::f, case_d::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
    ::aad::verify::v2(spec_d, case_d::f, case_d::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
    ::aad::verify::v3(spec_d, case_d::f, case_d::adj);
}
