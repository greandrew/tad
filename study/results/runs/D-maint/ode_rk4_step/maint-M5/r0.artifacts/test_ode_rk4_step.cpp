// tests/adjoint/test_ode_rk4_step.cpp — V1/V2/V3 for ode_rk4_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

#include <type_traits>

// ode_rk4_step<N>(y[N], x[N], h): one RK4 step of y0' = x0, yi' = xi*y(i-1) for i = 1 .. N-2 (the forward loop
// stops at N-2, so slot N-1 passes through unchanged and x[N-1] has zero adjoint; N = 4 exercises the loop for
// i = 1, 2 and the pass-through slot 3). State function with an
// in-out array y (read before written) and a pure-input array x; h is an R7 constant (not differentiated),
// so it is not part of the flat argument list: the test fixes N = 4 and h = 0.5 (GradBench h = 2/s, s = 4).
// The `_io` drivers take a flat argument list: arguments 0..N-1 are the y slots (io mask true), N..2N-1 the
// x inputs; the lambdas below pack them into the C arrays for the call and unpack afterwards.
// Polynomial in (y, x): no branches, no kinks, no domain constraints. Domain y in [-1, 1], x in [-2, 2].
// Hand-chosen points: the GradBench start state y = 0 with x = 1..N, and all-negative x with a nonzero state.
constexpr int    ode_n = 4;
constexpr double ode_h = 0.5;

static const aad::verify::io_spec<2 * ode_n> ode_rk4_step_spec{
    "ode_rk4_step",
    {true, true, true, true, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0},          // GradBench start state
        {0.5, -0.3, 0.8, -1.0, -1.5, -0.7, -2.0, -0.2},    // negative parameters
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0},
        {0.5, -0.3, 0.8, -1.0, -1.5, -0.7, -2.0, -0.2},
    },
};

// Pack the flat slots into y[] and x[], call, unpack (struct copies carry .v and .a both ways; test code only).
template <class S, class... A>
static void ode_rk4_step_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) + 1 == 2 * ode_n);
    static_assert((std::is_same_v<S, A> && ...));
    S* p[2 * ode_n] = {&a0, &a...};
    S y[ode_n];
    S x[ode_n];
    for (int i = 0; i < ode_n; ++i) { y[i] = *p[i]; x[i] = *p[ode_n + i]; }
    if constexpr (std::is_same_v<S, aad::ad<double>>) {
        ode_rk4_step_adj<ode_n>(y, x, ode_h);
    } else {
        ode_rk4_step<ode_n>(y, x, S(ode_h));
    }
    for (int i = 0; i < ode_n; ++i) { *p[i] = y[i]; *p[ode_n + i] = x[i]; }
}

static constexpr auto ode_rk4_step_flat     = [](auto&... a) { ode_rk4_step_pack(a...); };   // double / dual<double>
static constexpr auto ode_rk4_step_adj_flat = [](auto&... a) { ode_rk4_step_pack(a...); };   // ad<double>

TEST_CASE("V1 finite difference: ode_rk4_step") {
    ::aad::verify::v1_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
TEST_CASE("V2 dot-product: ode_rk4_step") {
    ::aad::verify::v2_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
TEST_CASE("V3 contract: ode_rk4_step") {
    ::aad::verify::v3_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
