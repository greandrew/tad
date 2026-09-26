// tests/adjoint/test_ode_rk4_step.cpp — V1/V2/V3 for ode_rk4_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

#include <type_traits>

// ode_rk4_step<N>(y[N], x[N], h): state function with an in-out array y and a pure-input array x.
// The `_io` drivers take a flat argument list, so the arrays are flattened: arguments 0..N-1 are the
// y slots (io mask true), N..2N-1 the x inputs; the lambdas below pack them into C arrays for the call
// and unpack afterwards. h is an R7 constant (not differentiated, no adjoint), so it is not a driver
// argument: it is fixed at ode_h = 0.5, GradBench's step for s = 4 steps over [0, 2].
// N = 5 exercises the i = 0 special case and four loop iterations (carried yprev, k1, k2, k3).
// Polynomial in (y, x): no branches, no kinks, any domain is valid. Hand-chosen points: GradBench's
// initial state y = 0 with x = 1 (the analytic solution's regime), and a mixed-sign point with a zero
// parameter x_2 = 0 (which decouples y_2.. from y_1 in every stage); both serve as V1 and V2/V3 points.
constexpr int    ode_n = 5;
constexpr double ode_h = 0.5;

static const aad::verify::io_spec<2 * ode_n> ode_rk4_step_spec{
    "ode_rk4_step",
    {true, true, true, true, true, false, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}, {-1.5, 1.5}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0},          // GradBench initial state
        {0.5, -0.25, 0.75, -1.0, 0.1, -1.2, 0.8, 0.0, 1.5, -0.3},    // mixed signs, x_2 = 0
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0},
        {0.5, -0.25, 0.75, -1.0, 0.1, -1.2, 0.8, 0.0, 1.5, -0.3},
    },
};

// Forward on double / dual<double>: pack the 2N flat arguments into y and x, call, unpack y.
static constexpr auto ode_rk4_step_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 2 * ode_n);
    using S = std::common_type_t<std::remove_reference_t<decltype(a)>...>;
    S* p[] = {&a...};
    S y[ode_n];
    S x[ode_n];
    for (int i = 0; i < ode_n; ++i) { y[i] = *p[i]; x[i] = *p[ode_n + i]; }
    ode_rk4_step(y, x, S(ode_h));
    for (int i = 0; i < ode_n; ++i) *p[i] = y[i];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ode_rk4_step_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 2 * ode_n);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
    aad::ad<double>* p[] = {&a...};
    aad::ad<double> y[ode_n];
    aad::ad<double> x[ode_n];
    for (int i = 0; i < ode_n; ++i) { y[i] = *p[i]; x[i] = *p[ode_n + i]; }
    ode_rk4_step_adj(y, x, ode_h);
    for (int i = 0; i < ode_n; ++i) { *p[i] = y[i]; *p[ode_n + i] = x[i]; }
};

TEST_CASE("V1 finite difference: ode_rk4_step") {
    ::aad::verify::v1_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
TEST_CASE("V2 dot-product: ode_rk4_step") {
    ::aad::verify::v2_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
TEST_CASE("V3 contract: ode_rk4_step") {
    ::aad::verify::v3_io(ode_rk4_step_spec, ode_rk4_step_flat, ode_rk4_step_adj_flat);
}
