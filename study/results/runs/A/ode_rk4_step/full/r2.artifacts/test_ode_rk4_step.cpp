// tests/adjoint/test_ode_rk4_step.cpp — V1/V2/V3 for ode_rk4_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

#include <type_traits>

// ode_rk4_step<N>(y[N], x[N], h): one RK4 step of y_0' = x_0, y_i' = x_i y_{i-1}. y is an array of
// in-out slots, x an array of pure inputs, h an R7 constant (not differentiated). The `_io` drivers take
// a flat argument list, so the test fixes N = 4 (three carried loop iterations) and h = 0.25 (GradBench's
// h = 2/s with s = 8) and flattens: arguments 0-3 are y[0..3] (io mask true), 4-7 are x[0..3]. h is not
// a driver argument, so V1 never differentiates with respect to it.
// Polynomial in y and x: no branches, no kinks, no domain constraints. Domains are GradBench-like
// magnitudes with both signs. Hand-chosen points: GradBench's start state y = 0 with x = 1 (the cmpad
// case), y = 0 with distinct x (only the x-carry is active in stage 1), and a mixed-sign point.
static const aad::verify::io_spec<8> ode_rk4_step_spec{
    "ode_rk4_step",
    {true, true, true, true, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},       // GradBench start state, cmpad x = 1
        {0.0, 0.0, 0.0, 0.0, 0.5, 1.5, -1.0, 2.0},      // start state, distinct parameters
        {0.8, -0.3, 0.1, -0.9, -1.7, 0.2, 1.1, -0.6},   // mixed signs
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
        {0.0, 0.0, 0.0, 0.0, 0.5, 1.5, -1.0, 2.0},
        {0.8, -0.3, 0.1, -0.9, -1.7, 0.2, 1.1, -0.6},
    },
};

constexpr int ode_n = 4;
constexpr double ode_h = 0.25;

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack y.
static constexpr auto ode_rk4_step_flat = [](auto& y0, auto& y1, auto& y2, auto& y3,
                                             auto& x0, auto& x1, auto& x2, auto& x3) {
    using S = std::remove_reference_t<decltype(y0)>;
    S y[ode_n] = {y0, y1, y2, y3};
    const S x[ode_n] = {x0, x1, x2, x3};
    ode_rk4_step(y, x, S(ode_h));
    y0 = y[0]; y1 = y[1]; y2 = y[2]; y3 = y[3];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ode_rk4_step_adj_flat = [](aad::ad<double>& y0, aad::ad<double>& y1, aad::ad<double>& y2,
                                                 aad::ad<double>& y3, aad::ad<double>& x0, aad::ad<double>& x1,
                                                 aad::ad<double>& x2, aad::ad<double>& x3) {
    aad::ad<double> y[ode_n] = {y0, y1, y2, y3};
    aad::ad<double> x[ode_n] = {x0, x1, x2, x3};
    ode_rk4_step_adj(y, x, ode_h);
    y0 = y[0]; y1 = y[1]; y2 = y[2]; y3 = y[3];
    x0 = x[0]; x1 = x[1]; x2 = x[2]; x3 = x[3];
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
